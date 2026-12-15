#!/usr/bin/env python3
# -*- coding: utf-8 -*-
#
# This file is part of SIMPLICITY
# Copyright (C) 2025 Pietro Gerletti
#
# This program is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# ============================================================================
# impact_long_shedders -- SINGLE PIPELINE ENTRY POINT
# ----------------------------------------------------------------------------
# The second pipeline, run alongside impact_long_shedders (untouched). Each
# cohort is calibrated ALONE and then they are let loose together, so the
# population-level clock is an output rather than a constraint:
#
#   1. cal_1  100% long shedders, sweep NSR_long, intra-host clock
#   2. cal_2  0% long shedders, sweep standard NSR, global clock -> ONE
#             standard rate for every scenario, then the frozen table
#   3. exp    production, both rates applied exactly as calibrated, run ONCE
#             PER CONSENSUS MODE off the SAME frozen table: one for the
#             distributional consensus (the default) and one for argmax,
#             differing in nothing but how the distance from the consensus
#             is measured
#   4. sanity combined root-to-tip grid over real output
#      after cal_1 and after cal_2, that phase's simulation output is deleted
#      unless keep_calibration_data (calibration_data.py)
#   5. seal   every experiment the run wrote is marked complete, after which
#             nothing may write into it (dir_manager's lifecycle marker)
#   6. artifacts zipped into one file per run
#
# Stages 1 and 2 are independent -- cal_2 never reads cal_1's sweep, only its
# fitted result when assembling the table -- so they could in principle be
# submitted together. They are kept sequential here for the same reason the
# bound pipeline does: one log, one failure point, easy to follow.
#
# Experiment names are all prefixed impact_long_shedders_*, so this
# pipeline's Data/ output can never collide with the bound one's at the same
# --stamp.
# ============================================================================

import os
# one BLAS thread in every login-node process of the run and every task it
# submits, set before numpy loads (CHANGELOG 2.6.24)
for _v in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")
import re
import sys
import json
import hashlib
import time
import zipfile
from collections import deque
import argparse
import shlex
import signal
import subprocess
from datetime import datetime

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, SCRIPT_DIR)
import simplicity.dir_manager as dm

import experiment_settings as es

# before the config is imported: it loads the settings file the env var names
if __name__ == "__main__":
    es.activate_from_argv(sys.argv[1:])

from impact_long_shedders_config import (
    EXP_NAME, SMOKE_PREFIX, table_path as frozen_table_path, calib_std_group,
    exp_group, groups_of_phase,
    CALIBRATION_SKIPPED_OUTPUTS, EXPERIMENT_SKIPPED_OUTPUTS,
    TABLE_FILENAME, SCENARIOS, CAL1_ISOLATED_FIXED_PARAMS, USER_FIXED_PARAMS,
    add_slurm_resource_args, CONSENSUS_MODES, DEFAULT_CONSENSUS, exp_name,
    run_dir, run_exp_name, sanity_plot_path, run_export_dirs, calibration_dir,
    SETTINGS, SETTINGS_PATH, setup_dir, check_stamp, new_stamp,
    auto_calibration_name, auto_calibration_dir, auto_seeds_arg, PROGRESS,
)

import calibration_data as cd

CHECK_SCRIPT = os.path.join(SCRIPT_DIR, os.pardir, "checks",
                            "check_completed_simulations.py")

# Health reports that did not run. Reporting-only, so a failure must not
# abort a finished stage -- but it must not read as a clean run either: an
# unset SIMPLICITY_SKIP_OUTPUTS killed stage 3's report on every run and the
# log said [skip] and moved on.
HEALTH_REPORT_FAILURES = []
# The run summary (PASS/FAIL), appended to the pipeline log at exit: one
# [step, "ok" | "FAILED", note] per stage reached, the log once it exists.
RUN = {"log": None, "stamp": None, "steps": []}


def step(name, ok=True, note=""):
    RUN["steps"].append([name, "ok" if ok else "FAILED", note])


def write_run_summary(error=None):
    """One screen: each stage ok/FAILED and PASS only if all are ok and the
    run reached its end. The prepare job's smoke check appends its own."""
    if not RUN["log"]:
        return
    open_steps = [x for x in RUN["steps"] if x[1] == "running"]
    for x in open_steps:
        x[1], x[2] = "FAILED", (error or "did not finish")[:200]
    ok = error is None and all(x[1] == "ok" for x in RUN["steps"])
    lines = [f"\n===== run summary {EXP_NAME} #{RUN['stamp']}: {'PASS' if ok else 'FAIL'} ====="]
    lines += [f"  {n:32s} {st:7s} {note}" for n, st, note in RUN["steps"]]
    if error and not open_steps:
        where = f"(after {RUN['steps'][-1][0]})" if RUN["steps"] else "(before any stage)"
        lines.append(f"  {where:32s} FAILED  {error[:200]}")
    with open(RUN["log"], "a") as fh:
        fh.write("\n".join(lines) + "\n")
    print("\n".join(lines), flush=True)

_SBATCH_JOB_ID_RE = re.compile(r'Submitted batch job (\d+)')
SANITY_PLOT_POLL_INTERVAL_S = 15
# --console progress: what of a stage's output reaches the console besides
# PROGRESS lines. Everything goes to the log either way.
_QUEUED_RE = re.compile(r'queued (\d+) repeats as one held Slurm array')
_CONSOLE_RE = re.compile(r'Traceback|Error|\[FAILED\]|\[warn\]|WARNING|\[!!|\[reconciled\]|\[resume\]')
CONSOLE = "progress"
FAILURE_TAIL = 40

def cal2_memory(slurm_mem, slurm_mem_cal2=None):
    """cal_2's per-task memory: slurm.mem_cal2, else slurm.mem. Its floor
    scales with population_size (the reservoir, ~1 KB per slot): ~1.05 GB at
    N=10000 even for a 1-minute run, so 1G OOMs (CHANGELOG 2.6.32)."""
    return slurm_mem_cal2 or slurm_mem



def _log(log_fh, line, console=None):
    """To the log; to the console too unless console is False, or None under
    --console progress."""
    if console or (console is None and CONSOLE == "full"):
        print(line, flush=True)
    log_fh.write(line + "\n")
    log_fh.flush()


def _say(log_fh, msg):
    """A milestone: timestamped, on the console and in the log."""
    _log(log_fh, f"[{datetime.now():%H:%M:%S}] {msg}", console=True)


def run_stage(cmd, log_fh):
    """Run one stage, streaming its output to the log, and to the console:
    all of it under --console full, else its PROGRESS lines, each array
    submission, warnings and errors, and the last FAILURE_TAIL lines if it
    fails. Raises SystemExit on non-zero exit."""
    _log(log_fh, f"\n$ {' '.join(cmd)}")
    proc = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                            text=True, bufsize=1, env=dict(os.environ, PYTHONUNBUFFERED="1"))
    tail, job = deque(maxlen=FAILURE_TAIL), None
    for raw_line in proc.stdout:
        line = raw_line.rstrip("\n")
        tail.append(line)
        # blank lines are printed liberally as visual spacing and carry no
        # diagnostic value in a saved log; everything else is kept
        if line.strip():
            log_fh.write(line + "\n")
            log_fh.flush()
        if CONSOLE == "full":
            print(line, flush=True)
        elif line.startswith(PROGRESS):
            print(f"[{datetime.now():%H:%M:%S}]   {line[len(PROGRESS):].strip()}", flush=True)
        elif (m := _SBATCH_JOB_ID_RE.search(line)):
            job = m.group(1)
        elif (m := _QUEUED_RE.search(line)):
            print(f"[{datetime.now():%H:%M:%S}]     {m.group(1)} tasks submitted (job {job or '?'})",
                  flush=True)
        elif _CONSOLE_RE.search(line):
            print(line, flush=True)
    proc.wait()

    if proc.returncode != 0:
        if CONSOLE != "full":
            print(f"--- last {len(tail)} lines of the stage ---", *tail, sep="\n", flush=True)
        raise SystemExit(f"[FAILED] stage exited {proc.returncode}: {' '.join(cmd)}")


def report_simulation_health(experiment, groups, log_fh, label,
                             skip_outputs=()):
    """Per-grid-point completeness and an extinction/saturation autopsy of
    anything that ended early. Reporting only -- never aborts the run.
    Returns True only if it ran and every grid point had all its seeds valid.

    Scoped to ONE phase's groups since 8e: the experiment holds every phase,
    and each group carries its own n_seeds, so an unscoped report would mix
    a calibration sweep with the experiment-phase scenarios and compare both
    against a single seed count.

    skip_outputs names outputs the stage was told not to write. The checker
    requires a fixed list of files, so without this a calibration stage -- which
    writes four of them on purpose since v2.4.65 -- is reported as every
    simulation incomplete. The run would be fine and the report would say
    otherwise, which is the failure mode this pipeline can least afford.
    """
    def _failed(reason):
        HEALTH_REPORT_FAILURES.append(f"{label}: {reason}")
        step(f"health, {label}", False, reason)
        _log(log_fh, f"  [!! NO HEALTH REPORT !!] {label}: {reason}. This "
                     f"stage's completeness is UNKNOWN, not healthy.", console=True)

    _log(log_fh, f"\n===== simulation health: {label} =====")
    cmd = [sys.executable, CHECK_SCRIPT, experiment]
    for group in groups:
        cmd += ["--group", group]
    _log(log_fh, f"\n$ {' '.join(cmd)}")
    env = dict(os.environ)
    if skip_outputs:
        env["SIMPLICITY_SKIP_OUTPUTS"] = ",".join(skip_outputs)
    try:
        result = subprocess.run(cmd, capture_output=True, text=True, env=env)
    except Exception as exc:
        _failed(f"could not be run ({type(exc).__name__}: {exc})")
        return False
    for stream in (result.stdout, result.stderr):
        for line in stream.splitlines():
            _log(log_fh, line)
    if result.returncode != 0:
        _failed(f"exited {result.returncode}")
        return False
    valid = [tuple(map(int, m)) for m in re.findall(r'Valid simulations: (\d+)/(\d+)', result.stdout)]
    points = sum(int(k) for k in re.findall(r'\((\d+) grid point\(s\)', result.stdout))
    _say(log_fh, f"  health, {label}: {sum(v for v, _ in valid)}/{sum(n for _, n in valid)} "
                 f"simulations valid (detail in the log)")
    step(f"health, {label.split(' (')[0]}", True,
         f"{sum(v for v, _ in valid)}/{sum(n for _, n in valid)} simulations valid")
    return bool(valid) and len(valid) == points and all(v >= n for v, n in valid)


def submit_sanity_plots(stamp, target_osr_std, target_osr_long, log_fh,
                        consensus_modes):
    """One sanity grid per consensus mode. Each reads its own production
    experiments and writes into its own plots directory, both derived from that
    pipeline's experiment name."""
    sanity_sh = os.path.join(SCRIPT_DIR, "submit_sanity_plot.sh")
    submitted = []
    for mode in consensus_modes:
        name = exp_name(mode)
        # without --output Slurm writes slurm-<id>.out into the CWD, which
        # is the repo root: one stray file per run, 36 from a grid. The job's
        # real output already goes to Data/logs/sanity/, so these only ever
        # held the wrapper's echo lines.
        # get_slurm_logs_dir refuses an experiment that is not on disk
        os.makedirs(run_dir(stamp, mode), exist_ok=True)
        logs = dm.get_slurm_logs_dir(run_exp_name(stamp, mode))
        cmd = ["sbatch", *dm.slurm_qos_args(),
               *([f"--job-name={SMOKE_PREFIX}sanity_plot"] if EXP_NAME.startswith(SMOKE_PREFIX) else []),
               f"--output={os.path.join(logs, 'sanity_%j.out')}",
               f"--error={os.path.join(logs, 'sanity_%j.err')}",
               sanity_sh, str(stamp), str(target_osr_std),
               str(target_osr_long), name]
        _log(log_fh, f"\n$ {' '.join(cmd)}")
        result = subprocess.run(cmd, capture_output=True, text=True)
        for stream in (result.stdout, result.stderr):
            if stream:
                _log(log_fh, stream.rstrip("\n"), console=None if result.returncode == 0 else True)
        if result.returncode != 0:
            raise SystemExit(
                f"[FAILED] sbatch submission for the {mode} sanity plot")
        submitted.append((mode, result.stdout.strip()))

    return submitted


def wait_for_sanity_plots(submitted, log_fh, poll_interval=SANITY_PLOT_POLL_INTERVAL_S):
    """Block until every sanity-plot job has left Slurm's queue, so the plots
    exist on disk before archiving."""
    job_ids = {}
    for scenario, sbatch_out in submitted:
        m = _SBATCH_JOB_ID_RE.search(sbatch_out)
        if m:
            job_ids[m.group(1)] = scenario

    if not job_ids:
        return

    _log(log_fh, f"\nWaiting for {len(job_ids)} sanity plot job(s): {', '.join(job_ids)}")
    while job_ids:
        result = subprocess.run(
            ["squeue", "-h", "-j", ",".join(job_ids), "-o", "%i"],
            stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True)
        still_queued = set(result.stdout.split())
        for jid in list(job_ids):
            if jid not in still_queued:
                _log(log_fh, f"  [done] sanity plot job {jid} ({job_ids.pop(jid)})")
        if job_ids:
            time.sleep(poll_interval)


def artifacts_archive_path(stamp):
    return os.path.join("Data", "pipeline_artifacts",
                        f"{EXP_NAME}_#{stamp}_artifacts.zip")


def effective_settings(args, consensus):
    """The settings file with this invocation's CLI overrides applied: what
    the run actually used, which is what gets recorded."""
    s = json.loads(json.dumps(SETTINGS))
    s["population"]["R"] = args.r_cal2
    s["population"]["IH_virus_emergence_rate"] = args.ih_virus_emergence_rate
    s["cal_1"]["R"] = args.r_cal1
    s["targets"] = {"osr_std": args.target_osr_std, "osr_long": args.target_osr_long}
    s["seeds"] = {"cal": args.cal_seeds, "exp": args.exp_seeds}
    s["consensus"] = consensus
    s["slurm"].update(mem=args.slurm_mem, mem_cal2=args.slurm_mem_cal2,
                      time=args.slurm_time, qos=getattr(args, "slurm_qos", None) or None)
    if getattr(args, "auto", None) is not None:
        s["auto_calibration"]["enabled"] = args.auto
    if getattr(args, "auto_seeds", None) is not None:
        s["auto_calibration"]["seeds"] = args.auto_seeds
    return es.check(s, "effective settings")


# per-task resources a resume may change; slurm.time stays: it sets max_runtime
RESUMABLE_SLURM_KEYS = ("mem", "mem_cal2", "qos")


def _identity(s):
    """The settings that define a run: all but the orchestrator job's
    resources and RESUMABLE_SLURM_KEYS."""
    s = json.loads(json.dumps(s))
    for k in es.ORCHESTRATOR_KEYS + RESUMABLE_SLURM_KEYS:
        s["slurm"].pop(k, None)
    return s


def recorded_settings_path(stamp, consensus):
    return os.path.join(setup_dir(stamp, consensus), es.RUN_SETTINGS_FILENAME)


def settings_conflict(s, stamp, consensus):
    """The top-level keys in which `s` differs from what this run recorded,
    [] when it matches or has recorded nothing."""
    path = recorded_settings_path(stamp, consensus)
    if not os.path.exists(path):
        return []
    prior, now = _identity(es.load(path)), _identity(s)
    return sorted(k for k in now if prior.get(k) != now[k])


def recorded_before_keep_key(stamp, consensus):
    """True when this run's recorded settings predate keep_calibration_data
    (launched before v2.7.7): its calibration data is then kept."""
    path = recorded_settings_path(stamp, consensus)
    if not os.path.exists(path):
        return False
    with open(path) as fh:
        return "keep_calibration_data" not in json.load(fh)


def record_settings(s, stamp, consensus):
    """Write the run's settings into its setup_data/ and point every stage at
    that copy. A second invocation into the same run (--resume, --skip-cal1)
    must not change them: the calibration already on disk was built from the
    first. The orchestrator job's resources may change (the record keeps the
    first launch's); RESUMABLE_SLURM_KEYS may too, and the record takes this
    invocation's, which the stages read (slurm.qos). code_version.json has
    every invocation's."""
    path = recorded_settings_path(stamp, consensus)
    if os.path.exists(path):
        diff = settings_conflict(s, stamp, consensus)
        if diff:
            raise SystemExit(
                f"{path} records different settings for this run (differs in: "
                f"{', '.join(diff)}). One run, one set of settings: use a new "
                f"stamp, or launch with that file as --settings.")
        prior = es.load(path)
        now = {k: s["slurm"][k] for k in RESUMABLE_SLURM_KEYS}
        if any(prior["slurm"][k] != v for k, v in now.items()):
            print(f"[resume] slurm resources " + ", ".join(
                f"{k} {prior['slurm'][k]} -> {v}" for k, v in now.items()
                if prior["slurm"][k] != v) + f", recorded in {path}", flush=True)
            prior["slurm"].update(now)
            legacy = recorded_before_keep_key(stamp, consensus)
            es.write(prior, path)
            if legacy:   # keep the key absent: it marks a pre-v2.7.7 run
                with open(path) as fh:
                    raw = json.load(fh)
                raw.pop("keep_calibration_data", None)
                with open(path + ".tmp", "w") as fh:
                    fh.write(es.dumps(raw))
                os.replace(path + ".tmp", path)
    else:
        os.makedirs(os.path.dirname(path), exist_ok=True)
        es.write(s, path)
    es.activate(path)
    return path


CODE_VERSION_FILENAME = "code_version.json"


def record_code_version(stamp, consensus, slurm=None, settings=None):
    """Append this launch's commit, branch, dirty flag, `slurm` resources and
    `settings` file (path from the repo root, sha256 of its bytes) to the
    run's setup_data/, one record per invocation: a --skip-cal1 or --resume
    relaunch on other code or memory shows up as a second record.
    None where git cannot say."""
    repo = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

    def git(*a):
        try:
            return subprocess.run(["git", "-C", repo, *a], capture_output=True, text=True,
                                  timeout=30, check=True).stdout.strip()
        except (OSError, subprocess.SubprocessError):
            return None
    status = git("status", "--porcelain", "--untracked-files=no")
    rec = {"launched": datetime.now().isoformat(timespec="seconds"),
           "commit": git("rev-parse", "HEAD"), "branch": git("rev-parse", "--abbrev-ref", "HEAD"),
           "dirty": None if status is None else bool(status)}
    if slurm is not None:
        rec["slurm"] = dict(slurm)
    if settings is not None:
        a = os.path.abspath(settings)
        rel = os.path.relpath(a, repo)
        with open(a, "rb") as fh:
            rec["settings_file"] = a if rel.startswith("..") else rel
            rec["settings_sha256"] = hashlib.sha256(fh.read()).hexdigest()
    path = os.path.join(setup_dir(stamp, consensus), CODE_VERSION_FILENAME)
    prior = []
    if os.path.exists(path):
        with open(path) as fh:
            prior = json.load(fh)
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path + ".partial", "w") as fh:
        json.dump(prior + [rec], fh, indent=2)
    os.replace(path + ".partial", path)
    return path


def write_artifacts_archive(archive_path, stamp, log_file, consensus_modes):
    """The grids collected are the ones this run produced.

    This used to walk CONSENSUS_MODES, so a distribution run always reported
    the argmax grid missing and the other way round -- a skip line for a file
    nothing had been asked to write.
    """
    os.makedirs(os.path.dirname(archive_path), exist_ok=True)
    # every path through the config's helpers: the calibration fits used to be
    # spelled with a bare EXP_NAME, so an argmax run looked for them under the
    # distribution directory and reported both as missing.
    # The fits are in the calibration experiment whatever the mode (cal_1, cal_2).
    plots = os.path.join(calibration_dir(stamp), "05_Plots")
    stem = os.path.basename(calibration_dir(stamp))
    candidates = [log_file,
                  os.path.join(plots, f"{stem}_long_nsr_calibration_fit.png"),
                  os.path.join(plots, f"{stem}_std_nsr_calibration_fit.png")]
    auto_plots = os.path.join(auto_calibration_dir(stamp), "05_Plots")
    if os.path.isdir(auto_plots):
        candidates += [os.path.join(auto_plots, f) for f in sorted(os.listdir(auto_plots))]
    for mode in consensus_modes:
        candidates.append(os.path.join(setup_dir(stamp, mode),
                                       es.RUN_SETTINGS_FILENAME))
        candidates.append(os.path.join(setup_dir(stamp, mode), CODE_VERSION_FILENAME))
        if os.path.isfile(cd.record_path(stamp, mode)):
            candidates.append(cd.record_path(stamp, mode))
        candidates.append(sanity_plot_path(stamp, mode))
    with zipfile.ZipFile(archive_path, "w", zipfile.ZIP_DEFLATED) as zf:
        for path in candidates:
            if os.path.isfile(path):
                zf.write(path, arcname=os.path.basename(path))
            else:
                print(f"  [skip] artifact not found: {path}")


def prepare_figures(stamp, log_fh, consensus_modes, runner, seeds, pack):
    """figures_data_processing/prepare.py for each consensus mode's experiment, now that
    the experiments are sealed: Slurm jobs under --runner slurm (it returns once
    they are submitted), the same steps here otherwise. pack adds the figure
    archive to the run export's figures/ (scripts/run_export.py). A failure is reported with the command to
    rerun, not raised: the run's data is complete either way."""
    script = os.path.join(SCRIPT_DIR, os.pardir, os.pardir, "figures_data_processing", "prepare.py")
    for mode in consensus_modes:
        cmd = [sys.executable, "-I", os.path.abspath(script), "--stamp", str(stamp),
               "--exp-name", exp_name(mode), "--seeds", str(seeds)]
        cmd += ["--slurm", "--yes"] if runner == "slurm" else ["--local"]
        cmd += ["--pack"] if pack else []
        _log(log_fh, f"\n$ {' '.join(cmd)}")
        result = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
        for line in result.stdout.splitlines():
            _log(log_fh, line)
        if result.returncode != 0:
            _log(log_fh, f"[warn] figure preparation exited {result.returncode}; "
                         f"the run itself is unaffected. Rerun with:\n  {' '.join(cmd)}",
                 console=True)


def compress_results(stamp, log_fh, consensus):
    """Pack the run's calibration/ and experiment/ into its run export,
    Data_Export/<run>/ (scripts/run_export.py pack, from run_export_dirs: named
    directories, never a `Data/*_#<stamp>` match). A Slurm job: pixz over
    several GB does not belong here, and the pipeline does not wait for it.
    figures/, MANIFEST.txt and the deletion of Data/ come after stage 2, in the
    finalize job (scripts/launchers/stage2_check.sh)."""
    script = os.path.join(SCRIPT_DIR, os.pardir, "run_export.py")
    cmd = [sys.executable, "-I", os.path.abspath(script), "pack", "--stamp", str(stamp),
           "--consensus", consensus, "--slurm"]
    _log(log_fh, f"\n$ {' '.join(cmd)}")
    result = subprocess.run(cmd, stdout=subprocess.PIPE,
                            stderr=subprocess.STDOUT, text=True)
    for line in result.stdout.splitlines():
        _log(log_fh, line)
    if result.returncode != 0:
        # the data is on disk and intact either way, so this is reported and
        # not raised: a packing failure must not read as a failed pipeline
        _log(log_fh, f"[warn] packaging exited {result.returncode}; "
                     f"the run itself is unaffected. Pack it by hand with:\n"
                     f"  {' '.join(shlex.quote(c) for c in cmd)}", console=True)
        return None
    return result.stdout.strip()


def parse_args(argv=None):
    parser = argparse.ArgumentParser(
        description="Run the full impact_long_shedders pipeline: each "
                    "cohort calibrated alone, population clock left free.")
    parser.add_argument('--settings', type=str, default=SETTINGS_PATH,
                        help="Experiment settings file (scripts/experiments_settings/). "
                             "Every option below defaults to its value there "
                             f"(default: {os.path.relpath(SETTINGS_PATH)}).")
    parser.add_argument('--stamp', type=check_stamp, default=None,
                        help="Names the experiment, shared by every stage. "
                             "Default: a new one, the current minute "
                             "(YYYYMMDD-HHMM). Pass an existing one to resume "
                             "it, with --resume or --skip-cal1.")
    parser.add_argument('--resume', action='store_true',
                        help="Continue this --stamp's run: every simulation already "
                             "completed is kept, the rest are run (SIMPLICITY_RESUME=1); "
                             "a phase already declared is run again only where "
                             "unfinished, and refused if its parameters changed.")
    parser.add_argument('--runner', type=str,
                        choices=['serial', 'multiprocessing', 'slurm'], default='slurm')
    parser.add_argument('--target-osr-std', type=float,
                        default=SETTINGS["targets"]["osr_std"])
    parser.add_argument('--target-osr-long', type=float,
                        default=SETTINGS["targets"]["osr_long"])
    parser.add_argument('--cal-seeds', type=int, default=SETTINGS["seeds"]["cal"],
                        help="Seeds per grid point, cal_1 and cal_2.")
    parser.add_argument('--exp-seeds', type=int, default=SETTINGS["seeds"]["exp"],
                        help="Seeds per scenario, production stage.")
    parser.add_argument('--consensus', type=str, nargs='+',
                        choices=list(CONSENSUS_MODES),
                        default=[SETTINGS["consensus"]],
                        help=f"Consensus mode for the whole run -- both "
                            f"calibration stages and the experiment phase "
                            f"(default: {SETTINGS['consensus']}). Passing two "
                            f"modes is refused: one calibration cannot serve "
                            f"both, so run them under separate stamps.")
    parser.add_argument('--skip-cal1', action='store_true',
                        help=f"Reuse the calib_long__* groups already in "
                            f"{EXP_NAME}_#{{stamp}}.")
    parser.add_argument('--auto', action=argparse.BooleanOptionalAction, default=None,
                        help="Auto calibration for cal_1 and cal_2: range-finder loops "
                             "per group before each sweep (GLOSSARY.md). Default: the "
                             "settings file's auto_calibration.enabled ("
                             f"{'on' if SETTINGS['auto_calibration']['enabled'] else 'off'}).")
    parser.add_argument('--auto-seeds', type=auto_seeds_arg, default=None,
                        help="Seeds per NSR point in each range-finder loop, for this "
                             "run; recorded. Default: auto_calibration.seeds ("
                             f"{SETTINGS['auto_calibration']['seeds']}).")
    parser.add_argument('--r-cal1', type=float, default=CAL1_ISOLATED_FIXED_PARAMS['R'])
    parser.add_argument('--r-cal2', type=float, default=USER_FIXED_PARAMS['R'],
                        help="R for cal_2 and production; unrelated to R_long.")
    parser.add_argument('--ih-virus-emergence-rate', type=float,
                        default=USER_FIXED_PARAMS['IH_virus_emergence_rate'])
    parser.add_argument('--log-file', type=str, default=None)
    parser.add_argument('--prepare-figures', action='store_true',
                        help="Once the experiments are sealed, run every figure "
                            "preprocessing step (figures_data_processing/prepare.py): Slurm "
                            "jobs under --runner slurm, here otherwise. Figure 1 "
                            "is not among them; the studio builds it locally.")
    parser.add_argument('--pack-results', action='store_true',
                        help="Pack the run's calibration/ and experiment/ into its run "
                            "export Data_Export/<run>/ (scripts/run_export.py, a Slurm "
                            "job); with --prepare-figures, also figures/. Off by "
                            "default since v2.5.27.")
    parser.add_argument('--console', choices=['progress', 'full'], default='progress',
                        help="progress (default): the console shows milestones, warnings "
                             "and errors, the log everything; full: the console shows "
                             "everything too.")
    parser.add_argument('--drop-slurm-logs', action='store_true',
                        help="No effect since v2.6.33: slurm/ is packed with the "
                            "run and nothing is deleted from Data/ by the pack.")
    add_slurm_resource_args(parser)
    sl = SETTINGS["slurm"]
    parser.set_defaults(slurm_mem=sl["mem"],
                        slurm_time=sl["time"] or os.environ["SIMPLICITY_SLURM_TIME"])
    parser.add_argument('--slurm-mem-cal2', type=str, default=sl["mem_cal2"],
                        help="Per-task SLURM memory for cal_2 only. Defaults "
                             "to --slurm-mem. Its floor grows with "
                             "population_size: ~1.05 GB at N=10000.")
    parser.add_argument('--slurm-qos', type=str,
                        default=sl["qos"] or os.environ.get("SBATCH_QOS", ""),
                        help="Slurm QOS passed as --qos to every sbatch of the run "
                             "(default: the settings file's slurm.qos, else $SBATCH_QOS, "
                             "else none).")
    return parser.parse_args(argv)


def main():
    signal.signal(signal.SIGTERM, lambda *_: sys.exit("SIGTERM (scancel or time limit)"))
    try:
        _main()
    except BaseException as e:
        write_run_summary(str(e) or type(e).__name__)
        raise
    write_run_summary()


def _main():
    args = parse_args()
    if args.resume:
        if args.stamp is None:
            raise SystemExit("--resume needs the --stamp of the run to continue.")
        os.environ["SIMPLICITY_RESUME"] = "1"
    global CONSOLE
    CONSOLE = args.console
    os.environ["SIMPLICITY_SLURM_QOS"] = args.slurm_qos
    if os.path.abspath(args.settings) != SETTINGS_PATH:
        raise SystemExit(f"--settings {args.settings} was not loaded (the config "
                         f"read {SETTINGS_PATH}). Run this file as a script.")
    if args.stamp is None:
        args.stamp = new_stamp()
        if os.path.exists(run_dir(args.stamp)):
            raise SystemExit(f"{run_exp_name(args.stamp)} already exists: another "
                             f"launch this minute. Wait a minute, or pass --stamp.")

    # One calibration, one consensus mode. Both calibration stages now state
    # the mode they ran under, so serving two experiment modes from one table
    # would mean calibrating under one and running under the other -- the
    # mismatch v2.4.93 removed. Refuse rather than pick, and refuse BEFORE
    # the log file and the Data/ directories exist.
    if len(set(args.consensus)) > 1:
        raise SystemExit(
            "--consensus takes ONE mode here: both calibration stages are run "
            "under it, and a table calibrated under one mode does not transfer "
            f"to another. Got {sorted(set(args.consensus))}. Run each mode "
            "under its own stamp.")
    consensus = args.consensus[0]

    # The run's experiments: the calibration one every stage writes, plus one
    # production experiment per consensus mode (the same directory for the
    # default mode, a separate _amx one otherwise). Marked started here so a
    # sealed run is refused before anything is submitted.
    numbered = f"{EXP_NAME}_#{args.stamp}"
    eff = effective_settings(args, consensus)
    auto = eff["auto_calibration"]["enabled"]
    run_experiments = list(dict.fromkeys(
        [numbered] + [run_exp_name(args.stamp, m) for m in args.consensus]
        + ([f"{auto_calibration_name()}_#{args.stamp}"] if auto else [])))
    for name in run_experiments:
        dm.assert_experiment_writable(name)
    dm.mark_experiment_started(numbered)
    legacy_keep = recorded_before_keep_key(args.stamp, consensus)
    settings_file = record_settings(eff, args.stamp, consensus)
    record_code_version(args.stamp, consensus, eff["slurm"], args.settings)

    log_file = args.log_file or os.path.join(
        "Data", "logs", "pipeline",
        f"{EXP_NAME}_pipeline_#{args.stamp}.log")
    os.makedirs(os.path.dirname(log_file), exist_ok=True)

    py = sys.executable
    cal1_path = os.path.join(SCRIPT_DIR, "impact_long_shedders_cal_1.py")
    cal2_path = os.path.join(SCRIPT_DIR, "impact_long_shedders_cal_2.py")
    exp_path = os.path.join(SCRIPT_DIR, "impact_long_shedders_exp.py")

    slurm_res_args = ["--slurm-mem", args.slurm_mem, "--slurm-time", args.slurm_time]
    auto_args = ["--auto" if auto else "--no-auto",
                 "--auto-seeds", str(eff["auto_calibration"]["seeds"])]

    with open(log_file, "a") as log_fh:
        t_stage = [time.time()]

        RUN.update(log=log_file, stamp=args.stamp)

        def start(name):
            t_stage[0] = time.time()
            _say(log_fh, f"{name} start")
            RUN["steps"].append([name, "running", ""])

        def done(name, ok=True, note=""):
            _say(log_fh, f"{name} done ({(time.time() - t_stage[0]) / 60:.0f} min)")
            RUN["steps"][-1][1:] = ["ok" if ok else "FAILED",
                                    note or f"{(time.time() - t_stage[0]) / 60:.0f} min"]

        _log(log_fh, f"\n===== {EXP_NAME} pipeline: stamp={args.stamp} "
                    f"@ {datetime.now().isoformat(timespec='seconds')} =====")
        _say(log_fh, f"pipeline log: {log_file}")
        _log(log_fh, f"settings: {args.settings}\n  recorded as {settings_file}")
        _log(log_fh, f"NSR ranges: {'auto' if auto else 'manual'} calibration"
                     + (f" (range-finder loops in {auto_calibration_name()}_#{args.stamp})"
                        + f", {eff['auto_calibration']['seeds']} seeds per NSR point"
                        if auto else ""))

        deleted = cd.read_record(args.stamp, consensus)
        keep_cal = eff["keep_calibration_data"] or legacy_keep
        if legacy_keep:
            _log(log_fh, "calibration data: kept, the recorded settings predate "
                         "keep_calibration_data (launched before v2.7.7)", console=True)
        else:
            _log(log_fh, "calibration data: " + ("kept (keep_calibration_data)" if keep_cal else
                         "each phase's simulation output deleted once its result is written"))

        def skip_deleted(phase):
            product = cd.product_path(phase, args.stamp, consensus)
            if not os.path.isfile(product):
                raise SystemExit(
                    f"[resume] {phase}'s simulation output was deleted after the phase "
                    f"({cd.record_path(args.stamp, consensus)}) and its result {product} "
                    f"is missing: it can be neither skipped nor rerun. Launch a new --stamp.")
            _log(log_fh, f"[skip] {phase}: its simulation output was deleted after the "
                         f"phase; using {product}", console=True)
            step(phase, True, "skipped: its data was deleted after the phase")
            if deleted[phase].get("status") != "deleted":
                delete_data(phase)

        def delete_data(phase, healthy=True):
            if keep_cal:
                return
            if not healthy:
                _log(log_fh, f"[calibration data] {phase}: simulation output kept, its health "
                             f"report did not run or found invalid simulations; a --resume "
                             f"rechecks it and deletes it then", console=True)
                step(f"{phase} data kept", True, "health report not clean")
                return
            start(f"{phase} data deleted")
            entry = cd.delete_phase(phase, args.stamp, consensus, say=lambda m: _log(log_fh, m, console=True),
                                    target_osr_long=args.target_osr_long)
            done(f"{phase} data deleted", note=f"{entry['bytes'] / 1e9:.1f} GB freed" if entry else "nothing to delete")

        if "cal_1" in deleted:
            skip_deleted("cal_1")
        else:
            if args.skip_cal1:
                _log(log_fh, f"[skip] cal_1 skipped; reusing the "
                             f"calib_long__* groups of {EXP_NAME}_#{args.stamp}", console=True)
            else:
                start("cal_1")
                run_stage([py, cal1_path,
                          "--stamp", str(args.stamp),
                          "--runner", args.runner,
                          "--seeds", str(args.cal_seeds),
                          "--target-osr-long", str(args.target_osr_long),
                          "--R", str(args.r_cal1),
                          "--ih-virus-emergence-rate", str(args.ih_virus_emergence_rate),
                          "--consensus", consensus, *auto_args,
                          *slurm_res_args], log_fh)
                done("cal_1")

            # read the groups off the experiment rather than rebuilding the names
            # here: the phase that wrote them is the authority on what it wrote
            healthy = report_simulation_health(
                numbered, groups_of_phase(dm.get_groups(numbered), 'calib_long'),
                log_fh, "stage 1 (long shedders alone)",
                skip_outputs=CALIBRATION_SKIPPED_OUTPUTS)
            delete_data("cal_1", healthy)

        if "cal_2" in deleted:
            skip_deleted("cal_2")
        else:
            start("cal_2")
            run_stage([py, cal2_path,
                      "--stamp", str(args.stamp),
                      "--runner", args.runner,
                      "--seeds", str(args.cal_seeds),
                      "--target-osr-std", str(args.target_osr_std),
                      "--target-osr-long", str(args.target_osr_long),
                      "--R", str(args.r_cal2),
                      "--ih-virus-emergence-rate", str(args.ih_virus_emergence_rate),
                      "--consensus", consensus, *auto_args,
                      "--slurm-mem", cal2_memory(args.slurm_mem,
                                                 args.slurm_mem_cal2),
                      "--slurm-time", args.slurm_time], log_fh)
            done("cal_2")

            healthy = report_simulation_health(
                numbered, [calib_std_group()],
                log_fh, "stage 2 (standard alone)",
                skip_outputs=CALIBRATION_SKIPPED_OUTPUTS)
            delete_data("cal_2", healthy)

        for mode in args.consensus:
            start(f"experiment ({mode})")
            run_stage([py, exp_path,
                      "--stamp", str(args.stamp),
                      "--runner", args.runner,
                      "--seeds", str(args.exp_seeds),
                      "--consensus", mode,
                      *slurm_res_args], log_fh)
            done(f"experiment ({mode})")

            report_simulation_health(
                f"{exp_name(mode)}_#{args.stamp}",
                [exp_group(s['name']) for s in SCENARIOS],
                log_fh, f"stage 3 (experiment phase, consensus={mode})",
                skip_outputs=EXPERIMENT_SKIPPED_OUTPUTS)

        start("sanity plots")
        submitted = submit_sanity_plots(
            args.stamp, args.target_osr_std, args.target_osr_long, log_fh,
            args.consensus)
        wait_for_sanity_plots(submitted, log_fh)
        missing = [m for m in args.consensus if not os.path.isfile(sanity_plot_path(args.stamp, m))]
        done("sanity plots", not missing, f"no figure for {missing}" if missing else "")

        # Every stage returned 0 and the sanity jobs have left the queue, so
        # nothing is left that writes into these experiments: seal them. A
        # stage that fails raises SystemExit out of run_stage and never
        # reaches this, which is what leaves a half-run experiment writable.
        sealed = [n for n in run_experiments if os.path.isdir(os.path.join(dm.get_data_dir(), n))]
        for name in sealed:
            dm.mark_experiment_complete(name)
            _log(log_fh, f"[lifecycle] sealed {name}")
        step("seal", True, f"{len(sealed)} experiment(s)")

        table_path = frozen_table_path(args.stamp, consensus)
        archive_path = artifacts_archive_path(args.stamp)
        summary_lines = [
            "\n===== Pipeline summary =====",
            f"Frozen calibration table : {table_path}",
            f"Settings                 : {settings_file}",
            f"Experiment               : {EXP_NAME}_#{args.stamp}",
            f"  calibration groups     : calib_long__*, calib_std__*"
            + ("" if keep_cal else f" (simulation output deleted: {cd.record_path(args.stamp, consensus)})"),
            *([f"Auto calibration       : {auto_calibration_name()}_#{args.stamp} "
               f"(recap and per-loop plots in its 05_Plots)"] if auto else []),
            *[f"  experiment groups      : exp__* in "
              f"{exp_name(m)}_#{args.stamp}" for m in args.consensus],
            "Sanity plot jobs submitted:",
        ]
        for scenario, sbatch_out in submitted:
            summary_lines.append(f"  - {scenario}: {sbatch_out}")
        if HEALTH_REPORT_FAILURES:
            summary_lines.append("HEALTH REPORTS THAT DID NOT RUN "
                                 "(completeness UNKNOWN for these stages):")
            summary_lines += [f"  - {f}" for f in HEALTH_REPORT_FAILURES]
        summary_lines.append(f"Full log: {log_file}")
        summary_lines.append(f"Artifacts archive: {archive_path}")
        export = os.path.join("Data_Export", run_exp_name(args.stamp, consensus))
        if args.pack_results:
            summary_lines.append(f"Full results    : {export}/calibration, experiment "
                                 "(packing job submitted below)")
        if args.prepare_figures:
            summary_lines.append("Figure data     : Data/figures/ (prepared below)"
                                 + (f", packed into {export}/figures/" if args.pack_results else ""))

        for line in summary_lines:
            _log(log_fh, line, console=True)

        write_artifacts_archive(archive_path, args.stamp, log_file,
                                args.consensus)
        step("artifacts archive", os.path.isfile(archive_path), archive_path)

        if args.prepare_figures:
            _log(log_fh, "\n===== Preparing the figure data =====")
            start("figure data")
            prepare_figures(args.stamp, log_fh, args.consensus, args.runner,
                            args.exp_seeds, args.pack_results)
            done("figure data")

        if args.pack_results:
            _log(log_fh, "\n===== Packing results for download =====")
            packed = compress_results(args.stamp, log_fh, consensus)
            if packed is not None:
                _say(log_fh, f"pack job submitted: {export}/ when it finishes")
            job = _SBATCH_JOB_ID_RE.search(packed or "")
            step("pack job submitted", packed is not None,
                 f"pack_job={job.group(1)}" if job else "no job id")


if __name__ == "__main__":
    main()
