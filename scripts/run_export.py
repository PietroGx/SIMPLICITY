#!/usr/bin/env python3
"""A run export (GLOSSARY.md): one run's data in Data_Export/<run>/, and the way back.

    Data_Export/<run>/              <run> = run_exp_name(stamp, consensus)
        calibration/   calibration_partN.tar.xz: cal_1 + cal_2 groups, the auto calibration experiment
        experiment/    experiment_partN.tar.xz: the production groups, the sanity grid
        figures/       the studio pack (layout.py pack) and records/
        MANIFEST.txt   what each folder holds, checksums, the restore command

A run directory's 02_Simulations, 03_Repeats and 04_Output entries go to the
part of their group; the rest of it (01_Settings, setup_data, Fit_results,
05_Plots, experiment_state.json, slurm/, ...) is shared and goes into both, so
either part restores on its own into a usable experiment directory.

    python -I scripts/run_export.py plan     --stamp S [--consensus M]
    python -I scripts/run_export.py pack     --stamp S [--consensus M] [--parts calibration,experiment] [--slurm]
    python -I scripts/run_export.py finalize --stamp S [--consensus M] [--store B] [--log LOG] [--keep-data] [--repack]
    python -I scripts/run_export.py restore  Data_Export/<run> [calibration|experiment|figures|all] [--force-hash]
    python -I scripts/run_export.py repack   --stamp S [--consensus M] [--store B] [--delete-data] [--no-warm]

Run from the repo root: Data/ and Data_Export/ are the cwd's. On a cluster,
scripts/restore_run.sh and scripts/repack_run.sh submit restore and repack as
Slurm jobs; the pipeline submits pack, stage2_check.sh submits finalize.
"""
import argparse
import datetime
import filecmp
import glob
import hashlib
import json
import os
import re
import shlex
import shutil
import subprocess
import sys
import tarfile

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path[:0] = [REPO, os.path.join(REPO, "scripts", "experiments_pipeline"),
                os.path.join(REPO, "figures_data_processing")]
ROOT = os.getcwd()
PKG = os.path.join(REPO, "scripts", "package_simplicity_data.sh")
PACK_CACHE = os.path.join(REPO, "figures_data_processing", "pack_cache.sh")

import simplicity.dir_manager as dm  # noqa: E402
import impact_long_shedders_config as cfg  # noqa: E402
import calibration_data  # noqa: E402
import layout  # noqa: E402

PARTS = ("calibration", "experiment")
FIG = "figures"
RECORDS = "records"
MANIFEST = "MANIFEST.txt"
SPLIT = ("02_Simulations", "03_Repeats", "04_Output")
HOLDS = {
    "calibration": "raw output of the cal_1 and cal_2 groups (calib_long__*, calib_std__*) "
                   "and the auto calibration experiment",
    "experiment": "raw output of the production groups (exp__*) and the sanity grid",
    FIG: "the studio pack (layout.py unpack) and records/: recorded settings, "
         "code_version.json, Fit_results, the calibration table, pipeline logs, sanity and fit plots",
}


def rel(p):
    return os.path.relpath(os.path.abspath(p), ROOT)


def sha256(p):
    s = hashlib.sha256()
    with open(p, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 20), b""):
            s.update(b)
    return s.hexdigest()


def export_dir(stamp, consensus):
    return os.path.join(ROOT, "Data_Export", cfg.run_exp_name(stamp, consensus))


def pipeline_log(stamp):
    return os.path.join(ROOT, "Data", "logs", "pipeline", f"{cfg.EXP_NAME}_pipeline_#{stamp}.log")


def say(msg, log=None):
    print(msg, flush=True)
    if log:
        with open(log, "a") as fh:
            fh.write(msg + "\n")


# ---------------------------------------------------------------- the split

def _part_of_group(g):
    return {"calib_long": "calibration", "calib_std": "calibration",
            "exp": "experiment"}.get(cfg.phase_of(g or ""))


def _sim_groups(d):
    try:
        with open(os.path.join(d, dm.SETTINGS_DIRNAME, "settings.json")) as fh:
            sims = json.load(fh).get("simulations", [])
        return {int(r["id"]): r["group"] for r in sims if "group" in r}
    except (OSError, ValueError, KeyError, TypeError):
        return {}


def plan(stamp, consensus):
    """{part: (owned, shared)}, absolute paths: a group's entries to its part,
    the sanity grid to experiment, the auto calibration experiment to
    calibration, the rest of a run directory to both."""
    out = {p: ([], []) for p in PARTS}
    auto = cfg.auto_calibration_dir(stamp)
    for d in cfg.run_export_dirs(stamp, consensus):
        if not os.path.isdir(d):
            continue
        if d == auto:
            out["calibration"][0].append(d)
            continue
        sims = _sim_groups(d)
        for e in sorted(os.listdir(d)):
            p = os.path.join(d, e)
            if e == "sanity":
                out["experiment"][0].append(p)
                continue
            if not (e in SPLIT and os.path.isdir(p) and not os.path.islink(p)):
                for x in PARTS:
                    out[x][1].append(p)
                continue
            for n in sorted(os.listdir(p)):
                if e == dm.SIMULATIONS_DIRNAME:
                    m = re.match(r"sim_(\d+)__", n)
                    g = sims.get(int(m.group(1))) if m else None
                else:
                    g = n
                part, q = _part_of_group(g), os.path.join(p, n)
                for x in ([part] if part else PARTS):
                    out[x][0 if part else 1].append(q)
    return out


# ---------------------------------------------------------------- pack

def pack_parts(stamp, consensus, parts=PARTS):
    ex, pl, ok = export_dir(stamp, consensus), plan(stamp, consensus), True
    for part in parts:
        owned, shared = pl[part]
        folder = os.path.join(ex, part)
        os.makedirs(folder, exist_ok=True)
        with open(os.path.join(folder, f"{part}.paths"), "w") as fh:
            fh.writelines([f"owned\t{rel(p)}\n" for p in owned] + [f"shared\t{rel(p)}\n" for p in shared])
        if not owned:
            say(f"[export] ERROR: nothing of {part} on disk for {cfg.run_exp_name(stamp, consensus)}")
            ok = False
            continue
        cmd = ["bash", PKG] + [x for p in owned + shared for x in ("--path", rel(p))]
        cmd += ["--base", ROOT, "--out", folder, "--name", part]
        say(f"[export] {part}: {len(owned)} owned + {len(shared)} shared path(s) -> {rel(folder)}/")
        ok &= subprocess.run(cmd, cwd=ROOT).returncode == 0
    return ok


def submit(argv, name, cpus, mem, time, out):
    """sbatch this script with argv; prints "Submitted batch job N"."""
    q = os.environ.get("SIMPLICITY_SLURM_QOS") or os.environ.get("SBATCH_QOS")
    wrap = " ".join(shlex.quote(x) for x in [sys.executable, "-I", os.path.abspath(__file__), *argv])
    os.makedirs(os.path.dirname(out), exist_ok=True)
    cmd = ["sbatch", "--parsable", *([f"--qos={q}"] if q else []), f"--job-name={name}",
           f"--cpus-per-task={cpus}", f"--mem={mem}", f"--time={time}", f"--chdir={ROOT}",
           f"--output={out}", f"--wrap=cd {shlex.quote(ROOT)} && {wrap}"]
    r = subprocess.run(cmd, capture_output=True, text=True)
    if r.returncode != 0:
        print(f"ERROR: sbatch refused {name}: {(r.stdout + r.stderr).strip()}")
        return 1
    print(f"Submitted batch job {r.stdout.strip().split(';')[0]}")
    return 0


# ---------------------------------------------------------------- records

def _top_files(d):
    return [os.path.join(d, f) for f in sorted(os.listdir(d))
            if os.path.isfile(os.path.join(d, f))] if os.path.isdir(d) else []


def record_paths(stamp, consensus):
    """The run's small records, copied into figures/records/ as a readable folder."""
    cal, run, auto = cfg.calibration_dir(stamp), cfg.run_dir(stamp, consensus), cfg.auto_calibration_dir(stamp)
    out = _top_files(cfg.setup_dir(stamp, consensus))
    for d in dict.fromkeys([cal, run]):
        fr = os.path.join(d, "Fit_results")
        out += [os.path.join(a, f) for a, _, fs in os.walk(fr) for f in sorted(fs)]
        out += _top_files(os.path.join(d, "05_Plots"))
    out += _top_files(os.path.join(auto, "05_Plots"))
    out += [cfg.sanity_plot_path(stamp, consensus),
            os.path.join(ROOT, "Data", "pipeline_artifacts", f"{cfg.EXP_NAME}_#{stamp}_artifacts.zip")]
    mine = re.compile(rf"^{re.escape(cfg.EXP_NAME)}_.*#{re.escape(str(stamp))}([._]|$)")
    out += [p for p in _top_files(os.path.join(ROOT, "Data", "logs", "pipeline"))
            if mine.match(os.path.basename(p))]
    return [p for p in dict.fromkeys(out)
            if os.path.isfile(p) and os.path.basename(p) not in layout.PATIENT]


def write_records(stamp, consensus):
    dest = os.path.join(export_dir(stamp, consensus), FIG, RECORDS)
    shutil.rmtree(dest, ignore_errors=True)
    for p in record_paths(stamp, consensus):
        q = os.path.join(dest, rel(p))
        os.makedirs(os.path.dirname(q), exist_ok=True)
        shutil.copy2(p, q)
    return dest


# ---------------------------------------------------------------- verify

def _entries(p):
    """What `find p` prints: p and everything under it, symlinks not followed."""
    if os.path.isdir(p) and not os.path.islink(p):
        return 1 + sum(len(ds) + len(fs) for _, ds, fs in os.walk(p))
    return 1 if os.path.lexists(p) else 0


def read_paths(folder, part):
    f = os.path.join(folder, f"{part}.paths")
    rows = [l.rstrip("\n").split("\t") for l in open(f) if l.strip()] if os.path.isfile(f) else []
    return [p for k, p in rows if k == "owned"], [p for k, p in rows if k == "shared"]


def verify_part(folder, part):
    """(files, problems): the pack's own verification (full decompression,
    member count) recorded in <part>.verified, every checksum recomputed, and the
    source counted again, so a write after the pack shows."""
    v, probs, files = os.path.join(folder, f"{part}.verified"), [], []
    if not os.path.isfile(v):
        return [], [f"{part}: no {part}.verified (the pack did not finish or did not verify)"]
    rows = [l.split() for l in open(v) if l.strip()]
    on_disk = sorted(os.path.basename(a) for a in glob.glob(os.path.join(folder, f"{part}_part*.tar.xz")))
    if sorted(r[0] for r in rows) != on_disk or not rows:
        probs.append(f"{part}: archives on disk {on_disk} != verified {[r[0] for r in rows]}")
    for name, n, sha in rows:
        p = os.path.join(folder, name)
        if not os.path.isfile(p) or sha256(p) != sha:
            probs.append(f"{part}: {name} checksum differs from the verified one")
        else:
            files.append((f"{part}/{name}", os.path.getsize(p), int(n), sha))
    owned, shared = read_paths(folder, part)
    if not owned:
        probs.append(f"{part}: holds no group")
    now = sum(_entries(os.path.join(ROOT, p)) for p in owned + shared)
    packed = sum(int(r[1]) for r in rows)
    if now != packed:
        probs.append(f"{part}: the source has {now} entries now, the archives {packed}")
    return files, probs


def _tar_count(p):
    n = 0
    with tarfile.open(p, "r:gz") as t:
        for m in t:
            n += 1
            if m.isreg():
                f = t.extractfile(m)
                while f.read(1 << 20):
                    pass
    return n


def verify_figures(folder, base, stamp, exp_name):
    probs, files = [], []
    ms = glob.glob(os.path.join(folder, "*.manifest.txt"))
    if len(ms) != 1:
        return [], [f"figures: {len(ms)} studio manifests in {rel(folder)} (want 1)"]
    name, st, h, rows = layout.read_manifest(ms[0])
    if (name, st) != (exp_name, str(stamp)):
        probs.append(f"figures: the studio pack is of {name} #{st}, not {exp_name} #{stamp}")
    tag, counts = layout.exp_tag(stamp, exp_name), {}
    for f, n, sha in rows:
        p = os.path.join(folder, f)
        if not os.path.isfile(p) or sha256(p) != sha:
            probs.append(f"figures: {f} missing or checksum differs from its manifest")
            continue
        try:
            got = _tar_count(p)
        except (OSError, tarfile.TarError, EOFError) as e:
            got = f"unreadable ({e})"
        if got != n:
            probs.append(f"figures: {f} holds {got} members, its manifest says {n}")
        sec = next((s for s in layout.SECTIONS if f.startswith(f"{tag}_{s}_{h}_")), None)
        counts[sec] = counts.get(sec, 0) + n
        files.append((f"{FIG}/{f}", os.path.getsize(p), n, sha))
    files.append((f"{FIG}/{os.path.basename(ms[0])}", os.path.getsize(ms[0]), 0, sha256(ms[0])))
    if layout.EXPLORATION not in counts:
        probs.append("figures: no exploration section")
    root = layout.root_dir(base, stamp, exp_name)
    try:
        now = {s: len(layout.section_files(root, s, h)) for s in layout.SECTIONS}
        now = {s: n for s, n in now.items() if n}
        if now != counts:
            probs.append(f"figures: the store holds {now} files per section now, the pack {counts}")
    except SystemExit as e:
        probs.append(f"figures: {e}")
    recs = os.path.join(folder, RECORDS)
    for d, _, fs in os.walk(recs):
        for f in sorted(fs):
            p = os.path.join(d, f)
            files.append((os.path.relpath(p, os.path.dirname(folder)), os.path.getsize(p), 0, sha256(p)))
    return files, probs


# ---------------------------------------------------------------- manifest

def write_manifest(stamp, consensus, base, files, probs):
    ex = export_dir(stamp, consensus)
    run = cfg.run_exp_name(stamp, consensus)
    try:
        commit = subprocess.run(["git", "-C", REPO, "rev-parse", "HEAD"], capture_output=True,
                                text=True).stdout.strip() or "unknown"
    except OSError:
        commit = "unknown"
    L = [f"run export\t{run}", f"stamp\t{stamp}", f"consensus\t{consensus}",
         f"studio\t{cfg.exp_name(consensus)}\t{rel(base)}",
         f"written\t{datetime.datetime.now().isoformat(timespec='seconds')}", f"commit\t{commit}",
         f"verified\t{'yes' if not probs else 'NO: ' + '; '.join(probs)}", ""]
    gone = calibration_data.read_record(stamp, consensus)
    for part in PARTS + (FIG,):
        L.append(f"{part}/\t{HOLDS[part]}")
        if part == "calibration" and gone:
            L += [f"  note\t{ph}: seed directories under 04_Output deleted after the phase "
                  f"({', '.join(f'{e}: {len(g)} group(s)' for e, g in v.get('groups', {}).items())}, "
                  f"{v.get('bytes', 0)} bytes, {v.get('status')}); its result is in records/, "
                  f"the list in {calibration_data.RECORD_FILENAME}" for ph, v in gone.items()]
        if part in PARTS:
            owned, shared = read_paths(os.path.join(ex, part), part)
            L += [f"  owned\t{p}" for p in owned] + [f"  shared\t{p}" for p in shared]
        L += [f"  {'record' if f'/{RECORDS}/' in f else 'file'}\t{f}\t{size}\t{n}\t{sha}"
              for f, size, n, sha in files if f.startswith(part + "/")]
        L.append("")
    L += ["restore, from the repo root (on a login node it submits itself as a Slurm job):",
          f"    bash scripts/restore_run.sh {rel(ex)} all",
          f"    bash scripts/restore_run.sh {rel(ex)} calibration     # or experiment, figures", ""]
    f = os.path.join(ex, MANIFEST)
    with open(f + ".tmp", "w") as fh:
        fh.write("\n".join(L))
    os.replace(f + ".tmp", f)
    return f


def read_manifest(ex):
    m = {"owned": {}, "shared": {}, "files": {}, "fields": {}}
    part = None
    for line in open(os.path.join(ex, MANIFEST)):
        line = line.rstrip("\n")
        f = line.split("\t")
        if re.match(r"^[a-z]+/\t", line):
            part = f[0][:-1]
        elif line.startswith("  ") and part:
            k = f[0].strip()
            if k in ("owned", "shared"):
                m[k].setdefault(part, []).append(f[1])
            elif k in ("file", "record"):
                m["files"].setdefault(part, []).append((k, f[1], int(f[2]), int(f[3]), f[4]))
        elif len(f) >= 2 and not line.startswith(" "):
            m["fields"][f[0]] = f[1:]
    return m


# ---------------------------------------------------------------- delete

def _protected(t):
    """Patient files and fig1/ under t: never packed, never deleted."""
    out = []
    for d, ds, fs in os.walk(t):
        out += [os.path.join(d, x) for x in ds if x in layout.LOCAL]
        out += [os.path.join(d, x) for x in fs if x in layout.PATIENT]
        ds[:] = [x for x in ds if x not in layout.LOCAL]
    return out


def deletion_targets(stamp, consensus, base):
    return list(dict.fromkeys(cfg.run_export_dirs(stamp, consensus)
                              + [layout.root_dir(base, stamp, cfg.exp_name(consensus))]))


def safe_target(t):
    """Why t may not be deleted, or None: only a real directory strictly inside Data/."""
    data = os.path.abspath(dm.get_data_dir())
    a = os.path.abspath(t)
    if not a.startswith(data + os.sep):
        return f"{t} is not inside {data}"
    if os.path.islink(a) or not os.path.isdir(a):
        return f"{t} is not a directory"
    if not os.path.realpath(a).startswith(os.path.realpath(data) + os.sep):
        return f"{t} resolves outside {data}"
    return None


def delete_run(targets, log=None):
    for t in map(os.path.abspath, targets):
        if not os.path.lexists(t):
            continue
        keep = _protected(t)
        if not keep:
            shutil.rmtree(t)
            say(f"[export] deleted {rel(t)}", log)
            continue
        hold = {os.path.abspath(k) for k in keep}
        for d, ds, fs in os.walk(t, topdown=False):
            for f in fs:
                p = os.path.join(d, f)
                if not any(p == k or p.startswith(k + os.sep) for k in hold):
                    os.remove(p)
            if d != t and not any(d == k or d.startswith(k + os.sep) or k.startswith(d + os.sep)
                                  for k in hold):
                shutil.rmtree(d, ignore_errors=True)
        say(f"[export] deleted {rel(t)} except {', '.join(rel(k) for k in keep)}", log)


# ---------------------------------------------------------------- finalize

def last_summary(log, pattern):
    """(verdict, line number) of the last line matching pattern, or (None, -1)."""
    got = (None, -1)
    if log and os.path.isfile(log):
        for i, line in enumerate(open(log, errors="replace")):
            m = re.search(pattern, line)
            if m:
                got = (m.group(1), i)
    return got


def fingerprint(paths):
    out = {}
    for p in paths:
        a = os.path.join(ROOT, p)
        for d, _, fs in os.walk(a) if os.path.isdir(a) else [(os.path.dirname(a), [], [os.path.basename(a)])]:
            for f in fs:
                q = os.path.join(d, f)
                if os.path.isfile(q):
                    out[rel(q)] = sha256(q)
    return out


def finalize(stamp, consensus, base, log=None, keep_data=False, repack=False):
    """Records, verification, MANIFEST.txt, then the run's Data/ deleted if
    every condition holds; the reasons it was kept otherwise. 0 if verified."""
    ex = export_dir(stamp, consensus)
    exp_name, smoke = cfg.exp_name(consensus), cfg.EXP_NAME.startswith(cfg.SMOKE_PREFIX)
    write_records(stamp, consensus)
    files, probs = [], []
    for part in PARTS:
        f, p = verify_part(os.path.join(ex, part), part)
        files, probs = files + f, probs + p
    f, p = verify_figures(os.path.join(ex, FIG), base, stamp, exp_name)
    files, probs = files + f, probs + p
    man = write_manifest(stamp, consensus, base, files, probs)
    lines = [f"  manifest  {rel(man)}"] + [f"  NOT VERIFIED: {x}" for x in probs]

    why = list(probs and ["the export did not verify"])
    if keep_data:
        why.append("--keep-data")
    s1, i1 = last_summary(log, rf"===== run summary {re.escape(cfg.EXP_NAME)} #{re.escape(str(stamp))}: (PASS|FAIL) =====")
    if s1 != "PASS":
        why.append(f"stage 1 summary {s1 or 'not in ' + str(log)}")
    if not repack:
        s2, i2 = last_summary(log, rf"===== stage 2 summary #{re.escape(str(stamp))}: (PASS|FAIL) =====")
        if s2 != "PASS" or i2 < i1:
            why.append(f"stage 2 summary {s2 if i2 > i1 else 'not in the log after stage 1'}")
    targets = deletion_targets(stamp, consensus, base)
    unsafe = [u for u in (safe_target(t) for t in targets if os.path.lexists(t)) if u]
    why += unsafe
    cal = sum(read_paths(os.path.join(ex, "calibration"), "calibration"), [])
    before = fingerprint(cal) if smoke and not why else None
    if why:
        lines.append(f"  Data/ kept: {'; '.join(why)}")
    else:
        delete_run(targets, log)
        lines.append("  Data/ deleted: " + ", ".join(rel(t) for t in targets))
    if before is not None:
        try:
            restore(ex, "calibration")
            same = fingerprint(cal) == before
        except SystemExit as e:
            same = False
            lines.append(f"  smoke restore: {e}")
        lines.append(f"  smoke restore of calibration/: {'identical' if same else 'DIFFERS'} "
                     f"({len(before)} files)")
        probs += [] if same else ["smoke restore differs"]
    say("\n".join([f"\n===== export summary #{stamp}: {'PASS' if not probs else 'FAIL'} ====="] + lines), log)
    return 0 if not probs else 1


# ---------------------------------------------------------------- restore

def _under(name, roots):
    return any(name == r or name.startswith(r + "/") for r in roots)


def restore_part(ex, part, m):
    owned, shared = m["owned"].get(part, []), m["shared"].get(part, [])
    run = m["fields"]["run export"][0]
    stage = os.path.join(ROOT, "Data", f".restore_{part}_{re.sub(r'[^A-Za-z0-9_-]', '_', run)}")
    shutil.rmtree(stage, ignore_errors=True)
    os.makedirs(stage)
    try:
        for _, f, _, n, _ in m["files"].get(part, []):
            a = os.path.join(ex, f)
            names = subprocess.run(["tar", "-I", "pixz", "-tf", a], capture_output=True, text=True, check=True).stdout.splitlines()
            kinds = subprocess.run(["tar", "-I", "pixz", "-tvf", a], capture_output=True, text=True, check=True).stdout.splitlines()
            bad = [x for x, k in zip(names, kinds) if k[:1] not in "-d" or x.startswith("/")
                   or ".." in x.split("/") or not _under(x.rstrip("/"), owned + shared)]
            if bad or len(names) != n:
                raise SystemExit(f"[restore] REFUSING {part}: {f} holds {len(names)} members (manifest {n})"
                                 + (f", outside its paths: {bad[:3]}" if bad else ""))
            subprocess.run(["tar", "-I", "pixz", "-xf", a, "-C", stage, "--no-same-owner"], check=True)
        moves, conflicts = [], []
        for d, _, fs in os.walk(stage):
            for x in fs:
                src = os.path.join(d, x)
                dst = os.path.join(ROOT, os.path.relpath(src, stage))
                if not os.path.lexists(dst):
                    moves.append((src, dst))
                elif os.path.islink(dst) or not os.path.isfile(dst) or not filecmp.cmp(src, dst, shallow=False):
                    conflicts.append(rel(dst))
        if conflicts:
            raise SystemExit(f"[restore] REFUSING {part}, nothing changed: would overwrite "
                             f"{len(conflicts)} file(s) in Data/: {', '.join(conflicts[:5])}")
        for d, _, _ in os.walk(stage):
            os.makedirs(os.path.join(ROOT, os.path.relpath(d, stage)), exist_ok=True)
        for src, dst in moves:
            os.rename(src, dst)
        print(f"[restore] {part}: {len(moves)} files into Data/", flush=True)
    finally:
        shutil.rmtree(stage, ignore_errors=True)


def restore(ex, which="all", force_hash=False):
    m = read_manifest(ex)
    parts = PARTS + (FIG,) if which == "all" else (which,)
    bad = [f"{f}: missing" if not os.path.isfile(os.path.join(ex, f)) else f"{f}: checksum differs"
           for part in parts for _, f, size, _, sha in m["files"].get(part, [])
           if not os.path.isfile(os.path.join(ex, f)) or os.path.getsize(os.path.join(ex, f)) != size
           or sha256(os.path.join(ex, f)) != sha]
    if bad:
        raise SystemExit("[restore] REFUSING, nothing changed:\n  " + "\n  ".join(bad))
    for part in parts:
        if not m["files"].get(part):
            raise SystemExit(f"[restore] REFUSING: {rel(ex)}/{MANIFEST} lists no {part}/ archive")
    stamp = m["fields"]["stamp"][0]
    exp_name, base = m["fields"]["studio"]
    fig_root = layout.root_dir(os.path.join(ROOT, base), stamp, exp_name)
    if FIG in parts and os.path.lexists(fig_root):
        raise SystemExit(f"[restore] REFUSING figures: {rel(fig_root)} exists")
    taken = [p for part in parts for p in m["owned"].get(part, []) if os.path.lexists(os.path.join(ROOT, p))]
    if taken:
        raise SystemExit(f"[restore] REFUSING, nothing changed: already in Data/: {', '.join(taken[:5])}")
    for part in parts:
        if part in PARTS:
            restore_part(ex, part, m)
    if FIG in parts:
        studio = [f for k, f, *_ in m["files"][FIG] if k == "file" and f.endswith(".manifest.txt")]
        root, h, log = layout.unpack(os.path.join(ex, studio[0]), os.path.join(ROOT, base), force_hash)
        print("\n".join(f"[restore] {l}" for l in log) + f"\n[restore] figures: {rel(root)} at build hash {h}")


# ---------------------------------------------------------------- repack

def repack(stamp, consensus, base, delete_data=False, warm=True):
    ex = export_dir(stamp, consensus)
    ok = pack_parts(stamp, consensus)
    try:
        seeds = json.load(open(os.path.join(cfg.setup_dir(stamp, consensus), "experiment_settings.json")))["seeds"]["exp"]
    except (OSError, ValueError, KeyError):
        seeds = 50
        say(f"[export] no recorded seeds.exp; the grid gate reads {seeds}")
    env = dict(os.environ, STAMP=str(stamp), EXP_NAME=cfg.exp_name(consensus), STORE=os.path.abspath(base),
               SEEDS=str(seeds), DEST=os.path.join(ex, FIG))
    rc = subprocess.run(["bash", PACK_CACHE, "--here"] + ([] if warm else ["--no-warm"]), cwd=ROOT, env=env).returncode
    if rc != 0:
        say(f"[export] the studio pack exited {rc}: Data/ kept")
    if not ok:
        say("[export] a data part failed to pack: Data/ kept")
    return finalize(stamp, consensus, base, pipeline_log(stamp),
                    keep_data=not (delete_data and ok and rc == 0), repack=True) or (0 if ok and rc == 0 else 1)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    run_args = lambda p: (p.add_argument("--stamp", required=True, type=cfg.check_stamp),
                          p.add_argument("--consensus", default=cfg.DEFAULT_CONSENSUS, choices=cfg.CONSENSUS_MODES))
    store_arg = lambda p: p.add_argument("--store", default=os.path.join("Data", "figures"),
                                         help="the figure store base [Data/figures]")
    p = sub.add_parser("plan"); run_args(p)
    p = sub.add_parser("pack"); run_args(p)
    p.add_argument("--parts", default=",".join(PARTS))
    p.add_argument("--slurm", action="store_true", help="submit as a Slurm job (16 CPUs, 32G, 12 h)")
    p = sub.add_parser("finalize"); run_args(p); store_arg(p)
    p.add_argument("--log", default=None, help="the pipeline log [Data/logs/pipeline/<name>_pipeline_#S.log]")
    p.add_argument("--keep-data", action="store_true")
    p.add_argument("--repack", action="store_true", help="no stage 2 summary required")
    p = sub.add_parser("restore")
    p.add_argument("export")
    p.add_argument("which", nargs="?", default="all", choices=PARTS + (FIG, "all"))
    p.add_argument("--force-hash", action="store_true", help="figures at another build hash")
    p = sub.add_parser("repack"); run_args(p); store_arg(p)
    p.add_argument("--delete-data", action="store_true")
    p.add_argument("--no-warm", action="store_true")
    a = ap.parse_args(argv)

    if a.cmd == "plan":
        for part, (owned, shared) in plan(a.stamp, a.consensus).items():
            print(f"{part}/")
            print("\n".join([f"  owned   {rel(x)}" for x in owned] + [f"  shared  {rel(x)}" for x in shared]))
        return 0
    if a.cmd == "pack":
        parts = [x for x in a.parts.split(",") if x]
        if set(parts) - set(PARTS):
            ap.error(f"--parts: {', '.join(PARTS)}")
        if a.slurm:
            return submit(["pack", "--stamp", a.stamp, "--consensus", a.consensus, "--parts", ",".join(parts)],
                          f"{cfg.SMOKE_PREFIX if cfg.EXP_NAME.startswith(cfg.SMOKE_PREFIX) else ''}pack_#{a.stamp}",
                          16, "32G", "12:00:00",
                          os.path.join(ROOT, "Data", "logs", "packaging", f"{cfg.EXP_NAME}_pack_#{a.stamp}_%j.out"))
        return 0 if pack_parts(a.stamp, a.consensus, parts) else 1
    if a.cmd == "finalize":
        return finalize(a.stamp, a.consensus, a.store, a.log or pipeline_log(a.stamp), a.keep_data, a.repack)
    if a.cmd == "restore":
        restore(os.path.abspath(a.export), a.which, a.force_hash)
        return 0
    return repack(a.stamp, a.consensus, a.store, a.delete_data, not a.no_warm)


if __name__ == "__main__":
    sys.exit(main())
