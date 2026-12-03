#!/usr/bin/env python3
"""Verification for the two consensus modes, argmax and distribution.

Exercises the actual dispatch with run_experiment_phase_script stubbed,
per the repo rule that "the config is correct" is not verification.

Run from the repo root:
    python tests/test_consensus_pipelines.py
"""
import atexit
import os
import shutil
import sys
import tempfile

import pandas as pd

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                os.pardir, 'scripts', 'experiments_pipeline'))

import simplicity.dir_manager as dm

import impact_long_shedders_config as cfg
import impact_long_shedders_exp as exp

# A scratch Data/ for the whole module. Not os.chdir: dm captured an ABSOLUTE
# _data_dir at import (dir_manager.py:31) and does not follow the cwd, so the
# orchestrator sections below wrote experiment_state.json into the live Data/
# for stamps 99 (both modes) and 998. The reference parameters come along, so
# the stages still read this machine's standard_values.json.
_SCRATCH = tempfile.mkdtemp(prefix='test_consensus_pipelines_')
shutil.copytree(os.path.join(dm.get_data_dir(), '00_Reference_parameters'),
                os.path.join(_SCRATCH, '00_Reference_parameters'))
dm.set_data_dir(_SCRATCH)
atexit.register(shutil.rmtree, _SCRATCH, True)

_fails = []


def check(label, got, want):
    ok = got == want
    if not ok:
        _fails.append(label)
    print(f"  {'ok  ' if ok else 'FAIL'} {label:52s} got={got!r}")


ROW = {
    "scenario_name": "HIV_high", "tau_3_long": 109.0, "long_shedders_ratio": 0.12,
    "susceptibility_long": 1.0, "R": 1.03, "IH_virus_emergence_rate": 0.0,
    "R_long": 3.0, "nucleotide_substitution_rate_long": 8.8e-05,
    "nucleotide_substitution_rate": 1.4e-04,
}
CONTROL = dict(ROW, scenario_name="control", long_shedders_ratio=0.0,
               nucleotide_substitution_rate_long=float("nan"))


def test_builder():
    for mode in cfg.CONSENSUS_MODES:
        _, fixed, seeds = cfg.build_exp_scenario_settings(pd.Series(ROW), 30, mode)()
        check(f"builder carries consensus={mode}", fixed.get("consensus"), mode)
        check(f"builder seeds ({mode})", seeds, 30)
    _, fixed, _ = cfg.build_exp_scenario_settings(pd.Series(ROW), 30)()
    check("builder defaults to distribution",
          fixed.get("consensus"), "distribution")
    check("and DEFAULT_CONSENSUS says so", cfg.DEFAULT_CONSENSUS,
          "distribution")
    try:
        cfg.build_exp_scenario_settings(pd.Series(ROW), 30, "nonsense")
        check("bad consensus rejected", False, True)
    except ValueError:
        check("bad consensus rejected", True, True)
    # The DEFAULT mode owns the bare name; the other one is suffixed. Tied
    # together on purpose: flipping one without the other would silently put
    # default runs under a suffix and the investigation mode under the bare
    # name, and every reader keyed on the name would follow it.
    check("the default mode owns the bare experiment name",
          cfg.exp_name(cfg.DEFAULT_CONSENSUS), cfg.EXP_NAME)
    check("argmax is the suffixed one",
          cfg.exp_name("argmax"), cfg.EXP_NAME + "_amx")
    check("exactly one mode is unsuffixed",
          sum(1 for m in cfg.CONSENSUS_MODES
              if cfg.exp_name(m) == cfg.EXP_NAME), 1)
    check("every mode has a distinct name",
          len({cfg.exp_name(m) for m in cfg.CONSENSUS_MODES}),
          len(cfg.CONSENSUS_MODES))


def test_calibration_states_its_consensus():
    """Both calibration stages must WRITE consensus into fixed_params.

    They used to inherit it from standard_values.json, which is machine-local
    and gitignored -- and read_standard_parameters_values merges that file
    OVER the code defaults, so the mode a calibration ran under was a
    property of the host, not of the pipeline. Two machines could calibrate
    the same --stamp differently and nothing would say so.
    """
    ranges = {'min': 1e-4, 'max': 1e-2, 'steps': 3}
    for label, build in (('cal_1', cfg.build_cal1_settings),
                         ('cal_2', cfg.build_cal2_settings)):
        _, fixed, _ = build(2, ranges)()
        check(f"{label} states a consensus mode",
              fixed.get("consensus"), cfg.DEFAULT_CONSENSUS)
        _, fixed, _ = build(2, ranges, consensus="argmax")()
        check(f"{label} honours an explicit override",
              fixed.get("consensus"), "argmax")

    # the whole point: calibration and the experiment phase agree by default
    _, cal1, _ = cfg.build_cal1_settings(2, ranges)()
    _, cal2, _ = cfg.build_cal2_settings(2, ranges)()
    _, exp3, _ = cfg.build_exp_scenario_settings(pd.Series(ROW), 2)()
    check("all three stages default to the same consensus mode",
          {cal1["consensus"], cal2["consensus"], exp3["consensus"]},
          {cfg.DEFAULT_CONSENSUS})


def test_orchestrator_refuses_two_modes():
    """One calibration cannot serve two consensus modes, so the orchestrator
    must refuse rather than silently calibrate under one and run under both."""
    import run_impact_long_shedders_pipeline as r
    argv = sys.argv
    sys.argv = ['run', '--stamp', '999',
                '--consensus', 'distribution', 'argmax']
    try:
        r.main()
        check("two modes refused", False, True)
    except SystemExit as exc:
        text = str(exc)
        check("two modes refused, naming both",
              'argmax' in text and 'distribution' in text, True)
    except Exception as exc:                                    # noqa: BLE001
        check("two modes refused", f'{type(exc).__name__}: {exc}', 'SystemExit')
    finally:
        sys.argv = argv
    check("no stray pipeline log was written",
          os.path.isfile(os.path.join('Data', 'logs', 'pipeline',
                                      'impact_long_shedders_pipeline_#999.log')),
          False)


def test_dispatch():
    """Run exp.main() for both pipelines with the dispatcher stubbed."""
    table = pd.DataFrame([CONTROL, ROW])
    exp.load_calibration_table = lambda path: table
    exp.set_slurm_resource_env = lambda *a, **k: None

    assert hasattr(exp, 'run_experiment_phase_script'), (
        'the stage was rewired; this stub would not intercept and the test '
        'would run real simulations')

    for mode in cfg.CONSENSUS_MODES:
        seen = []

        def record(runner, stamp, settings_func, name, append=True, _s=seen):
            varying, fixed, n_seeds = settings_func()
            groups = [g['name'] for g in varying['_scenario_groups']]
            _s.append((name, groups, [g.get('consensus') for g in
                                      varying['_scenario_groups']], n_seeds,
                       append))
            return groups

        exp.run_experiment_phase_script = record
        sys.argv = ['exp', '--stamp', '99', '--runner', 'serial',
                    '--seeds', '30', '--consensus', mode]
        exp.main()

        # ONE dispatch for the whole phase since 8e, not one per scenario
        check(f"{mode}: one dispatch for the phase", len(seen), 1)
        name, groups, consensus, n_seeds, append = seen[0]
        check(f"{mode}: into the run's experiment", name, cfg.exp_name(mode))
        check(f"{mode}: both scenarios as groups", groups,
              [cfg.exp_group('control'), cfg.exp_group('HIV_high')])
        check(f"{mode}: consensus reached every group",
              sorted(set(consensus)), [mode])
        check(f"{mode}: seeds reached the phase", n_seeds, 30)
        check(f"{mode}: appended, never overwriting the calibration",
              append, True)

    # the two modes must not share an experiment name
    check("the two modes' experiment names do not collide",
          cfg.exp_name('argmax') == cfg.exp_name('distribution'), False)


# ---------------------------------------------------------------------------
# sanity plots: one grid per consensus pipeline
# ---------------------------------------------------------------------------
import io
import contextlib
import subprocess as _sp

import run_impact_long_shedders_pipeline as runner


def test_sanity_plots():
    """submit_sanity_plots must issue one sbatch per pipeline, each naming that
    pipeline's experiment, with the dispatcher stubbed."""
    calls = []

    class FakeResult:
        returncode = 0
        stdout = "Submitted batch job 12345"
        stderr = ""

    real_run = _sp.run
    runner.subprocess.run = lambda cmd, **k: (calls.append(cmd), FakeResult())[1]
    # It creates the run's slurm log directory; both it and the config's
    # helpers resolve under the module's scratch Data/, so this only tidies up.
    made = [cfg.run_dir(7, mode) for mode in cfg.CONSENSUS_MODES]
    try:
        log = io.StringIO()
        with contextlib.redirect_stdout(io.StringIO()):
            got = runner.submit_sanity_plots(7, 0.0013, 0.00205, log,
                                             list(cfg.CONSENSUS_MODES))
    finally:
        runner.subprocess.run = real_run
        for path in made:
            shutil.rmtree(path, ignore_errors=True)

    check("one sbatch per consensus pipeline", len(calls), len(cfg.CONSENSUS_MODES))
    for mode, cmd in zip(cfg.CONSENSUS_MODES, calls):
        check(f"{mode}: sbatch carries its own experiment name",
              cmd[-1], cfg.exp_name(mode))
        # the command carries --output/--error now, so take the script's
        # own arguments from the script path rather than by position
        i = next(n for n, a in enumerate(cmd) if a.endswith('submit_sanity_plot.sh'))
        check(f"{mode}: stamp and targets passed",
              cmd[i + 1:i + 4], ['7', '0.0013', '0.00205'])
        check(f"{mode}: slurm output is not the repo root",
              any(a.startswith('--output=') and 'slurm_logs' in a for a in cmd),
              True)
    check("returned pipelines are tagged by mode",
          [m for m, _ in got], list(cfg.CONSENSUS_MODES))
    check("job ids returned for the waiter",
          all('12345' in s for _, s in got), True)


def _archive_looked_for(modes):
    """Run write_artifacts_archive over an empty tree and return what it asked
    for. The candidate paths come from the module's scratch Data/, where
    nothing is planted: a found file prints nothing, so against the live Data/
    this would pass or fail on what happens to be on disk."""
    buf = io.StringIO()
    with tempfile.TemporaryDirectory() as tmp:
        arc = os.path.join(tmp, 'out', 'a.zip')
        with contextlib.redirect_stdout(buf):
            runner.write_artifacts_archive(arc, 7,
                                           os.path.join(tmp, 'no.log'), modes)
    return buf.getvalue()


def test_archive_follows_the_mode_run():
    """The archive collects a sanity plot for the mode the run used.

    It used to walk CONSENSUS_MODES unconditionally, which since v2.4.93 --
    where the orchestrator started refusing more than one mode per run -- meant
    every run reported the other mode's grid missing. The function still takes
    a list, because nothing stops a caller passing both; what it must not do is
    invent one.
    """
    for mode in cfg.CONSENSUS_MODES:
        other = [m for m in cfg.CONSENSUS_MODES if m != mode][0]
        looked_for = _archive_looked_for([mode])
        check(f"{mode} run looks for its own sanity plot",
              f"{cfg.exp_name(mode)}_sanity_#7" in looked_for, True)
        check(f"{mode} run does NOT look for the {other} one",
              f"{cfg.exp_name(other)}_sanity_#7" in looked_for, False)
    both = _archive_looked_for(list(cfg.CONSENSUS_MODES))
    for mode in cfg.CONSENSUS_MODES:
        check(f"asked for both, it looks for {mode}",
              f"{cfg.exp_name(mode)}_sanity_#7" in both, True)


def test_shell_passes_exp_name():
    """The sbatch wrapper must forward a 4th argument and default it."""
    sh = open(os.path.join(os.path.dirname(os.path.abspath(__file__)), os.pardir,
                           'scripts', 'experiments_pipeline',
                           'submit_sanity_plot.sh')).read()
    check("shell reads a 4th argument with a default",
          'EXP_NAME="${4:-impact_long_shedders}"' in sh, True)
    check("shell forwards it to the plotting script",
          '--exp-name "$EXP_NAME"' in sh, True)
    check("hardcoded experiment name is gone",
          '--exp-name impact_long_shedders \\' in sh, False)


def test_main_reaches_the_summary():
    """main() must run to the END with every stage stubbed.

    The summary spells the frozen table with the RESOLVED mode, not argparse's
    list: --consensus is nargs='+', so args.consensus is ['distribution'] and
    table_path() rejects it. Nothing exercised the orchestrator past its
    two-mode guard, so v2.4.111 shipped the list there and run #3 died on the
    summary line after every simulation had finished. The two calls below it
    take DIFFERENT shapes -- the archive iterates modes, compression takes
    one -- which is why this checks both rather than the table path alone.
    """
    stubbed = ('run_stage', 'report_simulation_health', 'submit_sanity_plots',
               'wait_for_sanity_plots', 'write_artifacts_archive',
               'compress_results')
    real = {name: getattr(runner, name) for name in stubbed}
    real_groups = runner.dm.get_groups
    calls = {}

    runner.run_stage = lambda *a, **k: None
    runner.report_simulation_health = lambda *a, **k: None
    runner.dm.get_groups = lambda *a, **k: []
    runner.submit_sanity_plots = lambda *a, **k: []
    runner.wait_for_sanity_plots = lambda *a, **k: None
    runner.write_artifacts_archive = lambda *a, **k: calls.__setitem__('archive', a)
    runner.compress_results = lambda *a, **k: calls.__setitem__('compress', a)

    argv = sys.argv
    # --pack-results: compression is opt-in since v2.5.27. The log goes to the
    # scratch Data/, not the cwd's.
    log = os.path.join(_SCRATCH, 'logs', f'test_consensus_pipelines_#998.log')
    sys.argv = ['run', '--stamp', '998', '--runner', 'serial', '--pack-results',
                '--log-file', log]
    outcome, text = 'reached', ''
    try:
        with contextlib.redirect_stdout(io.StringIO()):
            runner.main()
        text = open(log).read() if os.path.isfile(log) else ''
    except Exception as exc:                                    # noqa: BLE001
        outcome = f'{type(exc).__name__}: {exc}'
    finally:
        sys.argv = argv
        for name, fn in real.items():
            setattr(runner, name, fn)
        runner.dm.get_groups = real_groups
        if os.path.isfile(log):
            os.remove(log)

    check("main() runs through to the summary", outcome, 'reached')
    check("the summary names the frozen table",
          cfg.table_path(998, 'distribution') in text, True)
    modes = calls.get('archive', (None,) * 4)[3]
    check("the archive is handed the mode LIST",
          list(modes) if modes is not None else None, ['distribution'])
    check("compression is handed the RESOLVED mode",
          calls.get('compress', (None,) * 3)[2], 'distribution')


if __name__ == '__main__':
    print("-- builder --");            test_builder()
    print("-- calibration consensus --"); test_calibration_states_its_consensus()
    print("-- orchestrator guard --");  test_orchestrator_refuses_two_modes()
    print("-- dispatch (stubbed) --"); test_dispatch()
    print("-- sanity plots --");       test_sanity_plots()
    print("-- artifacts archive --");  test_archive_follows_the_mode_run()
    print("-- sbatch wrapper --");     test_shell_passes_exp_name()
    print("-- orchestrator tail --");  test_main_reaches_the_summary()
    print("\nCONSENSUS PIPELINES PASSED" if not _fails else f"\nFAILED: {_fails}")
    raise SystemExit(1 if _fails else 0)
