#!/usr/bin/env python3
'''Auto calibration stops on no data instead of sweeping the settings range.

Test_R_switch #20261205-0731: every cal_2 range-finder simulation was
OUT_OF_MEMORY, loop 1 ended "stop", and auto_calibrate swept the settings range
4.8e-05..0.00048 as if the loops had said something. Here
nsr_range_finder.auto_calibrate runs for real (run_loops, sweep_ranges, the
recap, the plots) with only the simulations and their reading faked:
collect_points returns the tables a loop would read.

    python tests/test_range_finder_no_data.py
'''
import contextlib
import io
import os
import shutil
import sys
import tempfile

import pandas as pd

REPO = os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), os.pardir))
sys.path[:0] = [REPO, os.path.join(REPO, 'scripts', 'experiments_pipeline')]
import nsr_range_finder as f

FAILS = []
AUTO = {'enabled': True, 'steps': 6, 'seeds': 4, 'max_loops': 3, 'wide_orders': 3.0}
LABEL = f.cfg.CAL2_GROUP_NAME
STARTS = {LABEL: {'min': 4.8e-05, 'max': 0.00048, 'steps': 6}}


def check(name, cond, detail=""):
    print(f"  {'PASS' if cond else 'FAIL'}  {name}" + (f"  ({detail})" if detail else ""))
    if not cond:
        FAILS.append(name)


def nsrs(windows):
    lo, hi = windows[LABEL]
    return [lo * (hi / lo) ** (i / (AUTO['steps'] - 1)) for i in range(AUTO['steps'])]


def fake_collect(kind):
    """collect_points' (points, attempts) for one loop, by kind."""
    def collect(experiment, stage, groups, min_seq, min_len):
        if kind == 'no output dirs':
            return pd.DataFrame(), pd.DataFrame()
        att, pts = [], []
        for n in fake_collect.windows:
            if kind == 'every seed lost':
                att.append({'group': LABEL, 'nsr': n, 'n_seeds': 4,
                            'reasons': {'no output': 4}, 'gated_osr': []})
            else:                       # measured, OSR = 2 x NSR
                att.append({'group': LABEL, 'nsr': n, 'n_seeds': 4, 'reasons': {}, 'gated_osr': []})
                pts += [{'group': LABEL, 'nsr': n, 'observed_substitution_rate': 2 * n}] * 4
        return pd.DataFrame(pts), pd.DataFrame(att)
    return collect


def run(label, kind, target):
    root = tempfile.mkdtemp(prefix='test_range_finder_no_data_')
    saved = {k: getattr(f, k) for k in ('collect_points', 'loop_settings', '_has_groups',
                                        'run_experiment_phase_script', 'population_lines',
                                        'context_lines')}
    saved_dm = {k: getattr(f.dm, k) for k in ('mark_experiment_started', 'get_experiment_plots_dir')}
    saved_sp = f.sm.read_standard_parameters_values

    def dispatch_spy(runner, stamp, settings, name, append):
        pass

    def loop_settings(stage, windows, *a, **k):
        fake_collect.windows = nsrs(windows)
        return None
    try:
        f.collect_points = fake_collect(kind)
        f.loop_settings = loop_settings
        f._has_groups = lambda e: False
        f.run_experiment_phase_script = dispatch_spy
        f.population_lines = lambda *a, **k: []
        f.context_lines = lambda *a, **k: []
        f.dm.mark_experiment_started = lambda name: None
        f.dm.get_experiment_plots_dir = lambda name: root
        f.sm.read_standard_parameters_values = lambda: {}
        out, error, ranges = io.StringIO(), None, None
        try:
            with contextlib.redirect_stdout(out):
                ranges = f.auto_calibrate(2, 'test_range_finder_no_data_1', 'slurm', target,
                                          {}, auto=AUTO, starts=STARTS)
        except RuntimeError as e:
            error = str(e)
        recap = [p for p in os.listdir(root) if p.endswith('_recap.txt')]
        print(f"\n{label}")
        return error, ranges, out.getvalue(), recap
    finally:
        for k, v in saved.items():
            setattr(f, k, v)
        for k, v in saved_dm.items():
            setattr(f.dm, k, v)
        f.sm.read_standard_parameters_values = saved_sp
        shutil.rmtree(root, ignore_errors=True)


def progress_done(out):
    return [l for l in out.splitlines() if 'auto calibration done' in l]


if __name__ == '__main__':
    err, ranges, out, recap = run('every seed of every sweep point lost (OOM)', 'every seed lost', 1e-3)
    check('raises instead of sweeping the settings range', err is not None and ranges is None,
          f"ranges={ranges}")
    check('the message gives the per-point reasons',
          err is not None and 'every sweep point is a low-sims OSR point' in err
          and err.count('dropped: 4 no output') == AUTO['steps'], err)
    check('the recap is still written first', len(recap) == 1)

    err, ranges, out, recap = run('no simulation output directory at all', 'no output dirs', 1e-3)
    check('raises', err is not None and 'no simulation output' in err, err)

    sat = 0.2 * 365.25 / f.cfg.CAL2_FINAL_TIME     # d = 0.2 over the window
    err, ranges, out, recap = run('the target itself saturates (data present)', 'measured', sat)
    check('keeps the settings fallback, no raise', err is None and ranges is not None
          and ranges[LABEL]['min'] == STARTS[LABEL]['min'], err)
    done = progress_done(out)
    check('the [progress] line says FALLBACK', len(done) == 1 and 'FALLBACK' in done[0], done)

    err, ranges, out, recap = run('a healthy loop (OSR = 2 x NSR)', 'measured', 2e-4)
    done = progress_done(out)
    check('no raise, a range found', err is None and ranges is not None, err)
    check('the [progress] line has no FALLBACK', len(done) == 1 and 'FALLBACK' not in done[0], done)

    print('\n' + ('FAILURES:\n  ' + '\n  '.join(FAILS) if FAILS else 'all passed'))
    sys.exit(1 if FAILS else 0)
