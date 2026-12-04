#!/usr/bin/env python3
'''Auto calibration and per-group cal_1 ranges, through the stages' own main().

    python tests/test_auto_calibration.py

Nothing is simulated or submitted. The dispatch (run_experiment_phase_script,
in impact_long_shedders_cal_1/_cal_2 and nsr_range_finder) is replaced by a
recorder, and nsr_range_finder.collect_points by a synthetic OSR response per
group, each crossing the target at its own NSR (the loop-2 crossings of HPC
test #20261204-0017). Checked:

  every group gets its own grid, in the loops and in the real sweep;
  groups converge independently (one group starts off-range on purpose);
  each group's final range reaches build_cal1_settings / build_cal2_settings;
  manual calibration with a settings file that has no per-group ranges builds
  exactly what the previous commit's config builds;
  the recap, per-loop CSV and per-loop plots are written.
  --auto-seeds sets the loops' seeds, not the sweep's, on both stages, and
  the orchestrator records it and passes it to both.

Scratch files live under a temporary directory named test_auto_calibration_*,
removed at exit.
'''
import atexit
import contextlib
import io
import json
import os
import shutil
import subprocess
import sys
import tempfile

import numpy as np
import pandas as pd

REPO = os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), os.pardir))
PIPE = os.path.join(REPO, 'scripts', 'experiments_pipeline')
sys.path[:0] = [REPO, PIPE]

SCRATCH = tempfile.mkdtemp(prefix='test_auto_calibration_')
atexit.register(shutil.rmtree, SCRATCH, True)
NAME = 'test_auto_calibration'
STAMP = '1'

import experiment_settings as es                                  # noqa: E402

CROSS = {'SOT': 0.00074, 'HIV_low+HIV_high': 0.00114, 'edge_case': 0.00174,
         'standard_only': 0.000122}
OFF_RANGE = {'min': 1e-06, 'max': 1e-05, 'steps': 8}     # edge_case starts here

s = es.load(es.DEFAULT_SETTINGS)
s['auto_calibration'] = {'enabled': True, 'max_loops': 4, 'steps': 6, 'seeds': 10,
                         'wide_orders': 3.0}
s['cal_1']['nsr_long_groups'] = {'edge_case': OFF_RANGE}
SETTINGS_FILE = os.path.join(SCRATCH, f'{NAME}_settings.json')
es.write(s, SETTINGS_FILE)
es.activate(SETTINGS_FILE)

import simplicity                                                 # noqa: E402
assert simplicity.__file__.startswith(os.path.join(REPO, 'simplicity')), simplicity.__file__
import simplicity.dir_manager as dm                               # noqa: E402
import simplicity.settings_manager as sm                          # noqa: E402

DATA = os.path.join(SCRATCH, 'Data')
shutil.copytree(os.path.join(dm.get_data_dir(), '00_Reference_parameters'),
                os.path.join(DATA, '00_Reference_parameters'))
if os.path.isfile(os.path.join(dm.get_data_dir(), 'reference.txt')):     # else fetched
    shutil.copy(os.path.join(dm.get_data_dir(), 'reference.txt'), DATA)
dm.set_data_dir(DATA)
sm._data_dir = DATA

import impact_long_shedders_config as cfg                         # noqa: E402
import nsr_range_finder as rf                                     # noqa: E402
import impact_long_shedders_cal_1 as cal1                         # noqa: E402
import impact_long_shedders_cal_2 as cal2                         # noqa: E402
import run_impact_long_shedders_pipeline as pipeline              # noqa: E402

fails = []


def check(label, ok, detail=''):
    print(f"  {'ok  ' if ok else 'FAIL'} {label}" + (f"  ({detail})" if detail else ''))
    if not ok:
        fails.append(label)


class Recorder:
    '''Stands in for run_experiment_phase_script: keeps each group's grid.'''

    def __init__(self, nsr_param):
        self.calls, self.nsr_param = [], nsr_param

    def __call__(self, runner, stamp, settings_func, experiment_name, append=True):
        varying, fixed, n = settings_func()
        grids = {g['name']: list(g[self.nsr_param]) for g in varying['_scenario_groups']}
        self.calls.append({'experiment': experiment_name, 'grids': grids, 'seeds': n,
                           'fixed': fixed, 'groups': varying['_scenario_groups']})
        return list(grids)


def synthetic(recorder, slope=0.8, noise=0.1):
    '''collect_points over the last loop's grids: OSR = target x (NSR/cross)^slope.'''
    rng = np.random.default_rng(0)

    def collect(experiment, stage, groups, min_seq, min_len):
        target = cfg.SETTINGS['targets']['osr_long' if stage == 1 else 'osr_std']
        grids = recorder.calls[-1]['grids']
        pts, att = [], []
        for label, group in groups.items():
            for n in grids[group]:
                osr = target * (n / CROSS[label]) ** slope * np.exp(rng.normal(0, noise, 10))
                pts += [{'group': label, 'nsr': n, 'observed_substitution_rate': o} for o in osr]
                att.append({'group': label, 'nsr': n, 'n_seeds': 10, 'reasons': {},
                            'gated_osr': []})
        return pd.DataFrame(pts), pd.DataFrame(att)
    return collect


def quiet(fn):
    buf = io.StringIO()
    try:
        with contextlib.redirect_stdout(buf):
            return fn()
    except BaseException:
        print(buf.getvalue()[-3000:])
        raise


def run_main(module, argv):
    sys.argv = [module.__name__, *argv]
    quiet(module.main)


def setup():
    cfg.EXP_NAME = NAME
    for m in (cal1, cal2):
        m.EXP_NAME = NAME
    os.chdir(SCRATCH)


def test_cal1_auto():
    print('-- cal_1 --auto: each group loops on its own range --')
    sp = sm.read_standard_parameters_values()
    labels = cfg.cal1_group_labels(sp)
    check('three cal_1 groups', sorted(labels) == sorted(['SOT', 'HIV_low+HIV_high', 'edge_case']),
          str(sorted(labels)))
    loops, real = Recorder('nucleotide_substitution_rate_long'), Recorder(
        'nucleotide_substitution_rate_long')
    rf.run_experiment_phase_script = loops
    rf.collect_points = synthetic(loops)
    cal1.run_experiment_phase_script = real
    cal1.plot_and_fit_long_nsr_calibration = lambda *a, **k: {}
    run_main(cal1, ['--stamp', STAMP, '--runner', 'serial', '--seeds', '3'])

    auto_exp = f'{cfg.auto_calibration_name()}_#{STAMP}'
    check('the loops go to their own experiment',
          {c['experiment'] for c in loops.calls} == {cfg.auto_calibration_name()},
          str({c['experiment'] for c in loops.calls}))
    check('the real sweep goes to the run\'s experiment',
          [c['experiment'] for c in real.calls] == [NAME], str([c['experiment'] for c in real.calls]))
    l1 = loops.calls[0]['grids']
    check('loop group names: loop<k>__calib_long__<group>',
          sorted(l1) == sorted(f'loop1__calib_long__{l}' for l in labels), str(sorted(l1)))
    check('loops run at auto_calibration seeds and steps',
          all(c['seeds'] == 10 and all(len(g) == 6 for g in c['grids'].values())
              for c in loops.calls))
    ft = {g['name']: g['final_time'] for g in loops.calls[0]['groups']}
    check('loop groups keep each cohort\'s own window',
          ft['loop1__calib_long__edge_case'] > ft['loop1__calib_long__SOT'], str(ft))
    e1, s1 = l1['loop1__calib_long__edge_case'], l1['loop1__calib_long__SOT']
    check('loop 1: edge_case starts 3 orders around its own range, SOT around cal_1.nsr_long',
          np.isclose(np.sqrt(e1[0] * e1[-1]), np.sqrt(OFF_RANGE['min'] * OFF_RANGE['max']))
          and np.isclose(np.log10(e1[-1] / e1[0]), 3)
          and np.isclose(np.sqrt(s1[0] * s1[-1]),
                         np.sqrt(cfg.NSR_RANGES['cal_long']['min'] * cfg.NSR_RANGES['cal_long']['max'])),
          f'edge {e1[0]:.3g}..{e1[-1]:.3g}, SOT {s1[0]:.3g}..{s1[-1]:.3g}')

    csv = os.path.join(DATA, auto_exp, '05_Plots', f'{auto_exp}_cal_1_loops.csv')
    loops_df = pd.read_csv(csv)
    n_loops = loops_df.groupby('group')['loop'].max().to_dict()
    last = loops_df.sort_values('loop').groupby('group')['action'].last().to_dict()
    check('every group converged', set(last.values()) == {'converged'}, str(last))
    check('edge_case, started off-range, needed more loops than SOT',
          n_loops['edge_case'] > n_loops['SOT'], str(n_loops))
    check('a converged group is not dispatched again',
          all(f'loop{k}__calib_long__SOT' not in c['grids']
              for c in loops.calls for k in range(n_loops['SOT'] + 1, 6)))

    grids = real.calls[0]['grids']
    steps = {'SOT': 10, 'HIV_low+HIV_high': 10, 'edge_case': OFF_RANGE['steps']}
    recap = open(os.path.join(DATA, auto_exp, '05_Plots', f'{auto_exp}_cal_1_recap.txt')).read()
    for l, x in CROSS.items():
        if l == 'standard_only':
            continue
        g = grids[f'calib_long__{l}']
        check(f'{l}: its own sweep, one order of magnitude around its crossing {x:g}',
              g[0] < x < g[-1] and abs(np.log10(g[-1] / g[0]) - 1) < 0.01
              and abs(np.log10(np.sqrt(g[0] * g[-1]) / x)) < 0.35,
              f'{g[0]:.3g} .. {g[-1]:.3g}')
        check(f'{l}: steps from its settings range ({steps[l]})', len(g) == steps[l])
        rec = json.loads(recap.split(f'"{l}": ')[1].split('}')[0] + '}')
        check(f'{l}: the recap\'s range is the one swept',
              np.allclose(g, np.geomspace(rec['min'], rec['max'], rec['steps'])))
    tw = loops_df.sort_values('loop').groupby('group')[['tuning_window_lo', 'tuning_window_hi']].last()
    for l, w in tw.iterrows():
        g = grids[f'calib_long__{l}']
        check(f'{l}: centred on its own last OSR tuning window '
              f'[{w.tuning_window_lo:.3g}, {w.tuning_window_hi:.3g}]',
              abs(np.log10(np.sqrt(g[0] * g[-1])
                           / np.sqrt(w.tuning_window_lo * w.tuning_window_hi))) < 0.01)
    plots = os.listdir(os.path.join(DATA, auto_exp, '05_Plots'))
    check('a per-loop plot per group and the merged plot',
          all(any(p.endswith(f'_cal_1_{l}_loops.png') for p in plots)
              for l in ('SOT', 'HIV_low+HIV_high', 'edge_case'))
          and any(p.endswith('_cal_1_nsr_range_finder.png') for p in plots), str(sorted(plots)))


def test_cal2_auto():
    print('-- cal_2 --auto --')
    loops, real = Recorder('nucleotide_substitution_rate'), Recorder('nucleotide_substitution_rate')
    rf.run_experiment_phase_script = loops
    rf.collect_points = synthetic(loops)
    cal2.run_experiment_phase_script = real
    cal2.read_calibrated_long_nsr = lambda *a, **k: {
        p: 1e-3 for p in cfg.unique_long_tau_r_long_pairs(sm.read_standard_parameters_values())}
    cal2.compute_standard_nsr = lambda *a, **k: 1.2e-4
    run_main(cal2, ['--stamp', STAMP, '--runner', 'serial', '--seeds', '3'])
    check('loop group loop1__calib_std__standard_only',
          list(loops.calls[0]['grids']) == ['loop1__calib_std__standard_only'])
    g = real.calls[0]['grids']['calib_std__standard_only']
    x = CROSS['standard_only']
    check(f'standard_only: one order of magnitude around its crossing {x:g}',
          g[0] < x < g[-1] and abs(np.log10(g[-1] / g[0]) - 1) < 0.01, f'{g[0]:.3g} .. {g[-1]:.3g}')
    check('steps from cal_2.nsr_std', len(g) == cfg.NSR_RANGES['cal_std']['steps'])
    auto_exp = f'{cfg.auto_calibration_name()}_#{STAMP}'
    check('the run exports the auto calibration experiment',
          os.path.join(DATA, auto_exp) in cfg.run_export_dirs(STAMP))


def test_no_auto_flag():
    print('-- --no-auto overrides the settings file --')
    loops, real = Recorder('nucleotide_substitution_rate_long'), Recorder(
        'nucleotide_substitution_rate_long')
    rf.run_experiment_phase_script = loops
    cal1.run_experiment_phase_script = real
    run_main(cal1, ['--stamp', '2', '--runner', 'serial', '--seeds', '3', '--no-auto'])
    check('no loops', loops.calls == [])
    sp = sm.read_standard_parameters_values()
    want = {f'calib_long__{l}': list(np.geomspace(r['min'], r['max'], r['steps']))
            for l, r in rf.stage_ranges(1, sp).items()}
    check('manual: each group sweeps its settings range (edge_case its own)',
          {k: np.allclose(v, want[k]) for k, v in real.calls[0]['grids'].items()}
          == {k: True for k in want})


def test_pipeline_flag():
    print('-- the orchestrator records --auto / --no-auto --')
    import argparse
    base = dict(stamp='9', r_cal1=1.0, r_cal2=1.05, ih_virus_emergence_rate=0.1,
                target_osr_std=0.0013, target_osr_long=0.00205, cal_seeds=30, exp_seeds=50,
                slurm_mem='3G', slurm_mem_cal2='1G', slurm_time='05:00:00')
    for flag, want in ((None, True), (False, False), (True, True)):
        eff = pipeline.effective_settings(argparse.Namespace(**base, auto=flag), 'distribution')
        check(f'--auto {flag} -> recorded enabled={want}',
              eff['auto_calibration']['enabled'] is want)


class _Stop(Exception):
    pass


def test_auto_seeds():
    print('-- --auto-seeds overrides auto_calibration.seeds for one run --')
    for v in ('1', '0', 'x', '2.5'):
        try:
            cfg.auto_seeds_arg(v)
            check(f'--auto-seeds {v!r} refused', False)
        except Exception:
            check(f'--auto-seeds {v!r} refused', True)
    check('--auto-seeds 2 accepted', cfg.auto_seeds_arg('2') == 2)

    loops, real = Recorder('nucleotide_substitution_rate_long'), Recorder(
        'nucleotide_substitution_rate_long')
    rf.run_experiment_phase_script = loops
    rf.collect_points = synthetic(loops)
    cal1.run_experiment_phase_script = real
    cal1.plot_and_fit_long_nsr_calibration = lambda *a, **k: {}
    run_main(cal1, ['--stamp', '3', '--runner', 'serial', '--seeds', '3', '--auto-seeds', '2'])
    check('cal_1: every loop dispatched at 2 seeds', loops.calls
          and all(c['seeds'] == 2 for c in loops.calls), str([c['seeds'] for c in loops.calls]))
    check('cal_1: the real sweep keeps --seeds 3', [c['seeds'] for c in real.calls] == [3])
    recap = os.path.join(DATA, f'{cfg.auto_calibration_name()}_#3', '05_Plots',
                         f'{cfg.auto_calibration_name()}_#3_cal_1_recap.txt')
    check('cal_1: the recap states 2 seeds/sweep point', '2 seeds/sweep point' in open(recap).read())

    loops, real = Recorder('nucleotide_substitution_rate'), Recorder('nucleotide_substitution_rate')
    rf.run_experiment_phase_script = loops
    rf.collect_points = synthetic(loops)
    cal2.run_experiment_phase_script = real
    run_main(cal2, ['--stamp', '3', '--runner', 'serial', '--seeds', '3', '--auto-seeds', '2'])
    check('cal_2: every loop dispatched at 2 seeds', loops.calls
          and all(c['seeds'] == 2 for c in loops.calls), str([c['seeds'] for c in loops.calls]))
    check('settings file untouched', cfg.AUTO_CALIBRATION['seeds'] == 10)

    import argparse
    base = dict(stamp='9', r_cal1=1.0, r_cal2=1.05, ih_virus_emergence_rate=0.1,
                target_osr_std=0.0013, target_osr_long=0.00205, cal_seeds=30, exp_seeds=50,
                slurm_mem='3G', slurm_mem_cal2='1G', slurm_time='05:00:00', auto=None)
    for flag, want in ((None, 10), (2, 2)):
        eff = pipeline.effective_settings(argparse.Namespace(**base, auto_seeds=flag), 'distribution')
        check(f'--auto-seeds {flag} -> recorded seeds={want}', eff['auto_calibration']['seeds'] == want)

    cmds = []

    def stage(cmd, log_fh):
        cmds.append(cmd)
        if len(cmds) == 2:
            raise _Stop
    saved = (pipeline.run_stage, pipeline.report_simulation_health, pipeline.EXP_NAME, dm.get_groups)
    pipeline.run_stage, pipeline.report_simulation_health = stage, lambda *a, **k: None
    dm.get_groups = lambda e: []
    pipeline.EXP_NAME = NAME
    os.environ.setdefault('SIMPLICITY_SLURM_TIME', '05:00:00')
    sys.argv = ['run_impact_long_shedders_pipeline', '--settings', SETTINGS_FILE,
                '--stamp', '4', '--runner', 'serial', '--auto', '--auto-seeds', '2']
    try:
        quiet(pipeline.main)
    except _Stop:
        pass
    finally:
        pipeline.run_stage, pipeline.report_simulation_health, pipeline.EXP_NAME, dm.get_groups = saved
    seeds_of = lambda c: c[c.index('--auto-seeds') + 1] if '--auto-seeds' in c else None
    check('the orchestrator passes --auto-seeds 2 to cal_1 and cal_2',
          [os.path.basename(c[1]) for c in cmds] == ['impact_long_shedders_cal_1.py',
                                                    'impact_long_shedders_cal_2.py']
          and [seeds_of(c) for c in cmds] == ['2', '2'], str([seeds_of(c) for c in cmds]))
    rec = [os.path.join(r, f) for r, _, fs in os.walk(DATA) for f in fs
           if f == es.RUN_SETTINGS_FILENAME and '#4' in r]
    check('setup_data records auto_calibration.seeds = 2',
          len(rec) == 1 and es.load(rec[0])['auto_calibration']['seeds'] == 2, str(rec))
    es.activate(SETTINGS_FILE)


_OLD = r'''
import sys, json, os
sys.path[:0] = %r
import numpy as np
import impact_long_shedders_config as c
import simplicity.settings_manager as sm
os.environ.setdefault('SIMPLICITY_SLURM_TIME', '05:00:00')
new = %r
if new:
    v, f, n = c.build_cal1_settings(30, c.cal1_ranges(sm.read_standard_parameters_values()))()
else:
    v, f, n = c.build_cal1_settings(30, c.NSR_RANGES['cal_long'])()
v2, f2, n2 = c.build_cal2_settings(30, c.NSR_RANGES['cal_std'])()
print(json.dumps([v, f, n, v2, f2, n2]))
'''


def test_manual_matches_previous_commit():
    print('-- manual calibration, a file without per-group ranges: same build as HEAD --')
    old = os.path.join(SCRATCH, 'test_auto_calibration_head')
    os.makedirs(old)
    for f in ('impact_long_shedders_config.py', 'experiment_settings.py'):
        src = subprocess.run(['git', '-C', REPO, 'show', f'HEAD:scripts/experiments_pipeline/{f}'],
                             capture_output=True, text=True, check=True).stdout
        with open(os.path.join(old, f), 'w') as fh:
            fh.write(src)
    for path in sorted(os.listdir(es.SETTINGS_DIR)):
        settings = os.path.join(es.SETTINGS_DIR, path)
        # slurm.qos (v2.6.20) is a key HEAD's loader may not know; it builds nothing
        with open(settings) as fh:
            s = json.load(fh)
        s['slurm'].pop('qos', None)
        settings_old = os.path.join(old, 'test_' + path)
        with open(settings_old, 'w') as fh:
            json.dump(s, fh)
        out = []
        for where, new, f in ((old, False, settings_old), (PIPE, True, settings)):
            env = dict(os.environ, **{es.SETTINGS_ENV: f})
            r = subprocess.run([sys.executable, '-c', _OLD % ([REPO, where], new)],
                               capture_output=True, text=True, env=env, cwd=SCRATCH)
            out.append(r.stdout.strip().splitlines()[-1] if r.returncode == 0 else r.stderr[-400:])
        check(f'{path}: cal_1 and cal_2 builds identical to HEAD', out[0] == out[1],
              '' if out[0] == out[1] else f'{out[0][:200]} | {out[1][:200]}')


if __name__ == '__main__':
    saved_cwd = os.getcwd()
    setup()
    try:
        test_cal1_auto()
        test_cal2_auto()
        test_no_auto_flag()
        test_pipeline_flag()
        test_auto_seeds()
        test_manual_matches_previous_commit()
    finally:
        os.chdir(saved_cwd)
    print('\nAUTO CALIBRATION PASSED' if not fails else f'\nFAILED: {fails}')
    raise SystemExit(1 if fails else 0)
