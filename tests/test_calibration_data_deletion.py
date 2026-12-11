#!/usr/bin/env python3
"""A calibration phase's simulation output is deleted once its result is
written, unless keep_calibration_data (scripts/experiments_pipeline/calibration_data.py).

    python tests/test_calibration_data_deletion.py

On fixture runs in a scratch Data/, under SIMPLICITY_SMOKE=1 so every
experiment is test_smoke_*, stamps test-calibration-data-N. No simulation
runs: the pipeline's main() is driven with its stages stubbed. Checked:
delete_phase removes exactly the phase's seed directories (main and auto
calibration experiments) and keeps everything else, records groups and bytes,
refuses without the phase's result or on a sealed experiment; main() deletes
after each phase, keeps everything with keep_calibration_data, and on a resume
skips a deleted phase and its health report, refusing when its result is gone;
the settings key's default, validation and smoke copy.
"""
import argparse
import atexit
import contextlib
import io
import json
import os
import re
import shutil
import sys
import tempfile

os.environ['SIMPLICITY_SMOKE'] = '1'
os.environ.pop('SIMPLICITY_EXPERIMENT_SETTINGS', None)
REPO = os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), os.pardir))
sys.path[:0] = [REPO, os.path.join(REPO, 'scripts', 'experiments_pipeline')]

import simplicity.dir_manager as dm                               # noqa: E402

SCRATCH = tempfile.mkdtemp(prefix='test_calibration_data_deletion_')
atexit.register(shutil.rmtree, SCRATCH, True)
shutil.copytree(os.path.join(dm.get_data_dir(), '00_Reference_parameters'),
                os.path.join(SCRATCH, 'Data', '00_Reference_parameters'))
dm.set_data_dir(os.path.join(SCRATCH, 'Data'))

import experiment_settings as es                                  # noqa: E402
import impact_long_shedders_config as cfg                         # noqa: E402
import calibration_data as cd                                     # noqa: E402
import run_impact_long_shedders_pipeline as runner                # noqa: E402

MODE = 'distribution'
GROUPS = ['calib_long__SOT', 'calib_long__HIV_low+HIV_high', 'calib_std__standard_only', 'exp__control']
LOOPS = ['loop1__calib_long__SOT', 'loop2__calib_long__SOT', 'loop1__calib_std__standard_only']
fails = []
_n = [0]


def check(label, got, want):
    ok = got == want
    if not ok:
        fails.append(label)
    print(f"  {'ok  ' if ok else 'FAIL'} {label:74s} got={str(got)[:300]}")


def put(path, text='x'):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, 'w') as fh:
        fh.write(text)


def experiment(d, groups):
    sims = [{'id': i, 'group': g, 'parameters': {}} for i, g in enumerate(groups)]
    put(os.path.join(d, '01_Settings', 'settings.json'),
        json.dumps({'n_seeds': 2, 'groups': [{'name': g, 'n_seeds': 2} for g in groups], 'simulations': sims}))
    for i, g in enumerate(groups):
        put(os.path.join(d, '02_Simulations', f'sim_{i:03d}__test.json'), '{}')
        put(os.path.join(d, '03_Repeats', g, 'repeats.json'), '[]')
        put(os.path.join(d, '03_Repeats', g, 'state', '000000.json'), '{"state": "completed"}')
        put(os.path.join(d, '04_Output', g, f'sim_{i:03d}__test', 'parameters.json'), '{}')
        for s in range(2):
            put(os.path.join(d, '04_Output', g, f'sim_{i:03d}__test', f'seed_{s:04d}', 'final_time.csv'), g * 10)
    put(os.path.join(d, '05_Plots', 'test_plot.png'), 'png')
    put(os.path.join(d, 'slurm', 'slurm_logs', 'test.out'), 'log')
    dm.mark_experiment_started(os.path.basename(d))


def make_run(table=True, cal1_result=True):
    """A fake run after cal_2's sweep: (stamp, main dir, auto dir)."""
    _n[0] += 1
    stamp = f'test-calibration-data-{_n[0]}'
    main, auto = cfg.calibration_dir(stamp), cfg.auto_calibration_dir(stamp)
    experiment(main, GROUPS)
    experiment(auto, LOOPS)
    name = os.path.basename(main)
    if cal1_result:
        put(os.path.join(main, 'Fit_results', f'{name}_calibrated_long_nsr.csv'), 'nsr')
    put(os.path.join(main, 'Fit_results', f'{name}_osr_per_seed_long.csv'), 'osr')
    if table:
        put(cfg.table_path(stamp, MODE), 'table')
    return stamp, main, auto


def tree(*dirs):
    out = set()
    for d in dirs:
        for a, _, fs in os.walk(d):
            out |= {os.path.relpath(os.path.join(a, f), SCRATCH) for f in fs}
    return out


def seeds_of(d, g):
    gd = os.path.join(d, '04_Output', g)
    return sorted(x for s in os.listdir(gd) for x in os.listdir(os.path.join(gd, s))
                  if x.startswith('seed_')) if os.path.isdir(gd) else []


def test_delete_phase():
    stamp, main, auto = make_run()
    before = tree(main, auto)
    size = sum(len(g * 10) * 2 for g in ('calib_long__SOT', 'calib_long__HIV_low+HIV_high',
                                         'loop1__calib_long__SOT', 'loop2__calib_long__SOT'))
    with contextlib.redirect_stdout(io.StringIO()):
        entry = cd.delete_phase('cal_1', stamp, MODE)
    gone = before - tree(main, auto)
    check('cal_1: only calib_long seed directories go, in both experiments',
          sorted({p.split('/04_Output/')[1].split('/')[0] for p in gone}),
          sorted(['calib_long__SOT', 'calib_long__HIV_low+HIV_high', 'loop1__calib_long__SOT', 'loop2__calib_long__SOT']))
    check('cal_1: every removed file is under a seed directory', all('/seed_' in p for p in gone), True)
    check('cal_1: the parameters.json beside them stay',
          os.path.isfile(os.path.join(main, '04_Output', 'calib_long__SOT', 'sim_000__test', 'parameters.json')), True)
    check('cal_1: calib_std, exp and the cal_2 loop keep their seeds',
          [len(seeds_of(main, 'calib_std__standard_only')), len(seeds_of(main, 'exp__control')),
           len(seeds_of(auto, 'loop1__calib_std__standard_only'))], [2, 2, 2])
    kept = ('01_Settings/settings.json', '03_Repeats/calib_long__SOT/state/000000.json',
            '02_Simulations/sim_000__test.json', '05_Plots/test_plot.png', 'slurm/slurm_logs/test.out',
            'experiment_state.json', 'Fit_results', 'setup_data/nsr_calibration_table.csv')
    check('cal_1: settings, repeats, plots, slurm logs, state, fits, table kept',
          all(any(p.startswith(os.path.relpath(main, SCRATCH) + '/' + k) for p in tree(main)) for k in kept), True)
    rec = cd.read_record(stamp, MODE)
    check('record: cal_1 deleted, its groups per experiment, bytes, seed count',
          (rec['cal_1']['status'], sorted(rec['cal_1']['groups'][os.path.basename(main)]),
           sorted(rec['cal_1']['groups'][os.path.basename(auto)]), rec['cal_1']['bytes'], rec['cal_1']['seed_dirs']),
          ('deleted', ['calib_long__HIV_low+HIV_high', 'calib_long__SOT'],
           ['loop1__calib_long__SOT', 'loop2__calib_long__SOT'], size, 8))
    check('returned entry is the record', entry == rec['cal_1'], True)
    with contextlib.redirect_stdout(io.StringIO()):
        cd.delete_phase('cal_2', stamp, MODE)
    check('cal_2: calib_std seeds gone in both experiments, exp kept',
          [len(seeds_of(main, 'calib_std__standard_only')), len(seeds_of(auto, 'loop1__calib_std__standard_only')),
           len(seeds_of(main, 'exp__control'))], [0, 0, 2])
    check('record: both phases, cal_1 unchanged', (sorted(cd.read_record(stamp, MODE)),
                                                   cd.read_record(stamp, MODE)['cal_1'] == rec['cal_1']),
          (['cal_1', 'cal_2'], True))


def test_refusals():
    stamp, main, auto = make_run(table=False)
    before = tree(main, auto)
    try:
        with contextlib.redirect_stdout(io.StringIO()):
            cd.delete_phase('cal_2', stamp, MODE)
        out = 'deleted'
    except RuntimeError as e:
        out = 'refused' if 'missing' in str(e) else str(e)
    check('cal_2 without its frozen table: refused, nothing deleted, nothing recorded',
          (out, tree(main, auto) == before, cd.read_record(stamp, MODE)), ('refused', True, {}))
    stamp, main, auto = make_run()
    dm.mark_experiment_complete(os.path.basename(auto))
    before = tree(main, auto)
    try:
        with contextlib.redirect_stdout(io.StringIO()):
            cd.delete_phase('cal_1', stamp, MODE)
        out = 'deleted'
    except RuntimeError as e:
        out = 'refused' if 'sealed' in str(e) else str(e)
    check('a sealed experiment: refused, nothing deleted', (out, tree(main, auto) == before), ('refused', True))


def drive(stamp, *extra, keep=None, log_name='run'):
    """main() with every stage stubbed: (outcome, log text, stage scripts run, health labels)."""
    stubbed = ('run_stage', 'report_simulation_health', 'submit_sanity_plots',
               'wait_for_sanity_plots', 'write_artifacts_archive', 'effective_settings')
    real = {n: getattr(runner, n) for n in stubbed}
    stages, health = [], []
    runner.run_stage = lambda cmd, fh: stages.append(os.path.basename(cmd[1]))
    runner.report_simulation_health = lambda exp, groups, fh, label, **k: health.append(label.split(' (')[0])
    runner.submit_sanity_plots = lambda *a, **k: []
    runner.wait_for_sanity_plots = lambda *a, **k: None
    runner.write_artifacts_archive = lambda *a, **k: None
    if keep is not None:
        runner.effective_settings = lambda a, c: es.check(dict(real['effective_settings'](a, c),
                                                               keep_calibration_data=keep))
    log = os.path.join(SCRATCH, 'logs', f'test_calibration_data_deletion_{stamp}_{log_name}.log')
    argv, sys.argv = sys.argv, ['run', '--stamp', stamp, '--runner', 'serial', '--log-file', log, *extra]
    runner.RUN.update(log=None, stamp=None, steps=[])
    outcome = 'reached'
    try:
        with contextlib.redirect_stdout(io.StringIO()):
            runner.main()
    except BaseException as exc:                                # noqa: BLE001
        outcome = f'{type(exc).__name__}: {exc}'
    finally:
        sys.argv = argv
        for n, fn in real.items():
            setattr(runner, n, fn)
    return outcome, open(log).read() if os.path.isfile(log) else '', stages, health


def test_main():
    stamp, main, auto = make_run()
    outcome, log, stages, health = drive(stamp)
    rec = cd.read_record(stamp, MODE)
    check('main(): runs to the end', outcome, 'reached')
    check('main(): cal_1, cal_2, experiment run; health after each', (stages, health),
          (['impact_long_shedders_cal_1.py', 'impact_long_shedders_cal_2.py', 'impact_long_shedders_exp.py'],
           ['stage 1', 'stage 2', 'stage 3']))
    check('main(): both phases deleted, exp kept',
          (sorted(rec), [rec[p]['status'] for p in sorted(rec)], len(seeds_of(main, 'exp__control'))),
          (['cal_1', 'cal_2'], ['deleted', 'deleted'], 2))
    summary = log.split('===== run summary')[-1]
    check('main(): the run summary has an ok deletion step per phase, with GB freed',
          [bool(re.search(rf'{p} data deleted\s+ok\s+0\.0 GB freed', summary)) for p in ('cal_1', 'cal_2')],
          [True, True])

    stamp, main, auto = make_run()
    before = tree(main, auto)
    outcome, log, stages, health = drive(stamp, keep=True)
    check('keep_calibration_data: runs to the end, nothing deleted, no record',
          (outcome, before - tree(main, auto), os.path.exists(cd.record_path(stamp, MODE))),
          ('reached', set(), False))

    # a resume after cal_1's data went: cal_1 and its health report skipped, cal_2 runs
    stamp, main, auto = make_run()
    with contextlib.redirect_stdout(io.StringIO()):
        cd.delete_phase('cal_1', stamp, MODE)
    outcome, log, stages, health = drive(stamp, '--resume')
    check('resume, cal_1 deleted: cal_1 and its health skipped, the rest runs',
          (outcome, stages, health),
          ('reached', ['impact_long_shedders_cal_2.py', 'impact_long_shedders_exp.py'], ['stage 2', 'stage 3']))
    check('resume, cal_1 deleted: the skip is logged', '[skip] cal_1: its simulation output was deleted' in log, True)

    # an interrupted deletion: the phase is skipped and its deletion finished
    stamp, main, auto = make_run()
    rec = {'cal_1': {'started': 'test', 'groups': {}, 'seed_dirs': 0, 'bytes': 0, 'status': 'deleting'}}
    os.makedirs(cfg.setup_dir(stamp, MODE), exist_ok=True)
    with open(cd.record_path(stamp, MODE), 'w') as fh:
        json.dump(rec, fh)
    outcome, log, stages, health = drive(stamp, '--resume')
    check('resume, cal_1 deletion interrupted: skipped, deletion finished',
          (outcome, stages[0], cd.read_record(stamp, MODE)['cal_1']['status'], seeds_of(main, 'calib_long__SOT')),
          ('reached', 'impact_long_shedders_cal_2.py', 'deleted', []))

    # a resume whose deleted phase lost its result: refused
    stamp, main, auto = make_run(cal1_result=True)
    with contextlib.redirect_stdout(io.StringIO()):
        cd.delete_phase('cal_1', stamp, MODE)
    os.remove(cd.product_path('cal_1', stamp, MODE))
    outcome, log, stages, health = drive(stamp, '--resume')
    check('resume, cal_1 deleted and its result gone: refused before any stage',
          ('SystemExit' in outcome and 'new --stamp' in outcome, stages), (True, []))


def test_settings():
    path = os.path.join(es.SETTINGS_DIR, 'impact_long_shedders_N3000_T1095.json')
    raw = json.load(open(path))
    check('a file without the key loads, keep_calibration_data false', es.check(raw)['keep_calibration_data'], False)
    check('true is kept', es.check(dict(raw, keep_calibration_data=True))['keep_calibration_data'], True)
    try:
        es.check(dict(raw, keep_calibration_data='yes'))
        out = 'accepted'
    except es.SettingsError as e:
        out = 'refused' if 'keep_calibration_data' in str(e) else str(e)
    check('a non-boolean is refused', out, 'refused')
    check('the smoke copy keeps it', es.smoke(dict(raw, keep_calibration_data=True))['keep_calibration_data'], True)


if __name__ == '__main__':
    print('-- delete_phase --');   test_delete_phase()
    print('-- refusals --');       test_refusals()
    print('-- main() --');         test_main()
    print('-- settings key --');   test_settings()
    print('\nCALIBRATION DATA DELETION PASSED' if not fails else f'\nFAILED: {fails}')
    raise SystemExit(1 if fails else 0)
