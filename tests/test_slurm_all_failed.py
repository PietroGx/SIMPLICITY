#!/usr/bin/env python3
'''A phase whose group lost every simulation raises; a partial loss warns.

Test_R_switch #20261205-0731: every cal_2 simulation was OUT_OF_MEMORY at
slurm.mem_cal2=1G, run_seeded_simulations returned normally (left counts failed
as resolved) and the stage died later on "FileNotFoundError x100". The real
polling loop runs here against tests/fakeslurm (tests/test_slurm_lifecycle.py's
drive), on a fresh run and on a resume.

    python tests/test_slurm_all_failed.py
'''
import contextlib
import functools
import io
import os
import shutil
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

from test_slurm_lifecycle import drive, check, failures, jobs, slurm, dm, sm

NAME = 'test_slurm_all_failed'


def build_groups(data_dir, groups, n_seeds=2):
    """One sweep point x n_seeds per group: groups[0] holds tasks 1..n_seeds."""
    dm.set_data_dir(data_dir)
    sm._data_dir = data_dir
    dm.create_directories(NAME)
    varying = {'_scenario_groups': [{'name': g, 'nucleotide_substitution_rate': [1e-4 * (i + 1)]}
                                    for i, g in enumerate(groups)]}
    sm.write_experiment_settings(
        NAME, sm.generate_experiment_settings(varying, {'population_size': 20, 'final_time': 2}),
        n_seeds)
    sm.read_settings_and_write_simulation_parameters(NAME)
    jobs.write_repeats(NAME)


def run(label, groups, plan, pre=None, resume=False, only=None):
    """(error message or None, stdout) of one phase over `groups`."""
    root = tempfile.mkdtemp(prefix='test_slurm_all_failed_')
    real = (slurm.run_seeded_simulations, slurm.resuming)
    try:
        build_groups(os.path.join(root, 'Data'), groups)
        for (g, i), state in (pre or {}).items():
            jobs.set_state(NAME, g, i, state, **({'reconciled': 'slurm:OUT_OF_MEMORY'}
                                                 if state == jobs.FAILED else {}))
        if only is not None:
            slurm.run_seeded_simulations = functools.partial(real[0], groups=only)
        if resume:
            slurm.resuming = lambda: True
        out, error = io.StringIO(), None
        try:
            with contextlib.redirect_stdout(out):
                drive(root, NAME, plan=plan, kill_state='OUT_OF_MEMORY')
        except RuntimeError as e:
            error = str(e)
        print(f'\n{label}')
        return error, out.getvalue()
    finally:
        slurm.run_seeded_simulations, slurm.resuming = real
        shutil.rmtree(root, ignore_errors=True)


def warns(out):
    return [l for l in out.splitlines() if l.startswith('[warn]')]


if __name__ == '__main__':
    err, out = run('one group, every task OOM-killed', ['calib_std'],
                   {'1': 'hang', '2': 'hang'})
    check('raised', err is not None, True)
    check('names group, count and cause',
          err is not None and 'calib_std: 2/2 simulations failed (OUT_OF_MEMORY x2)' in err, True)

    err, out = run('one group, every task raises in python', ['calib_std'],
                   {'1': 'raise', '2': 'raise'})
    check('raised with the exception type',
          err is not None and 'calib_std: 2/2 simulations failed (RuntimeError x2)' in err, True)

    err, out = run('two groups, only the second lost every task', ['g_ok', 'g_dead'],
                   {'3': 'hang', '4': 'hang'})
    check('raised naming only g_dead',
          err is not None and 'g_dead: 2/2' in err and 'g_ok' not in err, True)

    err, out = run('partial loss: one of two tasks OOM-killed', ['calib_long'], {'2': 'hang'})
    check('no raise', err, None)
    check('one warning line', warns(out),
          [f'[warn] {NAME}: calib_long: 1/2 simulations failed (OUT_OF_MEMORY x1); '
           f'continuing with 1'])

    err, out = run('healthy run', ['a', 'b'], {})
    check('no raise', err, None)
    check('no warning', warns(out), [])

    err, out = run('resume: the kept repeat completed, the rerun one OOM-killed', ['g'],
                   {'1': 'hang'}, pre={('g', 0): jobs.COMPLETED, ('g', 1): jobs.FAILED},
                   resume=True)
    check('no raise (the kept repeat counts)', err, None)
    check('warns', len(warns(out)), 1)

    err, out = run('resume: nothing kept, every rerun OOM-killed', ['g'],
                   {'1': 'hang', '2': 'hang'},
                   pre={('g', 0): jobs.FAILED, ('g', 1): jobs.FAILED}, resume=True)
    check('raised', err is not None and 'g: 2/2 simulations failed (OUT_OF_MEMORY x2)' in err, True)

    err, out = run("only this phase's groups: an earlier phase's group all failed",
                   ['earlier', 'this'], {}, only=['this'],
                   pre={('earlier', 0): jobs.FAILED, ('earlier', 1): jobs.FAILED})
    check('no raise', err, None)
    check('no warning', warns(out), [])

    print('\n' + ('FAILURES:\n  ' + '\n  '.join(failures) if failures else 'all passed'))
    sys.exit(1 if failures else 0)
