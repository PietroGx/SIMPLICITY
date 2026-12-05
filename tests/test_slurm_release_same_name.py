'''A phase releases its own array, whatever else shares its name in squeue.

Test_R_switch #20261204-2135 died at cal_2: release_simulations looked the array
up by job name, squeue returned 26959177 (cal_2's array) and 26958715 (a held
leftover of a resumed phase), and `assert len(array_job_id_set) == 1` fired.
Every phase submits under the experiment's name, so a task of the previous
phase still COMPLETING does the same. Here the real polling loop
(tests/test_slurm_lifecycle.py's fake controller) runs while another array of
the same name sits in squeue: every repeat must run exactly once and the other
array must be untouched (no release, no state change).

    python tests/test_slurm_release_same_name.py
'''
import contextlib
import copy
import io
import json
import os
import shutil
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

from test_slurm_lifecycle import build, drive, ran, check, failures, jobs, slurm

NAME = 'test_release_same_name'


def _task(state, reason):
    return {'state': state, 'held': state == 'PENDING', 'reason': reason, 'releases': 0}


OTHERS = {
    'completing': {'4241': {'name': NAME, 'tasks': {'7': _task('COMPLETING', 'None')}}},
    'held leftover': {'4241': {'name': NAME, 'tasks': {
        str(t): _task('PENDING', '(JobHeldUser)') for t in range(1, 5)}}},
    'launch-failed leftover': {'4241': {'name': NAME, 'tasks': {
        str(t): _task('PENDING', '(launch failed requeued held)') for t in range(1, 5)}}},
}


def run_case(label, others, cluster=None, plan=None):
    root = tempfile.mkdtemp(prefix='test_slurm_release_same_name_')
    state_file = os.path.join(root, 'fakeslurm.json')
    try:
        build(os.path.join(root, 'Data'), NAME, n_simulations=2, n_seeds=2)
        with open(state_file, 'w') as fh:
            json.dump({'others': copy.deepcopy(others)}, fh)
        if cluster:
            os.environ['FAKESLURM_CLUSTER'] = cluster
        out, error = io.StringIO(), None
        try:
            with contextlib.redirect_stdout(out):
                drive(root, NAME, plan=plan or {})
        except BaseException as e:          # AssertionError on 85ce2f2
            error = f'{type(e).__name__}: {str(e).splitlines()[0] if str(e) else ""}'
        finally:
            os.environ.pop('FAKESLURM_CLUSTER', None)
        print(f'\n{label}: another array named {NAME} is in squeue')
        check(f'{label}: the phase finished', error, None)
        check(f'{label}: every repeat completed', jobs.count_states(NAME), {jobs.COMPLETED: 4})
        check(f'{label}: each ran exactly once', ran(root),
              {f'main_{i:06d}': 1 for i in range(4)})
        fake = json.load(open(state_file))
        check(f'{label}: the other array untouched', fake.get('others'), others)
        check(f'{label}: the job id is printed for run_stage',
              'Submitted batch job 4242' in out.getvalue().splitlines(), True)
    finally:
        shutil.rmtree(root, ignore_errors=True)


def test_parse_job_id():
    print('\nsbatch --parsable replies')
    parse = getattr(slurm, 'parse_sbatch_job_id', None)
    check('parse_sbatch_job_id exists', parse is not None, True)
    if parse is None:
        return
    for reply, want in (('26959177\n', '26959177'), ('26959177;curta\n', '26959177'),
                        ('sbatch: warning: x\n26959177\n', '26959177')):
        check(f'{reply!r}', parse(reply), want)
    for reply in ('', 'Submitted batch job 26959177\n', '26959177 extra\n', 'abc;curta\n'):
        try:
            got = parse(reply)
        except RuntimeError:
            got = 'refused'
        check(f'{reply!r}', got, 'refused')


def test_array_gone():
    """squeue --jobs=<id>: empty, or "Invalid job id", raises; another error is
    retried (v2.6.29). Only the squeue reply is stubbed."""
    print('\nthe array is no longer queued')
    root = tempfile.mkdtemp(prefix='test_slurm_release_same_name_')
    real_run = slurm.subprocess.run
    try:
        build(os.path.join(root, 'Data'), NAME, n_simulations=1, n_seeds=1)
        jobs.write_submission(NAME, None)
        jobs.set_state(NAME, 'main', 0, jobs.SUBMITTED)
        for label, code, err, want in (
                ('empty reply', 0, b'', 'raised'),
                ('Invalid job id', 1, b'slurm_load_jobs error: Invalid job id specified', 'raised'),
                ('socket timeout', 1, b'slurm_load_jobs error: Socket timed out', 'retried')):
            slurm.subprocess.run = lambda cmd, *a, **k: subprocess.CompletedProcess(cmd, code, b'', err)
            try:
                with contextlib.redirect_stdout(io.StringIO()):
                    slurm.release_simulations(NAME, [('main', 0)], 1, '4242')
                got = 'retried'
            except Exception:
                got = 'raised'
            check(label, got, want)
    finally:
        slurm.subprocess.run = real_run
        shutil.rmtree(root, ignore_errors=True)


if __name__ == '__main__':
    for label, others in OTHERS.items():
        # one of ours fails to launch too, so reconcile_launch_failures has a
        # candidate and reads the other array's same-numbered rows
        run_case(label, others, plan={'2': 'launch_fail'} if 'launch' in label else None)
    run_case('completing, sbatch answers "<job>;<cluster>"', OTHERS['completing'],
             cluster='curta')
    test_parse_job_id()
    test_array_gone()
    print('\n' + ('FAILURES:\n  ' + '\n  '.join(failures) if failures else 'all passed'))
    sys.exit(1 if failures else 0)
