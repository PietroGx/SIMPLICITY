'''A resume submits only the unfinished repeats, so nothing is left held.

Arrays 26958658 (180 positions, 10 released) and 26958715 (300) were resumed
phases: the runner submitted every position, set_state never moves a COMPLETED
repeat back to SUBMITTED, so release_simulations never released the completed
ones and they sat in the queue as JobHeldUser for good. Here the real polling
loop (tests/test_slurm_lifecycle.py's fake controller) resumes an experiment
with 3 of 6 repeats completed: the array must have 3 positions, each resolving
to one unfinished repeat, every unfinished one run once, the completed ones
neither run nor rewritten, and no task left held.

    python tests/test_slurm_resume_subset.py
'''
import json
import os
import shutil
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

from test_slurm_lifecycle import build, drive, ran, check, failures, jobs, slurm


def test_resume_submits_only_unfinished():
    root = tempfile.mkdtemp(prefix='test_slurm_resume_subset_')
    name = 'test_resume_subset'
    real_resuming = slurm.resuming
    try:
        build(os.path.join(root, 'Data'), name, n_simulations=3, n_seeds=2)
        keys = [(g, r['index']) for g, r in jobs.all_repeats(name)]
        done, left = keys[0::2], keys[1::2]
        for g, i in done:
            jobs.set_state(name, g, i, jobs.COMPLETED)
        g, i = left[0]
        jobs.set_state(name, g, i, jobs.FAILED)          # cleared by the resume, re-run
        before = {k: jobs.get_state(name, *k) for k in done}

        slurm.resuming = lambda: True                    # drive() clears SIMPLICITY_RESUME
        drive(root, name, plan={})

        fake = json.load(open(os.path.join(root, 'fakeslurm.json')))
        sub = jobs.read_submission(name, '001')
        print('\na resume with 3 of 6 repeats completed')
        check('array size == unfinished count', len(fake['tasks']), len(left))
        check('submission map == the unfinished repeats, in order', [tuple(p) for p in sub], left)
        check('no task left held', [t for t, x in fake['tasks'].items() if x['held']], [])
        check('every unfinished repeat ran exactly once', ran(root),
              {f'{g}_{i:06d}': 1 for g, i in left})
        check('completed repeats untouched', {k: jobs.get_state(name, *k) for k in done}, before)
        check('all six completed', jobs.count_states(name), {jobs.COMPLETED: 6})
    finally:
        slurm.resuming = real_resuming
        shutil.rmtree(root, ignore_errors=True)


if __name__ == '__main__':
    test_resume_submits_only_unfinished()
    print('\n' + ('FAILURES:\n  ' + '\n  '.join(failures) if failures else 'all passed'))
    sys.exit(1 if failures else 0)
