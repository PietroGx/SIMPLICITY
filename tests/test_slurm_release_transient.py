'''A Slurm controller error on the release path is retried, not fatal.

#20261204-2135 died at 22:06 when squeue printed "slurm_load_jobs error: Socket
timed out on send/recv operation" and exited non-zero inside release_simulations,
which asserted on it. Here the real polling loop (tests/test_slurm_lifecycle.py's
fake controller) runs while the first squeue --Format=ArrayJobID calls and the
first scontrol release fail; every repeat must still run once and complete.

    python tests/test_slurm_release_transient.py
'''
import os
import shutil
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import test_slurm_lifecycle as lc
from test_slurm_lifecycle import build, drive, ran, check, failures, jobs


def test_transient_release_errors():
    root = tempfile.mkdtemp(prefix='test_slurm_release_transient_')
    real_run = subprocess.run
    fails = {'squeue': 2, 'scontrol': 1}
    seen = {'squeue': 0, 'scontrol': 0}

    def flaky(cmd, *a, **k):
        name = os.path.basename(cmd[0]) if isinstance(cmd, (list, tuple)) and cmd else ''
        key = ('squeue' if name.startswith('squeue') and any('ArrayJobID' in c for c in cmd)
               else 'scontrol' if name.startswith('scontrol') and 'release' in cmd else None)
        if key and seen[key] < fails[key]:
            seen[key] += 1
            return subprocess.CompletedProcess(cmd, 1, stdout=b'', stderr=b'')
        return real_run(cmd, *a, **k)

    try:
        build(os.path.join(root, 'Data'), 'test_release_transient', n_simulations=2, n_seeds=2)
        subprocess.run = flaky
        try:
            drive(root, 'test_release_transient', plan={})
        finally:
            subprocess.run = real_run
        print('\nsqueue and scontrol release failed first, the loop went on')
        check('squeue errors injected', seen['squeue'], 2)
        check('scontrol release errors injected', seen['scontrol'], 1)
        check('every repeat completed', jobs.count_states('test_release_transient'),
              {jobs.COMPLETED: 4})
        check('each ran exactly once', sorted(set(ran(root).values())), [1])
    finally:
        subprocess.run = real_run
        shutil.rmtree(root, ignore_errors=True)


if __name__ == '__main__':
    test_transient_release_errors()
    print('\n' + ('FAILURES:\n  ' + '\n  '.join(failures) if failures else 'all passed'))
    sys.exit(1 if failures else 0)
