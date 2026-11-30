"""A process pool that survives a killed worker.

multiprocessing.Pool never returns the task of a worker the kernel killed (out
of memory under Slurm): imap waits for it until the job's walltime, which is
how the pack job of #20261127-1353 sat 2 h 50 min on its last 16 jobs.
concurrent.futures notices (BrokenProcessPool). run() then retries whatever was
unfinished with half the processes; at one process the job that was running is
the one that died, and it is reported as killed instead of retried.
"""
from concurrent.futures import ProcessPoolExecutor, as_completed
from concurrent.futures.process import BrokenProcessPool

KILLED = "worker killed (out of memory?)"


def run(fn, jobs, procs, initializer=None, initargs=(), on_shrink=None):
    """Yield (job, result, error) once per job, in completion order.

    error is None on success, KILLED when the job's worker died alone, else the
    exception fn raised. on_shrink(procs, n_left) is called before each retry.
    """
    todo, procs = list(jobs), max(1, int(procs))
    while todo:
        broken = []
        with ProcessPoolExecutor(procs, initializer=initializer, initargs=initargs) as ex:
            futs = {ex.submit(fn, j): i for i, j in enumerate(todo)}
            for f in as_completed(futs):
                i = futs[f]
                try:
                    yield todo[i], f.result(), None
                except BrokenProcessPool:
                    broken.append(i)
                except Exception as exc:                          # noqa: BLE001
                    yield todo[i], None, f"{type(exc).__name__}: {exc}"
        if not broken:
            return
        broken.sort()
        if procs == 1:          # one worker runs jobs in order: the first unfinished killed it
            yield todo[broken[0]], None, KILLED
            broken = broken[1:]
        else:
            procs = max(1, procs // 2)
        todo = [todo[i] for i in broken]
        if on_shrink and todo:
            on_shrink(procs, len(todo))
