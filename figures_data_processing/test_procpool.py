"""procpool.run survives killed workers: every job is answered once, the jobs
whose worker the kernel kills are reported as KILLED, the rest succeed, and
nothing hangs (a 60 s alarm fails the test instead of waiting for a walltime).
Then warm_panels and warm_explore are checked to route through it.

    python -I figures_data_processing/test_procpool.py
"""
import os, signal, sys, time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import procpool

ok = fail = 0
TAG = None


def check(cond, what):
    global ok, fail
    ok, fail = ok + bool(cond), fail + (not cond)
    print(f"  {'ok  ' if cond else 'FAIL'} {what}")


def _init(tag):
    global TAG
    TAG = tag


def _job(j):
    if j < 0:
        os.kill(os.getpid(), signal.SIGKILL)       # what the OOM killer does
    if j == 999:
        raise ValueError("bad input")
    time.sleep(0.01)
    return (TAG, j * j)


def collect(jobs, procs, **kw):
    shrinks = []
    out = list(procpool.run(_job, jobs, procs, _init, ("test_procpool",),
                            on_shrink=lambda n, left: shrinks.append((n, left)), **kw))
    return out, shrinks


def main():
    signal.signal(signal.SIGALRM, lambda *_: (print("  FAIL hung"), os._exit(1)))
    signal.alarm(60)

    out, shrinks = collect(list(range(20)), 4)
    check(sorted(j for j, _, _ in out) == list(range(20)), "no kill: every job answered once")
    check(all(e is None and r == ("test_procpool", j * j) for j, r, e in out),
          "no kill: results right, initializer ran")
    check(shrinks == [], "no kill: no retry")

    jobs = list(range(30)) + [-1]
    out, shrinks = collect(jobs, 4)
    check(sorted(j for j, _, _ in out) == sorted(jobs), "one killer: every job answered once")
    check([j for j, _, e in out if e] == [-1] and dict((j, e) for j, _, e in out)[-1] == procpool.KILLED,
          "one killer: only it is reported, as KILLED")
    check(shrinks and shrinks[0][0] == 2, f"one killer: retried on fewer processes {shrinks}")

    jobs = [-1, 5, -2, 7, 8, -3] + list(range(10, 20))
    out, _ = collect(jobs, 3)
    check(sorted(j for j, _, _ in out) == sorted(jobs), "three killers: every job answered once")
    check(sorted(j for j, _, e in out if e == procpool.KILLED) == [-3, -2, -1],
          "three killers: exactly they are KILLED")
    check(all(r == ("test_procpool", j * j) for j, r, e in out if j >= 0), "three killers: the rest right")

    out, _ = collect([1, 999, 2], 2)
    check([e for j, _, e in out if j == 999] == ["ValueError: bad input"], "a raised exception is reported, not retried")

    out, _ = collect([], 4)
    check(out == [], "no jobs: nothing")
    signal.alarm(0)

    for f in ("warm_panels.py", "warm_explore.py"):
        s = open(os.path.join(os.path.dirname(os.path.abspath(__file__)), f)).read()
        check("procpool.run(" in s and "multiprocessing" not in s, f"{f} uses procpool, not multiprocessing.Pool")

    print(f"\n{ok} passed, {fail} failed")
    return 1 if fail else 0


if __name__ == "__main__":
    sys.exit(main())
