"""A memo that cannot be written is a failure, not a silent recompute next time.

On BIG (#20261204-2137) the disk quota was full from about 02:00: every memo
write failed silently, the explore shards passed, and the Figure 5 panel job
re-clustered the lost runs serially until its 6 h limit (7 of 131 panels).
Here: panels.write_memo warns and counts, leaves no .tmp, and both warm
scripts turn a failed write into a failed job.

    python -I figures_data_processing/test_memo_unsaved.py
"""
import contextlib, io, os, stat, sys, tempfile

sys.path[:0] = [os.path.dirname(os.path.abspath(__file__)), os.path.dirname(os.path.dirname(os.path.abspath(__file__)))]
import panels, explore, warm_explore, warm_panels
from experiment import Experiment

ok = fail = 0


def check(cond, what):
    global ok, fail
    ok, fail = ok + bool(cond), fail + (not cond)
    print(f"  {'ok  ' if cond else 'FAIL'} {what}")


def main():
    with tempfile.TemporaryDirectory(prefix="test_memo_unsaved_") as d:
        check(panels.write_memo(os.path.join(d, "test_a.json"), {"x": 1}), "a writable memo is written")
        ro = os.path.join(d, "test_ro")
        os.mkdir(ro)
        os.chmod(ro, stat.S_IRUSR | stat.S_IXUSR)
        f = os.path.join(ro, "test_b.json")
        n0, err = len(panels.WRITE_FAILS), io.StringIO()
        with contextlib.redirect_stderr(err):
            r = panels.write_memo(f, {"x": 1})
        check(r is False and len(panels.WRITE_FAILS) == n0 + 1, "a failed write returns False and is counted")
        check("NOT SAVED" in err.getvalue() and f in err.getvalue(), "and is warned on stderr")
        check(not os.listdir(ro), "and leaves no .tmp")
        check(warm_explore._unsaved(n0) and warm_panels._unsaved(n0), "both warm scripts report it")
        check(warm_explore._unsaved(len(panels.WRITE_FAILS)) is None, "and nothing when none failed")

        # warm_explore._one: the run computes, its memo is lost -> the job fails
        real = explore.pool
        explore.pool = lambda *a: panels.write_memo(os.path.join(ro, "test_c.json"), {})
        try:
            with contextlib.redirect_stderr(io.StringIO()):
                res = warm_explore._one((Experiment("test", "test", d), "control", "test_seed", 5, 0.01))
        finally:
            explore.pool = real
        check(res[3] and "memo write" in res[3], f"warm_explore._one fails the run: {res[3]}")
        os.chmod(ro, stat.S_IRWXU)
    print(f"{ok} ok, {fail} failed")
    return 1 if fail else 0


if __name__ == "__main__":
    sys.exit(main())
