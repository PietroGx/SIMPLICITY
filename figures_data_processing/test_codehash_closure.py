"""codehash.closure_digest: what a function does plus everything in the
repository it reaches. Synthetic modules in a throwaway directory whose name
carries `test`, treated as the repository root for the synthetic cases; then
the real entries' closures, printed against today's declared dependency lists.

    python -I figures_data_processing/test_codehash_closure.py [--dir DIR]
"""
import argparse, importlib, os, shutil, subprocess, sys, tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path[:0] = [ROOT, HERE]
import codehash as ch

ok = fail = 0


def check(cond, what):
    global ok, fail
    ok, fail = ok + bool(cond), fail + (not cond)
    print(f"  {'ok  ' if cond else 'FAIL'} {what}")


LIB = '''"""lib."""
import math
K = 3
UNUSED = 5
CACHE = {}


def callee(x):
    """Doc."""
    return x * K


def neighbour(x):
    return x - 1


def _helper(y):
    return math.sqrt(y)


class Box:
    def get(self):
        return _helper(4) + len(CACHE)
'''

MAIN = '''import lib as cl
import lib
from lib import callee


def deco(f):
    return f


@deco
def entry(n):
    cl = []
    cl.append(callee(n))
    f = lambda z: z + OFFSET
    return [f(v) for v in cl] + [lib.Box().get()]


def broken():
    return MISSING_NAME + 1


OFFSET = 1
'''

PROSE = [("lib", '"""Doc."""', '"""test reworded doc."""'),
         ("lib", "def callee(x):", "# test comment\n\n\ndef callee(x):"),
         ("main", "def entry(n):", "def entry(n):\n    \"\"\"test docstring.\"\"\"\n    # test comment\n"),
         ("main", "import lib as cl", "# test header\n\nimport lib as cl")]


def load(top, name, edits=()):
    d = os.path.join(top, name)
    os.makedirs(d)
    src = dict(lib=LIB, main=MAIN)
    for mod, a, b in edits:
        assert a in src[mod], a
        src[mod] = src[mod].replace(a, b, 1)
    for mod, text in src.items():
        with open(os.path.join(d, f"{mod}.py"), "w") as fh:
            fh.write(text)
    for m in ("lib", "main"):
        sys.modules.pop(m, None)
    importlib.invalidate_caches()
    sys.path.insert(0, d)
    try:
        main = importlib.import_module("main")
    finally:
        sys.path.remove(d)
    return d, main


def at(d, fn, *a, **k):
    saved = ch.REPO_ROOT
    ch.REPO_ROOT = os.path.realpath(d)
    try:
        return fn(*a, **k)
    finally:
        ch.REPO_ROOT = saved


def synthetic_cases(top):
    print("synthetic modules:")
    d0, m0 = load(top, "test_base")
    h0 = at(d0, ch.closure_digest, m0.entry)
    names = at(d0, ch.closure_names, m0.entry)
    print(f"    closure of entry: {names}")
    want = {"main.py:entry", "main.py:deco", "main.py:OFFSET", "lib.py:callee", "lib.py:K",
            "lib.py:Box", "lib.py:_helper", "lib.py:CACHE"}
    check(set(names) == want, "entry reaches its decorator, callee, the class, its method's callee and the read constants")
    check("lib.py:neighbour" not in names and "lib.py:UNUSED" not in names, "an unrelated neighbour and an unread constant are outside")
    check(at(d0, ch.closure_digest, m0.entry) == h0, f"same digest twice ({h0})")

    def moved(name, edits):
        d, m = load(top, name, edits)
        return at(d, ch.closure_digest, m.entry)
    check(moved("test_prose", PROSE) == h0, "comments, docstrings, blank lines: unchanged")
    check(moved("test_callee", [("lib", "return x * K", "return x * K + 1")]) != h0, "a real edit to the callee moves the caller")
    check(moved("test_neighbour", [("lib", "return x - 1", "return x - 2")]) == h0, "an edit to a neighbour in the same file: unchanged")
    check(moved("test_const", [("lib", "K = 3", "K = 4")]) != h0, "a read constant changed: moves")
    check(moved("test_unused", [("lib", "UNUSED = 5", "UNUSED = 6")]) == h0, "an unread constant changed: unchanged")
    check(moved("test_lambda", [("main", "z + OFFSET", "z - OFFSET")]) != h0, "an edit inside a lambda moves")
    check(moved("test_method", [("lib", "_helper(4)", "_helper(9)")]) != h0, "an edit inside a reached method moves")
    m0.lib.CACHE["test"] = 1
    check(at(d0, ch.closure_digest, m0.entry) == h0, "a run-time cache filled: unchanged")
    m0.lib.CACHE.clear()

    # `cl` is the module lib globally and a list inside entry: following it would
    # look up lib.append, which does not exist, and raise.
    check(not any(k.endswith(":append") for k in names), "the locally rebound `cl` is not followed")

    try:
        at(d0, ch.closure_names, m0.broken)
        check(False, "an unresolvable name raises")
    except ch.ClosureError as e:
        check("broken" in str(e) and "MISSING_NAME" in str(e), f"an unresolvable name raises: {e}")
    check(at(d0, ch.closure_names, m0.broken, outside=("MISSING_NAME",)) == ["main.py:broken"],
          "`outside` silences it")

    called = at(d0, ch.called_functions, m0.entry, 4)
    print(f"    called: {sorted(called)}")
    check(called and called <= set(names), "the tripwire's called set is inside the static closure")
    check({"main.py:entry", "lib.py:callee", "lib.py:Box", "lib.py:_helper"} <= called, "... and saw the calls it should")

    code = ("import sys; sys.path[:0]=[{d!r}, {h!r}]; import codehash as ch; ch.REPO_ROOT={r!r}; "
            "import main; print(ch.closure_digest(main.entry))").format(d=d0, h=HERE, r=os.path.realpath(d0))
    other = subprocess.run([sys.executable, "-I", "-c", code], capture_output=True, text=True,
                           env=dict(PYTHONHASHSEED="12345", PATH=os.environ.get("PATH", ""))).stdout.strip()
    check(other == h0, f"another process, another hash seed: {other}")


def key_of(v):
    return ch._code_key(ch._unwrap(v).__code__)


def real_cases():
    print("\nreal entries (report only):")
    import compute, panels, explore, outbreaks
    import test_kinds as tk
    ns_out = dict(vars(outbreaks), _boot=panels._boot)
    cases = [
        (compute._one, None, "compute.code_hash files"),
        (panels.panel1, {key_of(vars(panels)[n]) for n in tk.DECLARED["p1"][1]}, "v2.7.17's panels.MEMO_DEPS['p1']"),
        (explore._panel_build, {key_of(vars(explore)[n]) for n in tk._PANEL}, "v2.7.17's explore_panel _xmemo deps"),
        (outbreaks.grid_of, {key_of(ns_out[n]) for n in tk.OUTBREAKS_OWN}, "v2.7.17's outbreaks.OWN_DEPS"),
    ]
    for fn, declared, label in cases:
        try:
            out, dyn = ch._closure(fn)
        except ch.ClosureError as e:
            print(f"  {fn.__module__}.{fn.__qualname__}: RAISED {e}")
            continue
        code = {k for k, s in out.items() if not s.startswith(("= ", "state "))}
        print(f"  {fn.__module__}.{fn.__qualname__}: {len(out)} in closure ({len(code)} code, "
              f"{len(out) - len(code)} constants), digest {ch.closure_digest(fn)}")
        for x in dyn:
            print(f"      dynamic: {x}")
        if declared is None:
            files = {os.path.relpath(os.path.realpath(p), ROOT) for p in
                     (compute.__file__, compute.cl.__file__, compute.cp.__file__)}
            reached = {k.split(":")[0] for k in out}
            print(f"      files reached, not in {label}: {sorted(reached - files)}")
            print(f"      files in {label}, not reached: {sorted(files - reached)}")
        else:
            print(f"      in closure, not in {label}: {sorted(code - declared)}")
            print(f"      in {label}, not in closure: {sorted(declared - code)}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dir", default=None)
    a = ap.parse_args()
    top = tempfile.mkdtemp(prefix="test_codehash_closure_", dir=a.dir)
    try:
        synthetic_cases(top)
    finally:
        shutil.rmtree(top)
        for m in ("lib", "main"):
            sys.modules.pop(m, None)
    real_cases()
    print(f"\n{ok} ok, {fail} failed")
    sys.exit(1 if fail else 0)


if __name__ == "__main__":
    main()
