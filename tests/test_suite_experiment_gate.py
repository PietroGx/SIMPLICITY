#!/usr/bin/env python3
"""The studio's per-request experiment (figures_gui/server.py): experiments(),
exp_of() and GATE, which rebinds panels.EXP_NUM / EXP_NAME per request.

    python -I tests/test_suite_experiment_gate.py

No server, no data: a scratch base store named test_suite_experiment_gate_*
with two empty experiment stores, removed at exit.
"""
import atexit
import os
import shutil
import sys
import tempfile
import threading
import time

REPO = os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), os.pardir))
sys.path.insert(0, os.path.join(REPO, "figures_gui"))
sys.argv = [sys.argv[0]]

import server                                                     # noqa: E402
import panels                                                     # noqa: E402

BASE = tempfile.mkdtemp(prefix="test_suite_experiment_gate_")
atexit.register(shutil.rmtree, BASE, True)
for tag in ("test_exp_1", "test_exp_20261127-1353", "test_no_store_1"):
    os.makedirs(os.path.join(BASE, tag, "exploration" if "store" not in tag else "fig1"))
server.BASE_STORE = BASE
server.DEFAULT = server.Exp("test_exp", "1")

fails = []


def check(label, ok):
    print(("  ok   " if ok else "  FAIL ") + label)
    if not ok:
        fails.append(label)


ex = server.experiments()
check(f"experiments() lists the stores with an exploration/: {sorted(ex)}",
      sorted(ex) == ["test_exp_1", "test_exp_20261127-1353"])
check("a stamp with a dash parses as name + stamp",
      (ex["test_exp_20261127-1353"].name, ex["test_exp_20261127-1353"].stamp) == ("test_exp", "20261127-1353"))
check("no exp is the default", server.exp_of({}) is server.DEFAULT)
for bad in ("test_no_store_1", "../test_exp_1", "test_exp_9"):
    try:
        server.exp_of({"exp": bad})
        check(f"{bad!r} refused", False)
    except LookupError:
        check(f"{bad!r} refused", True)

# two experiments asking at once: inside the gate the globals are always the
# holder's, and the two never overlap
a, b = ex["test_exp_1"], ex["test_exp_20261127-1353"]
inside, wrong, lock = [], [], threading.Lock()


def worker(e, n):
    for _ in range(n):
        with server.GATE.hold(e):
            with lock:
                inside.append(e.tag)
            if (panels.EXP_NUM, panels.EXP_NAME) != (e.stamp, e.name):
                wrong.append(e.tag)
            time.sleep(0.002)
            if (panels.EXP_NUM, panels.EXP_NAME) != (e.stamp, e.name):
                wrong.append(e.tag)
            with lock:
                inside.remove(e.tag)
                if len(set(inside)) > 1:
                    wrong.append("overlap")


ts = [threading.Thread(target=worker, args=(e, 40)) for e in (a, b, a, b, a)]
t0 = time.time()
[t.start() for t in ts]
[t.join(30) for t in ts]
check(f"200 holds by five threads over two experiments finished ({time.time() - t0:.1f} s)",
      not any(t.is_alive() for t in ts))
check(f"the globals were the holder's every time, never two experiments at once ({len(wrong)} wrong)",
      not wrong)

# the per-scenario seed-name cache is cleared when the experiment changes
calls = []
server.GATE.clear.append(lambda: calls.append(1))
with server.GATE.hold(b):
    pass
calls.clear()
with server.GATE.hold(b):
    pass
n_same = len(calls)
with server.GATE.hold(a):
    pass
check(f"caches cleared on a switch only ({n_same} on a repeat, {len(calls) - n_same} on a switch)",
      (n_same, len(calls)) == (0, 1))

print(f"\n{'FAILED: ' + str(len(fails)) if fails else 'all passed'}")
sys.exit(1 if fails else 0)
