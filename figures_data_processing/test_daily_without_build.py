#!/usr/bin/env python3
"""A daily answer never opens the clade build, and a warm pass over existing
records opens none. On scratch copies of the refactoring fixture's store:

  equal    for every clade build of the fixture, every scenario and seed: each
           clade of the daily record at the build's (k, m_T) carries the `tem`
           and `trunc` the build holds for the clade of that name
  stubbed  every run_daily answer of test_fixture_answers equals its pin with
           panels._load_builds replaced by a function that raises
  warm     after one warm_panels.py pass, plan(missing=True) is empty and made
           it with no records.load, no entry call, no scenario file of a build
           opened; the .rec files it opened (line 1 only, for the kinds keyed
           on other records) are counted. Then the command itself, --missing:
           0 jobs.

    python -I figures_data_processing/test_daily_without_build.py [--keep]
"""
import argparse, builtins, collections, glob, json, os, shutil, subprocess, sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path[:0] = [HERE, ROOT]
import test_fixture_answers as tfa                                # noqa: E402
import storefile as sf                                             # noqa: E402

SCRATCH = os.path.join(tfa.FIXTURE, "test_daily_without_build_scratch")
os.environ.update(SIMPLICITY_SMOKE="1", SIMPLICITY_EXPERIMENT_SETTINGS=tfa.SETTINGS)
ok = fail = 0


def check(cond, what):
    global ok, fail
    ok, fail = ok + bool(cond), fail + (not cond)
    print(f"  {'ok  ' if cond else 'FAIL'} {what}", flush=True)


def equal(store):
    print("equal (the daily record's tem and trunc against every build):")
    import panels
    from experiment import Experiment
    exp = Experiment.of(store)
    n = collections.Counter()
    bad = []
    for f in sorted(glob.glob(os.path.join(store, "cache", "*__*", "index.json"))):
        with open(f) as fh:
            idx = json.load(fh)
        p = idx["params"]
        n["builds"] += 1
        n[f"window {p['window']}"] += 1
        for sc in idx["scenarios"]:
            runs = sf.load(os.path.join(os.path.dirname(f), f"clades_{sc}.json"))["runs"]
            for r in runs:
                bc = {str(c["name"]): c for c in r["clades"]}
                ser = panels._daily_series(exp, int(p["k"]), sc, r["seed"], float(p["mt"]))
                n["records read"] += 1
                for c in ser["clades"]:
                    b = bc.get(str(c["name"]))
                    n["clades"] += 1
                    post = p["window"] == "post"       # a whole-record build truncates nothing (views.run_daily)
                    if b is None or c["tem"] != b["tem"] or type(c["tem"]) is not type(b["tem"]) \
                            or bool(post and c["trunc"]) != bool(b["trunc"]):
                        bad.append((os.path.basename(os.path.dirname(f)), sc, r["seed"], c["name"]))
                        continue
                    n["trunc true"] += bool(b["trunc"])
                    n["tem > 0"] += b["tem"] > 0
    daily = len({os.path.basename(x) for x in glob.glob(os.path.join(store, "cache", "_panels", "daily_*.rec"))})
    check(not bad and n["clades"] > 0, f"{n['clades']} clades of {daily} daily records against {n['builds']} "
          f"builds ({n['window post']} post-window, {n['window all']} whole-record): tem and trunc equal, "
          f"each daily clade found in its build by name; {n['trunc true']} are truncated, {n['tem > 0']} have tem > 0"
          + (f"; DIFFER {bad[:5]}" if bad else ""))


def stubbed(store):
    print("stubbed (panels._load_builds raises):")
    import panels, records

    def refuse(*a, **k):
        raise AssertionError("a daily answer opened the clade build")
    real, loads = panels._load_builds, []
    real_load = records.load
    panels._load_builds = refuse
    records.load = lambda s, kind, k: loads.append(kind) or real_load(s, kind, k)
    out = os.path.join(SCRATCH, "test_stubbed.json")
    try:
        tfa.compute_pass(store, out, ["run_daily"])
    finally:
        panels._load_builds, records.load = real, real_load
    with open(out) as fh:
        got = json.load(fh)["answers"]
    bad = []
    for name, a in got.items():
        with open(os.path.join(tfa.PINS, f"{name}.json")) as fh:
            if fh.read() != a:
                bad.append(name)
    raises = sum(a.startswith('{\n "message"') for a in got.values())
    check(len(got) == 30 and not bad, f"{len(got)} run_daily answers equal their pins, {raises} of them a pinned "
          f"error, _load_builds never called" + (f"; DIFFER {bad}" if bad else ""))
    check(set(loads) == {"daily"} and len(loads) == len(got) - raises,
          f"each answer loaded one saved record, its daily record: {dict(collections.Counter(loads))}")


def warm(store):
    print("warm (a second pass over existing records):")
    cmd = [sys.executable, "-I", os.path.join(HERE, "warm_panels.py"), "--store", store, "--stamp", tfa.STAMP,
           "--exp-name", tfa.EXP_NAME, "--procs", "1"]
    r = subprocess.run(cmd, cwd=ROOT, capture_output=True, text=True)
    last = (r.stdout.strip().splitlines() or [""])[-1]
    check(r.returncode == 0 and "0 failed" in last, f"first pass: {last}" + ("" if r.returncode == 0 else r.stderr[-300:]))

    import kinds, panels, records, warm_panels
    full = warm_panels.plan(store, warm_panels.KINDS)[1]
    calls, loads, opened = [], [], collections.Counter()
    real_entry, real_load, real_lb, real_open = kinds.entry, records.load, panels._load_builds, builtins.open

    def counting_open(f, *a, **k):
        s = os.fspath(f) if isinstance(f, (str, bytes, os.PathLike)) else ""
        b = os.path.basename(s)
        opened[".rec" if s.endswith(".rec") else "scenario" if b.startswith("clades_")
               else "index.json" if b == "index.json" else "other"] += 1
        return real_open(f, *a, **k)
    kinds.entry = lambda kind: calls.append(kind) or real_entry(kind)
    records.load = lambda s, kind, k: loads.append(kind) or real_load(s, kind, k)
    panels._load_builds = lambda *a: calls.append("_load_builds") or real_lb(*a)
    builtins.open = counting_open
    try:
        left = warm_panels.plan(store, warm_panels.KINDS, missing=True)[1]
    finally:
        kinds.entry, records.load, panels._load_builds, builtins.open = real_entry, real_load, real_lb, real_open
    by = collections.Counter(k for k, _ in full)
    check(len(full) > 0 and not left, f"plan(missing=True): {len(left)} of {len(full)} jobs left "
          f"({dict(sorted(by.items()))})")
    check(not calls and not loads and not opened["scenario"],
          f"made with {len(loads)} records.load, {len(calls)} entry or _load_builds calls, "
          f"{opened['scenario']} scenario files of a build opened")
    print(f"    files it opened: {dict(sorted(opened.items()))} (.rec: line 1 only, records.provenance, for the "
          f"across_rows content digests that key across_ci and across_size)")
    r = subprocess.run(cmd + ["--missing"], cwd=ROOT, capture_output=True, text=True)
    line = next((x for x in r.stdout.splitlines() if " jobs" in x and "processes" in x), "")
    check(r.returncode == 0 and line.startswith("[warm] 0 jobs whose record is absent"),
          f"warm_panels.py --missing, second pass: {line!r}")
    one = next(j for j in full if j[0] == "p3")
    kind, parts = warm_panels.job_record(store, one)
    os.remove(records.path(store, kind, records.key_of(store, kind, parts)[0]))
    left = warm_panels.plan(store, warm_panels.KINDS, missing=True)[1]
    check(left == [one], f"one p3 record deleted: plan(missing=True) lists that job alone ({len(left)})")
    rows = next(j for j in full if j[0] == "across_rows")
    kind, parts = warm_panels.job_record(store, rows)
    os.remove(records.path(store, kind, records.key_of(store, kind, parts)[0]))
    left = collections.Counter(k for k, _ in warm_panels.plan(store, warm_panels.KINDS, missing=True)[1])
    mts = len({q["mt"] for k, q in full if k == "across_rows"})
    check(left["across_rows"] == 1 and left["across_ci"] == left["across_size"] > 0 and left["p3"] == 1
          and set(left) == {"p3", "across_rows", "across_ci", "across_size"},
          f"one across_rows record deleted: its job and the across_ci and across_size jobs that read it are "
          f"listed ({dict(sorted(left.items()))}; {mts} m_T values in the grid), nothing computed to find out")


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--keep", action="store_true", help="keep the scratch store")
    a = ap.parse_args()
    if not os.path.isdir(tfa.STORE_ROOT):
        sys.exit(f"no fixture store at {tfa.STORE_ROOT}: python -I figures_data_processing/make_test_refactor_fixture.py")
    os.chdir(ROOT)
    shutil.rmtree(SCRATCH, ignore_errors=True)
    os.makedirs(SCRATCH)
    try:
        store = tfa.scratch_copy(os.path.join(SCRATCH, "test_store"), memos=True)
        import kinds
        [kinds.code(k) for k in kinds.KINDS]      # the digests, before any function is replaced below
        equal(store)
        stubbed(store)
        warm(store)
    finally:
        if not a.keep:
            shutil.rmtree(SCRATCH, ignore_errors=True)
    print(f"\n{ok} ok, {fail} failed")
    sys.exit(1 if fail else 0)


if __name__ == "__main__":
    main()
