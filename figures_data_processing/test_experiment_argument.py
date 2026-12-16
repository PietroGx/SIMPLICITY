#!/usr/bin/env python3
"""Two experiments served by one process at once: panels and explore take the
experiment from the store (experiment.Experiment.of), not from the globals
panels.EXP_NUM / EXP_NAME, which this test sets to a wrong experiment on purpose.

    python -I figures_data_processing/test_experiment_argument.py --make   # build the second fixture once
    python -I figures_data_processing/test_experiment_argument.py          # run (computes under a 2 GB scope)

The second experiment is the refactoring fixture's raw output copied under the
stamp test-refactor-fixture-2 with seed_0000 and seed_0001 swapped in every
scenario, and its store made by prepare.py --local at the operating point. No
new simulation. Its answers are the fixture's pins with the two seeds swapped,
so a request that reads the other experiment's raw output gets the other seed.

  raw    Data/test_smoke_impact_long_shedders_#test-refactor-fixture-2/
  store  Data/test_refactor_fixture_#2/figures/test_smoke_impact_long_shedders_test-refactor-fixture-2/exploration

Store 1 is copied under its <name>_<stamp> directory (resolved by name); store 2
under test_store_two/ (resolved only through its experiment.json). Both copies
hold no memo, so every answer reads the raw output. Plus an AST check that no
function reads EXP_NUM or panels.EXP_NAME.
"""
import argparse, ast, json, os, shutil, subprocess, sys, threading

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path[:0] = [HERE, ROOT]
import test_fixture_answers as tfa                                # noqa: E402

STAMP2 = "test-refactor-fixture-2"
RAW1 = os.path.join(ROOT, "Data", f"{tfa.EXP_NAME}_#{tfa.STAMP}")
RAW2 = os.path.join(ROOT, "Data", f"{tfa.EXP_NAME}_#{STAMP2}")
FIX2 = os.path.join(ROOT, "Data", "test_refactor_fixture_#2")
STORE2 = os.path.join(FIX2, "figures", f"{tfa.EXP_NAME}_{STAMP2}", "exploration")
SCRATCH = os.path.join(FIX2, "test_experiment_argument_scratch")
SWAP = {"seed_0000": "seed_0001", "seed_0001": "seed_0000"}
SCOPE = ["systemd-run", "--user", "--scope", "-q", "-p", "MemoryMax=2G"]
PY = sys.executable

ok = fail = 0


def check(cond, what):
    global ok, fail
    ok, fail = ok + bool(cond), fail + (not cond)
    print(f"  {'ok  ' if cond else 'FAIL'} {what}")


def env():
    e = dict(os.environ, SIMPLICITY_SMOKE="1", SIMPLICITY_EXPERIMENT_SETTINGS=tfa.SETTINGS,
             CONDA_DEFAULT_ENV="simplicity")
    e["PATH"] = os.path.dirname(PY) + os.pathsep + e.get("PATH", "")
    for k in ("STORE", "STAMP", "EXP_NAME", "SEEDS"):
        e.pop(k, None)
    return e


def make():
    for d in (RAW2, FIX2):
        if os.path.isdir(d):
            shutil.rmtree(d)
    shutil.copytree(RAW1, RAW2)
    out = os.path.join(RAW2, "04_Output")
    for scen in sorted(os.listdir(out)):
        for sim in sorted(os.listdir(os.path.join(out, scen))):
            d = os.path.join(out, scen, sim)
            if os.path.isdir(d):
                a, b, t = (os.path.join(d, n) for n in ("seed_0000", "seed_0001", "test_swap"))
                os.rename(a, t), os.rename(b, a), os.rename(t, b)
    f = os.path.join(RAW2, "experiment_state.json")
    with open(f) as fh:
        st = json.load(fh)
    st["experiment"] = os.path.basename(RAW2)
    with open(f, "w") as fh:
        json.dump(st, fh, indent=2)
    cmd = SCOPE + [PY, "-I", os.path.join(HERE, "prepare.py"), "--local", "--stamp", STAMP2,
                   "--exp-name", tfa.EXP_NAME, "--store", os.path.join(FIX2, "figures"), "--seeds", "2",
                   "--procs", "1", "--skip", "fig1_model"]
    print(" ".join(cmd), flush=True)
    sys.exit(subprocess.run(cmd, cwd=ROOT, env=env()).returncode)


def names():
    pick = ("run_daily__", "explore__", "explore_panel__")
    labs = ("__op", "__fig5", "__r1", "__r2")
    return [(n, m, f, q) for n, m, f, q in tfa.queries() if n.startswith(pick) and n.endswith(labs)]


def swapped(o):
    if isinstance(o, dict):
        return {k: swapped(v) for k, v in o.items()}
    if isinstance(o, list):
        return [swapped(v) for v in o]
    return SWAP.get(o, o) if isinstance(o, str) else o


def expected(store, name):
    """Store 1: the pin. Store 2: the pin of the other seed (or every run reversed), seeds renamed."""
    other = name
    if store == 2 and not name.startswith("explore_panel__"):
        p = name.split("__")
        p[2] = str(1 - int(p[2]))
        other = "__".join(p)
    with open(os.path.join(tfa.PINS, f"{other}.json")) as fh:
        a = json.load(fh)
    if store == 2:
        a = swapped(a)
        if "seed_index" in a:
            a["seed_index"] = 1 - a["seed_index"]
        for v in a.get("scenarios", {}).values():
            v["runs"].reverse()
    return json.dumps(a, sort_keys=True, indent=1) + "\n"


def concurrent(s1, s2, out):
    """In its own process: both stores in two threads, query by query in step."""
    os.chdir(ROOT)
    import importlib
    import panels, explore
    panels.EXP_NUM, panels.EXP_NAME = "test-wrong-stamp", "test_wrong_name"
    explore._seed_names.cache_clear()
    qs, bar, res = names(), threading.Barrier(2), {}

    def run(lab, store):
        sa = os.path.abspath(store)
        got = {}
        for name, mod, fn, q in qs:
            bar.wait()
            try:
                ans = json.loads(json.dumps(getattr(importlib.import_module(mod), fn)(store, dict(q))))
                ans.pop("cached", None)
            except Exception as exc:                                # noqa: BLE001
                ans = {"raises": type(exc).__name__, "message": str(exc)}
            got[name] = json.dumps(ans, sort_keys=True, indent=1).replace(sa, "<store>") + "\n"
        res[lab] = got
    ts = [threading.Thread(target=run, args=(lab, s)) for lab, s in (("1", s1), ("2", s2))]
    [t.start() for t in ts]
    [t.join() for t in ts]
    res["globals"] = [panels.EXP_NUM, panels.EXP_NAME]
    res["seed_cache"] = explore._seed_names.cache_info().currsize
    with open(out, "w") as fh:
        json.dump(res, fh)


def reads_globals():
    """(file:line, text) of every read of EXP_NUM, of panels.EXP_NAME, and of a
    bare EXP_NAME inside a function of panels.py or explore.py; this file, which
    reads them back to see they stayed wrong, excepted."""
    hits = []
    for d in (HERE, os.path.join(ROOT, "tests")):
        for f in sorted(os.listdir(d)):
            if not f.endswith(".py") or f == os.path.basename(__file__):
                continue
            p = os.path.join(d, f)
            with open(p) as fh:
                tree = ast.parse(fh.read())
            owner = d == HERE and f in ("panels.py", "explore.py")
            for fn in (n for n in ast.walk(tree) if isinstance(n, (ast.FunctionDef, ast.AsyncFunctionDef, ast.Lambda))):
                for n in ast.walk(fn):
                    if isinstance(n, ast.Attribute) and isinstance(n.ctx, ast.Load) and (
                            n.attr == "EXP_NUM" or n.attr == "EXP_NAME" and getattr(n.value, "id", "") == "panels"):
                        hits.append(f"{os.path.relpath(p, ROOT)}:{n.lineno} .{n.attr}")
                    if isinstance(n, ast.Name) and isinstance(n.ctx, ast.Load) and (
                            n.id == "EXP_NUM" or n.id == "EXP_NAME" and owner):
                        hits.append(f"{os.path.relpath(p, ROOT)}:{n.lineno} {n.id}")
    return sorted(set(hits))


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--make", action="store_true", help="build the second fixture (no simulation)")
    ap.add_argument("--keep", action="store_true", help="keep the scratch stores")
    ap.add_argument("--pass", dest="pass_", nargs=3, help=argparse.SUPPRESS)
    a = ap.parse_args()
    if a.pass_:
        return concurrent(*a.pass_)
    if a.make:
        return make()

    print("no function reads the experiment globals:")
    hits = reads_globals()
    check(not hits, f"EXP_NUM / panels.EXP_NAME read in no function body{': ' + ', '.join(hits) if hits else ''}")
    import panels, explore
    from experiment import Experiment
    check(hasattr(panels, "EXP_NUM") and hasattr(panels, "EXP_NAME") and callable(explore._seed_names.cache_clear),
          "panels.EXP_NUM, panels.EXP_NAME and explore._seed_names.cache_clear still exist")

    print("\ntwo experiments, two threads, one process:")
    if not os.path.isdir(STORE2):
        check(False, f"no second fixture at {STORE2}: run with --make")
        return finish()
    check(Experiment.of(tfa.STORE_ROOT + "/exploration") == Experiment(tfa.EXP_NAME, tfa.STAMP, tfa.STORE_ROOT + "/exploration"),
          f"fixture store resolves to {tfa.EXP_NAME} #{tfa.STAMP} from its directory name")
    check(not os.path.isfile(os.path.join(tfa.STORE_ROOT, "exploration", "experiment.json")),
          "the fixture store has no experiment.json (made before it existed)")
    j2 = os.path.join(STORE2, "experiment.json")
    check(os.path.isfile(j2) and json.load(open(j2)) == dict(name=tfa.EXP_NAME, stamp=STAMP2),
          "prepare.py wrote the second store's experiment.json")
    try:
        s1 = tfa.scratch_copy(os.path.join(SCRATCH, "test_one"), memos=False)
        if os.path.isdir(os.path.join(SCRATCH, "test_store_two")):
            shutil.rmtree(os.path.join(SCRATCH, "test_store_two"))
        s2 = os.path.join(SCRATCH, "test_store_two", "exploration")
        shutil.copytree(STORE2, s2, ignore=lambda d, n: [x for x in n if x in ("_explore", "_panels")])
        check(Experiment.of(s2) == Experiment(tfa.EXP_NAME, STAMP2, s2),
              "the second copy, in a directory not named <name>_<stamp>, resolves from experiment.json")
        out = os.path.join(SCRATCH, "test_experiment_argument_pass.json")
        subprocess.run(SCOPE + [PY, "-I", os.path.abspath(__file__), "--pass", s1, s2, out],
                       cwd=ROOT, env=env(), check=True)
        with open(out) as fh:
            r = json.load(fh)
    finally:
        if not a.keep:
            shutil.rmtree(SCRATCH, ignore_errors=True)
    check(r["globals"] == ["test-wrong-stamp", "test_wrong_name"], f"the globals stayed wrong: {r['globals']}")
    check(r["seed_cache"] == 10, f"explore._seed_names holds both experiments' 5 scenarios: {r['seed_cache']}")
    for lab in ("1", "2"):
        bad = [n for n in r[lab] if r[lab][n] != expected(int(lab), n)]
        check(not bad, f"store {lab}: {len(r[lab]) - len(bad)}/{len(r[lab])} answers equal "
              + ("the pins" if lab == "1" else "the pins with seed_0000 and seed_0001 swapped")
              + (f"; DIFFER: {bad[:5]}" if bad else ""))
    differ = sum(expected(1, n) != expected(2, n) for n in r["1"])
    check(differ >= len(r["1"]) // 2, f"the two experiments' answers differ in {differ} of {len(r['1'])}: "
          "a mix-up would show")
    return finish()


def finish():
    print(f"\n{ok} ok, {fail} failed")
    sys.exit(1 if fail else 0)


if __name__ == "__main__":
    main()
