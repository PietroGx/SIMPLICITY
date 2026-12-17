"""explore must not read tx/ and runs/ while they are rewritten (v2.6.51).

A re-precompute of two runs with a figure store: all 20 explore tasks died in
9-17 s, JSONDecodeError in explore._store_seeds, because run_precompute.sh
submitted explore alongside slurm_tx.sh and slurm_runs.sh, which rewrote
runs/index.json and tx/*.json in place. Here: (a) the --dry-run chain has
explore afterany on tx and runs, and warm and pack still wait on what they
read; (b) prep/atomic_json.dump_atomic never leaves a partial target, the
exporters write only through it, and _store_seeds reading during a rewrite
never fails.

    python -I figures_data_processing/test_precompute_order.py
"""
import ast, json, multiprocessing as mp, os, re, subprocess, sys, tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path[:0] = [HERE, os.path.join(HERE, "prep"), ROOT]
from atomic_json import dump_atomic
import storefile as sf

ok = fail = 0


def check(cond, what):
    global ok, fail
    ok, fail = ok + bool(cond), fail + (not cond)
    print(f"  {'ok  ' if cond else 'FAIL'} {what}")


STUB = r"""#!/bin/bash
case " $* " in
  *" --print-paths "*) echo "test_precompute_order 1 test_rel $TEST_D/store $TEST_D/cache $TEST_D/root" ;;
  *" --missing-groups "*|*" --groups "*) echo 0 ;;
  *" --missing "*|*" --list "*) echo test_build_0 ;;
  *check_clustering_module*) echo "test ok" ;;
  *"versions.py check"*) echo "[versions] 19 of 19 record kinds ledgered (test)" ;;
  *"versions.py files"*) echo figures_data_processing/compute.py ;;
  *) [ "$1" = "-" ] && { cat >/dev/null; if [ $# -gt 1 ]; then echo "gate-exp $4 $2"; else echo test_hash; fi; } ;;
esac
"""


def dry_run(d, *extra):
    """run_precompute.sh --dry-run itself; only its python checks are stubbed."""
    with open(os.path.join(d, "python"), "w") as fh:
        fh.write(STUB)
    os.chmod(os.path.join(d, "python"), 0o755)
    env = dict(os.environ, PATH=f"{d}:{os.environ['PATH']}", CONDA_DEFAULT_ENV="simplicity",
               TEST_D=d, STORE=os.path.join(d, "store"), STAMP="1", EXP_NAME="test_precompute_order")
    r = subprocess.run(["bash", os.path.join(HERE, "run_precompute.sh"), "--dry-run", *extra],
                       cwd=ROOT, env=env, capture_output=True, text=True, timeout=120)
    subs = {}
    for line in r.stderr.splitlines():
        m = re.match(r"\s*\[dry-run\] <(\w+)> = sbatch .*?--parsable (.*)", line)
        if m:
            dep = re.search(r"--dependency=afterany:(\S+)", m.group(2))
            subs[m.group(1)] = set(re.findall(r"<(\w+)>", dep.group(1))) if dep else set()
    order = re.findall(r"\[dry-run\] <(\w+)>", r.stderr)
    return r, subs, order


def chain_cases():
    print("run_precompute.sh --dry-run:")
    with tempfile.TemporaryDirectory(prefix="test_precompute_order_") as d:
        r, s, order = dry_run(d, "--warm-shards", "4")
        check(r.returncode == 0, f"exits 0 ({r.returncode}){'' if r.returncode == 0 else r.stderr[-400:]}")
        check(s.get("explore") == {"tx", "runs"}, f"explore afterany on tx and runs: {s.get('explore')}")
        check(order.index("tx") < order.index("explore") and order.index("runs") < order.index("explore"),
              f"tx and runs are submitted first: {order}")
        check(s.get("explore_panel") == {"explore"}, f"explore_panel afterany on explore: {s.get('explore_panel')}")
        check({"array0", "tx", "runs", "explore_panel"} <= s.get("warm", set()),
              f"warm on the grid, tx, runs, explore_panel: {s.get('warm')}")
        check({"warm", "tx", "runs", "fig1_model"} <= s.get("pack", set()),
              f"pack on warm, tx, runs, fig1_model: {s.get('pack')}")
        check(not s.get("tx") and not s.get("runs") and not s.get("fig1_model") and not s.get("array0"),
              "the grid, tx, runs and fig1_model start at once")
        jobs = [l for l in r.stdout.splitlines() if re.match(r"^  (array|tx|explore|runs|warm|fig1_model|pack) ", l)]
        names = {l.split()[0] for l in jobs}
        check(names == {"array", "tx", "runs", "explore", "warm", "fig1_model", "pack"}, f"job lines: {sorted(names)}")
        check(all(re.fullmatch(r"\s*\w+\s+(<\w+>(\s*/\s*<\w+>)?)\s*", l.split("(")[0]) for l in jobs),
              "only job ids before '(' (scripts/launchers/stage2_check.sh reads them there)")
        r, s, _ = dry_run(d, "--warm-shards", "0")
        pack = s.get("pack", set())
        check({"array0", "tx", "runs", "explore_panel", "fig1_model"} <= pack,
              f"--warm-shards 0: pack waits on the grid, tx, runs, explore_panel, fig1_model: {pack}")
        check(not os.path.exists(os.path.join(d, "store")), "a dry run writes nothing")


def _rewrite(store, n, atomic):
    big = [{"seed": f"seed_{i:04d}", "scenario": "control", "pad": "x" * 200} for i in range(4000)]
    for _ in range(n):
        for f, obj in ((os.path.join(store, "runs", "index.json"), {"seeds": big}),
                       (os.path.join(store, "tx", "tx_control.json"), {"runs": big}),
                       (os.path.join(store, "tx", "index.json"), {"failed": []})):
            if atomic:
                dump_atomic(obj, f)
            else:
                with open(f, "w") as fh:
                    json.dump(obj, fh)


def _race(store, atomic, n=40):
    import explore
    _rewrite(store, 1, True)
    w = mp.get_context("fork").Process(target=_rewrite, args=(store, n, atomic))
    w.start()
    reads = errs = 0
    while w.is_alive():
        try:
            explore._store_seeds(store, "control")
        except json.JSONDecodeError:
            errs += 1
        reads += 1
    w.join()
    return reads, errs


def atomic_cases():
    print("prep/atomic_json.dump_atomic:")
    with tempfile.TemporaryDirectory(prefix="test_precompute_order_") as d:
        f = os.path.join(d, "test_target.json")
        dump_atomic({"old": 1}, f)
        bad = {"a": list(range(50000)), "z": object()}
        try:
            dump_atomic(bad, f)
            raised = False
        except TypeError:
            raised = True
        check(raised, "a failed dump raises")
        check(sf.load(f) == {"old": 1}, "and the target keeps its old content")
        check(os.listdir(d) == ["test_target.json"], f"and no .tmp is left: {os.listdir(d)}")
        g = os.path.join(d, "test_plain.json")
        with open(g, "w") as fh:
            json.dump({"old": 1}, fh)
        try:
            with open(g, "w") as fh:
                json.dump(bad, fh)
        except TypeError:
            pass
        try:
            json.load(open(g))
            partial = False
        except json.JSONDecodeError:
            partial = True
        check(partial, "control: the same failure through open(..., 'w') leaves a partial target")

        dump_atomic({"x": [1, 2]}, f, indent=1)
        check(sf.read(f).decode() == json.dumps({"x": [1, 2]}, indent=1), "json.dump's keywords pass through")

        for sub in ("runs", "tx"):
            os.makedirs(os.path.join(d, "store", sub))
        reads, errs = _race(os.path.join(d, "store"), True)
        check(reads > 0 and errs == 0, f"explore._store_seeds during dump_atomic rewrites: {errs} errors in {reads} reads")
        reads, errs = _race(os.path.join(d, "store"), False)
        print(f"  (control, open(..., 'w') rewrites: {errs} errors in {reads} reads)")

    for name in ("export_transmissions.py", "export_clade_explorer.py"):
        tree = ast.parse(open(os.path.join(HERE, name)).read())
        writes = [n.lineno for n in ast.walk(tree) if isinstance(n, ast.Call)
                  and getattr(n.func, "id", None) == "open"
                  and any(isinstance(a, ast.Constant) and "w" in str(a.value) for a in n.args[1:])]
        dumps = [n.lineno for n in ast.walk(tree) if isinstance(n, ast.Call) and getattr(n.func, "id", None) == "dump_atomic"]
        check(not writes and dumps, f"{name}: no open(..., 'w'), {len(dumps)} dump_atomic")


def main():
    chain_cases()
    atomic_cases()
    print(f"{ok} ok, {fail} failed")
    return 1 if fail else 0


if __name__ == "__main__":
    sys.exit(main())
