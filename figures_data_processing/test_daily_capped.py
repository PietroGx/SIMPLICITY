#!/usr/bin/env python3
"""`capped`, the derived value saying how many simulations behind an answer have
a capped daily record (compute.run_daily keeps at most MAX_DAILY_CLADES clades).

The fixture never reaches 200 clades, so the cap is forced here: in this process
compute.run_daily is called with a lower max_clades, N, chosen from the
fixture's own daily records at (k 7, m_T 0.01) so that some simulations reach
it and some do not. No production code path or key changes; the records go to a
scratch copy (test_daily_capped_scratch), the fixture store is never written to.

  forced    the daily records written hold capped exactly where the fixture's
            n_kept >= N; one capped simulation's record also has phi None (the
            fixture has one more without a burn-in day). explore_panel counts
            every simulation it lists, outbreaks (every scenario, each one, each
            simulation) and outbreak_grid only those they count (n_runs, counts),
            in capped = {n_simulations, of_simulations, max_clades, by_scenario},
            null where none is capped; max_clades is the records' own cap N; a
            daily record absent counts in of_simulations, not as capped, with one
            stderr line; with no list of simulations explore.capped is null; no
            saved record holds it
  warm logs warm_explore and warm_panels print one WARNING line with the count
            per scenario
  uncapped  on the fixture as it is, capped is null
  time      the extra time of capped per answer, cold and held

    systemd-run --user --scope -q -p MemoryMax=2G python -I figures_data_processing/test_daily_capped.py [--keep]
"""
import argparse, contextlib, io, json, os, shutil, sys, time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path[:0] = [HERE, ROOT]
os.chdir(ROOT)
os.environ.setdefault("SIMPLICITY_SMOKE", "1")
import test_fixture_answers as tfa
os.environ.setdefault("SIMPLICITY_EXPERIMENT_SETTINGS", tfa.SETTINGS)
import compute, explore, outbreaks, panels, procpool, records, views, warm_explore, warm_panels, _scenarios  # noqa: E401
from experiment import Experiment

SCRATCH = os.path.join(tfa.FIXTURE, "test_daily_capped_scratch")
K, MT = 7, 0.01
ok = fail = 0


def check(cond, what):
    global ok, fail
    ok, fail = ok + bool(cond), fail + (not cond)
    print(f"  {'ok  ' if cond else 'FAIL'} {what}", flush=True)


def daily(store, sc, seed):
    exp = Experiment.of(store)
    return records.load(store, "daily", records.key_of(exp, "daily", [K, sc, seed, MT])[0])


@contextlib.contextmanager
def stubbed(mod, **kw):
    real = {k: getattr(mod, k) for k in kw}
    for k, v in kw.items():
        setattr(mod, k, v)
    try:
        yield
    finally:
        for k, v in real.items():
            setattr(mod, k, v)


def forced(store, names, n_kept, N, nophi):
    print(f"forced: max_clades {N}, phi None in {nophi[0]}/{nophi[1]}'s daily record")
    want = {sc: [N if n_kept[sc, s] >= N else 0 for s in names[sc]] for sc in names}
    ans = explore.explore_panel(store, dict(tfa.FIG5))
    got = {sc: [daily(store, sc, s) for s in names[sc]] for sc in names}
    used = {sc: [w for d, w in zip(got[sc], want[sc]) if d["phi"] is not None] for sc in names}
    allc, usedc = views.capped(want), views.capped(used)
    print(f"       no burn-in day (phi None): {[(sc, s) for sc in names for s, d in zip(names[sc], got[sc]) if d['phi'] is None]}")
    check(all(d["capped"] == bool(w) and (not w or d["n_kept"] == N) for sc in names
              for d, w in zip(got[sc], want[sc])),
          f"the daily records hold capped where the fixture's n_kept >= {N}: "
          f"{sum(bool(w) for v in want.values() for w in v)} of {sum(map(len, want.values()))}")
    check(usedc and 0 < usedc["n_simulations"] < allc["n_simulations"] and usedc["n_simulations"] < usedc["of_simulations"],
          f"some capped, some not; the one without phi capped: {allc} / {usedc}")
    n_ep = sum(len(v["runs"]) for v in ans["scenarios"].values())
    check(ans["capped"] == allc and allc["of_simulations"] == n_ep,
          f"explore_panel: {ans['capped']}, of_simulations = its {n_ep} runs (the one without phi included)")
    ob, gr = outbreaks.outbreaks(store, dict(tfa.PAGE)), outbreaks.outbreak_grid(store, dict(tfa.PAGE))
    n_ob = sum(v["n_runs"] for v in ob["scenarios"].values())
    cell = gr["cells"][outbreaks.cell_key(0.05, 60, "first", "start")]
    n_gr = sum(len(v["counts"]) for v in cell["scenarios"].values())
    check(ob["capped"] == usedc and usedc["of_simulations"] == n_ob < n_ep,
          f"outbreaks, every scenario: of_simulations {usedc['of_simulations']} = its n_runs, the one without phi left out")
    check(gr["capped"] == usedc and n_gr == n_ob, f"outbreak_grid: the same, = its counts ({n_gr})")
    check(allc["max_clades"] == N != compute.MAX_DAILY_CLADES,
          f"max_clades {allc['max_clades']}: the records' own cap, not MAX_DAILY_CLADES {compute.MAX_DAILY_CLADES}")
    per = [(outbreaks.outbreaks(store, dict(tfa.PAGE, scenario=sc))["capped"], views.capped({sc: used[sc]}))
           for sc in names]
    check(all(a == b for a, b in per), f"outbreaks per scenario: {[a and a['n_simulations'] for a, _ in per]}")
    one = [(outbreaks.outbreaks(store, dict(tfa.PAGE, scenario=sc, seed=str(i)))["capped"],
            w and d["phi"] is not None) for sc in names for i, (d, w) in enumerate(zip(got[sc], want[sc]))]
    check(all((a is None) == (not w) and (a is None or (a["n_simulations"], a["of_simulations"]) == (1, 1))
              for a, w in one), "outbreaks per simulation: {1 of 1} or null, as its own record; null without phi")
    exp = Experiment.of(store)
    saved = [records.load(store, kind, records.key_of(exp if kind == "explore_panel" else store, kind, parts)[0])
             for kind, parts in (
        ("explore_panel", explore._panel_parts(tfa.FIG5)[1]),
        ("outbreaks", [outbreaks._rules(outbreaks.read_rules(tfa.PAGE))]),
        ("outbreak_grid", [outbreaks._rules(outbreaks.read_rules(tfa.PAGE, grid=True))]))]
    check(not any("capped" in json.dumps(d) for d in saved), "no saved record of the three holds capped")
    sc, s = next((sc, s) for sc in names for s, w in zip(names[sc], want[sc]) if w)
    f = records.path(store, "daily", records.key_of(exp, "daily", [K, sc, s, MT])[0])
    os.rename(f, f + ".test_aside")
    explore._CAPPED.clear()
    err = io.StringIO()
    try:
        with contextlib.redirect_stderr(err):
            c = explore.explore_panel(store, dict(tfa.FIG5))["capped"]
            explore.explore_panel(store, dict(tfa.FIG5))
    finally:
        os.rename(f + ".test_aside", f)
        explore._CAPPED.clear()
    check(c == dict(allc, n_simulations=allc["n_simulations"] - 1, by_scenario={
        x: n - (x == sc) for x, n in allc["by_scenario"].items() if n - (x == sc)})
          and err.getvalue().count("have no daily record") == 1,
          f"a capped simulation's daily record absent (in-process: the answer's key is held): "
          f"of_simulations kept, not counted capped, one stderr line: {err.getvalue().strip()[:90]}")
    with stubbed(explore, _seed_names=lambda e, sc: (_ for _ in ()).throw(FileNotFoundError(sc))):
        check(explore.capped(store, explore.read_params(tfa.FIG5), seeds=50) is None,
              "no list of simulations in the store: explore.capped (outbreak_grid's) is null, no raise")
    return want


def warm_logs(store, want, N):
    print("warm logs")
    counts = {sc: sum(bool(w) for w in v) for sc, v in want.items() if any(v)}
    inline = lambda fn, jobs, procs, initializer=None, initargs=(), on_shrink=None: (
        (initializer(*initargs) if initializer else None) or ((j, fn(j), None) for j in jobs))
    argv, out = sys.argv, io.StringIO()
    sys.argv = ["warm_explore.py", "--store", store, "--stamp", tfa.STAMP, "--exp-name", tfa.EXP_NAME,
                "--k", str(K), "--mt", str(MT), "--procs", "1", "--no-panel"]
    try:
        with stubbed(procpool, run=inline), stubbed(_scenarios, resolve_stamp=lambda s, n: s), \
                contextlib.redirect_stdout(out):
            rc = warm_explore.main()
    finally:
        sys.argv = argv
    lines = [l for l in out.getvalue().splitlines() if "WARNING" in l]
    check(rc == 0 and lines == [f"[warm_explore] WARNING {warm_explore.capped_line(counts, N)}"],
          f"warm_explore: {lines}")
    jobs = [j for j in warm_panels.plan(store, ["daily"])[1] if j[1]["k"] == str(K) and float(j[1]["mt"]) == MT]
    out = io.StringIO()
    sys.argv = ["warm_panels.py", "--store", store, "--stamp", tfa.STAMP, "--exp-name", tfa.EXP_NAME,
                "--what", "daily", "--procs", "1"]
    try:
        with stubbed(procpool, run=inline), stubbed(warm_panels, plan=lambda *a, **k: ([], jobs)), \
                contextlib.redirect_stdout(out):
            rc = warm_panels.main()
    finally:
        sys.argv = argv
    lines = [l for l in out.getvalue().splitlines() if "WARNING" in l]
    check(rc == 0 and len(jobs) == 10 and lines == [f"[warm] WARNING {warm_explore.capped_line(counts, N)}"],
          f"warm_panels, {len(jobs)} daily jobs: {lines}")


def timing(store):
    print("time")
    r = explore.read_params(tfa.FIG5)
    explore._CAPPED.clear()
    t0 = time.perf_counter()
    explore.capped(store, r, seeds=50)
    cold = time.perf_counter() - t0
    t0 = time.perf_counter()
    explore.capped(store, r, seeds=50)
    held = time.perf_counter() - t0
    print(f"       capped over the fixture's 10 simulations: {cold * 1e3:.1f} ms cold, {held * 1e3:.1f} ms held")
    rng = np.random.default_rng(20261217)
    big = dict(t=[round(0.5 * i, 2) for i in range(2000)], phi=100.0, end=999.5, n_tx_run=10000, n_groups=900,
               n_kept=200, capped=True, clades=[dict(c=i, name=f"test_{i}", ndef=3, ntx=10, founding=False, root=i,
                                                     y=[float(v) for v in rng.random(2000) * 1e-2], tem=1.0,
                                                     trunc=False) for i in range(200)])
    k = records.key("daily", "test_1", ["test_big"], {})
    f = records.save(store, "daily", k, big, "test_1")
    t0 = time.perf_counter()
    n = explore._peek_capped(f)
    peek = time.perf_counter() - t0
    t0 = time.perf_counter()
    records.load(store, "daily", k)
    full = time.perf_counter() - t0
    check(n == (200, 100.0), f"a 200-clade x 2,000-day daily record ({os.path.getsize(f) / 1e6:.1f} MB on disk): "
                    f"capped read in {peek * 1e3:.1f} ms, the whole record in {full * 1e3:.0f} ms")
    os.remove(f)
    check(cold < 0.3, f"cold, 10 simulations: {cold:.3f} s < 0.3 s")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--keep", action="store_true")
    a = ap.parse_args()
    if not os.path.isdir(tfa.STORE_ROOT):
        sys.exit(f"no fixture store at {tfa.STORE_ROOT}")
    fx = os.path.join(tfa.STORE_ROOT, "exploration")
    exp = Experiment.of(fx)
    names = {sc: explore._seed_names(exp, sc)[:50] for sc in compute.SCEN_ORDER}
    n_kept = {(sc, s): daily(fx, sc, s)["n_kept"] for sc in names for s in names[sc]}
    check(not any(daily(fx, sc, s)["capped"] for sc, s in n_kept), f"the fixture: no daily record capped, n_kept "
                                                                    f"{sorted(n_kept.values())}")
    v = sorted(n_kept.values())
    N = v[len(v) // 2]
    if N == v[0]:
        N = next(x for x in v if x > N)
    try:
        warm = tfa.scratch_copy(os.path.join(SCRATCH, "test_warm"), memos=True)
        print("uncapped")
        check(explore.explore_panel(warm, dict(tfa.FIG5))["capped"] is None
              and outbreaks.outbreaks(warm, dict(tfa.PAGE))["capped"] is None
              and outbreaks.outbreak_grid(warm, dict(tfa.PAGE))["capped"] is None,
              "explore_panel, outbreaks and outbreak_grid on the fixture: capped null")
        timing(warm)
        bare = tfa.scratch_copy(os.path.join(SCRATCH, "test_bare"), memos=False)
        nophi = next((sc, s) for sc in names for s in names[sc] if n_kept[sc, s] >= N)
        ssod0 = compute.ssod_for(nophi[0], nophi[1], tfa.STAMP, tfa.EXP_NAME)
        real = compute.run_daily

        def run_daily(ssod, p, mt=None):
            res, err = real(ssod, p, mt, max_clades=N)
            return (dict(res, phi=None) if res and ssod == ssod0 else res), err
        with stubbed(compute, run_daily=run_daily):
            want = forced(bare, names, n_kept, N, nophi)
            warm_logs(bare, want, N)
    finally:
        if not a.keep:
            shutil.rmtree(SCRATCH, ignore_errors=True)
    print(f"{ok} ok, {fail} failed")
    return 1 if fail else 0


if __name__ == "__main__":
    sys.exit(main())
