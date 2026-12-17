#!/usr/bin/env python3
"""The warm plan covers what the suite asks and no store held before v2.7.27:
p3b (the Paper tool's Figure 3 breakouts), clade_counts (the Clustering
overview), and what S7/S8 ask. Each is answered under records.cached_only()
after the warm. On a scratch copy of the
refactoring fixture (test_warm_plan_scratch); the fixture store is never written to.

  fixture   the fixture's warm (warm_panels, as make_test_refactor_fixture runs it)
            holds every p3b and clade_counts job of the plan: --missing plans none;
            the Paper tool's p3b, every build's, and clade_counts at every
            scenario and (k, m_T) of the plan answer from disk
  S7/S8     the outbreak grids at the page's rules and at each server-side level
            and the every-scenario outbreaks, from disk at the operating point; the
            k and m_T walks' grids after warm_figure5 on their --pairs all panels
            (the fixture was warmed at --pairs op), and no outbreaks off the
            operating point (v2.7.29 dropped them: no page asks)

    systemd-run --user --scope -q -p MemoryMax=2G python -I figures_data_processing/test_warm_plan.py [--keep]
"""
import argparse, os, shutil, sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path[:0] = [HERE, ROOT]
os.chdir(ROOT)
os.environ.setdefault("SIMPLICITY_SMOKE", "1")
import test_fixture_answers as tfa
os.environ.setdefault("SIMPLICITY_EXPERIMENT_SETTINGS", tfa.SETTINGS)
import compute, explore, outbreaks, clades, panels, records, sweep, warm_explore, warm_panels   # noqa: E401

SCRATCH = os.path.join(tfa.FIXTURE, "test_warm_plan_scratch")
# the query S7/S8 send at the detection tabs' defaults (SIMPLICITY-suite tools/studio/web/tab_sa.js)
Q = dict(x.split("=") for x in (
    "k=7&mt=0.01&burnin=1&mf=0&kernel=box&space=lin&win=15&prom=0.1&promref=peak&prom_abs=0&sep=0&nmin=5&"
    "width=0&cens=1&start=trough&trough=0.0001&frac=0.1&lo=0.1&anchor=emergence&gate=start&dip=low&seeds=2").split("&"))
PAPER_3B = dict(n="3b", k="7", mt="0.01", win="15", prom="0.1", lo="0.1", hi="0.9", burnin="1", mf="0")
ok = fail = 0


def check(cond, what):
    global ok, fail
    ok, fail = ok + bool(cond), fail + (not cond)
    print(f"  {'ok  ' if cond else 'FAIL'} {what}", flush=True)


def cached(fn, *a):
    """fn(*a) under cached_only: True when answered, False on NotCached."""
    try:
        with records.cached_only():
            fn(*a)
        return True
    except records.NotCached:
        return False


def fixture_part(store):
    print("fixture")
    ps, jobs = warm_panels.plan(store, ["p3b", "clade_counts"])
    n3b, ncc = sum(k == "p3b" for k, _ in jobs), sum(k == "clade_counts" for k, _ in jobs)
    pairs = warm_panels.count_pairs(ps)
    check(n3b == len(ps) and ncc == len(pairs) * 5 and (7, 0.01) in pairs,
          f"plan: {n3b} p3b (one a build), {ncc} clade_counts ({len(pairs)} (k, m_T) pairs x 5 scenarios)")
    check(warm_panels.plan(store, ["p3b", "clade_counts"], missing=True)[1] == [],
          "--missing: the fixture's warm left none absent")
    check(cached(panels.panel, store, dict(PAPER_3B)), "the Paper tool's p3b at the build defaults, from disk")
    got = [cached(panels.panel, store, q) for k, q in jobs if k == "p3b"]
    check(all(got), f"p3b at every build: {sum(got)}/{len(got)} from disk")
    got = [cached(clades.clade_counts, store, q) for k, q in jobs if k == "clade_counts"]
    check(all(got), f"clade_counts at every scenario and pair: {sum(got)}/{len(got)} from disk")
    check(not cached(clades.clade_counts, store, dict(scenario="SOT", k="3", mt="0.01")),
          "and the check can fail: clade_counts at k = 3, off the plan, is not on disk")


def sa_part(store):
    """What S7/S8 ask at Q (seeds 2: the fixture was warmed at 2): from disk on the fixture at the operating
    point; the k and m_T walks after warm_figure5 on their --pairs all panels."""
    print("S7/S8")
    lv = warm_explore.sa_levels()
    walk = [dict(Q, **{p: str(v)}) for name, p in warm_explore.SA_SERVER.items()
            for v in lv[name]] + [dict(Q)]
    got = [cached(outbreaks.outbreak_grid, store, q) for q in walk]
    check(all(got), f"outbreak_grid at the page's rules and each N, window, prominence level: {sum(got)}/{len(got)}")
    check(cached(outbreaks.outbreaks, store, dict(Q, brkF="0.05", brkH="60", sdPick="first")),
          "outbreaks, every scenario, brkF 0.05, brkH 60, pick first: from disk")
    pairs = warm_explore.grid_pairs()
    clust = [(k, m) for k, m in pairs if (k == 7) != (m == 0.01)]
    key = lambda q: tuple(sorted(explore.read_params(q).items()))
    want = {key(dict(warm_explore.FIG5_Q, k=str(k), mt=str(m))) for k, m in clust}
    qs = [q for q in warm_explore.panels_to_warm(pairs, 7, 0.01) if key(q) in want]
    check(len(qs) == len(clust) == len(sweep.K) - 1 + len(compute.MT_GRID) - 1,
          f"{len(qs)} panels of the k and m_T walks, each one of panels_to_warm at --pairs all")
    page = [dict(Q, k=str(k), mt=str(m)) for k, m in clust]
    check(not any(cached(outbreaks.outbreak_grid, store, q) for q in page), "before: none of their grids on disk")
    bad = []
    warm_explore.warm_figure5(store, [dict(q) for q in qs], 7, 0.01, 2, bad)
    check(not bad, f"warm_figure5 on them: {bad[:2] or 'no failure'}")
    got = [cached(outbreaks.outbreak_grid, store, q) for q in page]
    check(all(got), f"after: their outbreak grids, as tab_sa.js asks: {sum(got)}/{len(got)} from disk")
    check(not any(cached(outbreaks.outbreaks, store, q) for q in page),
          "and no every-scenario outbreaks off the operating point (no page asks it)")

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--keep", action="store_true")
    a = ap.parse_args()
    if not os.path.isdir(tfa.STORE_ROOT):
        sys.exit(f"no fixture store at {tfa.STORE_ROOT}")
    try:
        store = tfa.scratch_copy(os.path.join(SCRATCH, "test_store"), memos=True)
        fixture_part(store)
        sa_part(store)
    finally:
        if not a.keep:
            shutil.rmtree(SCRATCH, ignore_errors=True)
    print(f"{ok} ok, {fail} failed")
    return 1 if fail else 0


if __name__ == "__main__":
    sys.exit(main())
