#!/usr/bin/env python3
"""The warm plan covers what the suite asks and no store held before v2.7.27:
p3b (the Paper tool's Figure 3 breakouts), clade_counts (the Clustering
overview) and the every-scenario outbreaks of the m_T row of S7/S8. Each is
answered under records.cached_only() after the warm. On a scratch copy of the
refactoring fixture (test_warm_plan_scratch); the fixture store is never written to.

  fixture   the fixture's warm (warm_panels, as make_test_refactor_fixture runs it)
            holds every p3b and clade_counts job of the plan: --missing plans none;
            the Paper tool's p3b, every build's, and clade_counts at every
            scenario and (k, m_T) of the plan answer from disk
  mt row    before warm_explore's Figure 5 phase at --pairs all, the m_T row's
            outbreaks at k = 7 are not on disk; after it (its m_T-row panels only)
            they and their outbreak grids are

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
import compute, explore, outbreaks, clades, panels, records, warm_explore, warm_panels   # noqa: E401

SCRATCH = os.path.join(tfa.FIXTURE, "test_warm_plan_scratch")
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


def mt_row_part(store):
    print("mt row")
    pairs = warm_explore.grid_pairs()
    row = warm_explore.mt_row_queries(pairs, 7, 0.01)
    key = lambda q: tuple(sorted(explore.read_params(q).items()))
    qs = [q for q in warm_explore.panels_to_warm(pairs, 7, 0.01) if key(q) in {key(x) for x in row}]
    others = [m for m in compute.MT_GRID if m != 0.01]
    check(len(row) == len(qs) == len(others), f"{len(row)} m_T-row panels, each one of panels_to_warm at --pairs all")
    page = [dict(tfa.PAGE, mt=str(m)) for m in others]
    check(not any(cached(outbreaks.outbreaks, store, q) for q in page), "before: none of their outbreaks on disk")
    bad = []
    warm_explore.warm_figure5(store, qs, 7, 0.01, row, 50, bad)
    check(not bad, f"warm_figure5 on the m_T-row panels: {bad[:2] or 'no failure'}")
    got = [cached(outbreaks.outbreaks, store, q) for q in page]
    check(all(got), f"after: the page's outbreaks at m_T {others}: {sum(got)}/{len(got)} from disk")
    got = [cached(outbreaks.outbreak_grid, store, q) for q in page]
    check(all(got), f"and their outbreak grids (what tab_sa.js asks for F and H on the grid's lists): {sum(got)}/{len(got)}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--keep", action="store_true")
    a = ap.parse_args()
    if not os.path.isdir(tfa.STORE_ROOT):
        sys.exit(f"no fixture store at {tfa.STORE_ROOT}")
    try:
        store = tfa.scratch_copy(os.path.join(SCRATCH, "test_store"), memos=True)
        fixture_part(store)
        mt_row_part(store)
    finally:
        if not a.keep:
            shutil.rmtree(SCRATCH, ignore_errors=True)
    print(f"{ok} ok, {fail} failed")
    return 1 if fail else 0


if __name__ == "__main__":
    sys.exit(main())
