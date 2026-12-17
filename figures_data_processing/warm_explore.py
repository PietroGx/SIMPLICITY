#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Precompute what the Sweep tab's exploration and Figure 5's live panel read,
so a slider answers in seconds instead of re-clustering 250 runs.

The clustering is the only expensive step, and it depends on k and m_T alone.
Per run this saves two records (records.py):

    daily    the run's per-clade daily record (panels._daily_series)
    anchors  both hidden-time anchors and each clade's long-born definer count
             (explore.run_meta, <store>/cache/_explore/)

about 4 s a run cold, 2 of them each. At the operating point each run's
clades (clades.run_clades, the Clustering tab's /api/run_clades) are warmed
too. Then the Figure 5 panel at Figure 5's
own rules is warmed, so the tab opens on a cached answer. Detection itself is
not precomputed: it costs milliseconds and its rules are what you explore.

    python -I figures_data_processing/warm_explore.py --stamp 2 --procs 3
    python -I figures_data_processing/warm_explore.py --stamp 2 --k 7 --mt 0.01 --shard 3/8

k and m_T default to the studio's operating point (SIMPLICITY-suite tools/studio/web/settings.js).
--pairs all does every (k, m_T) of the build grid instead, which S2 (the
clustering sensitivity tab) measures Figure 5 at: 18 pairs, 18 times the work.
After the runs, the Figure 5 panel is warmed under the default rules and under
every saved set (detection_presets.json): at each pair, and at the set's own
(k, m_T) once per server-side level of S3 (sa_levels.json: smoothing window,
prominence, ceiling f); S3's other rules are applied in the browser. Each panel's
outbreak grid (outbreaks.outbreak_grid: every F x H x pick) is warmed with it.
After the default panel, its outbreaks (outbreaks.outbreaks) as the detection
pages ask at their defaults: every scenario, each one, each run. And at each
other m_T of the pairs at the operating k, the every-scenario answer
at the default rules: the m_T row of S7/S8 (mt_row_queries).

--shard I/N takes every N-th job from I; figures_data_processing/slurm_explore.sh runs the
shards as an array, then one --panel-only task for the panels, and
run_precompute.sh submits both with the grid. That task first reads every run
back on --procs (seconds a run when the shards saved it), so a run a shard lost
is computed in parallel rather than serially inside a panel. A memo that cannot
be written (disk full) is a failed run, and the script exits 1.
"""
import json
import argparse
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path[:0] = [HERE, ROOT]          # this checkout's simplicity/, not the installed one
os.chdir(ROOT)

import compute                                                    # noqa: E402
import panels                                                     # noqa: E402
import sweep                                                      # noqa: E402
import explore                                                    # noqa: E402
import procpool                                                   # noqa: E402
import records                                                    # noqa: E402
import outbreaks                                                  # noqa: E402
import clades                                                     # noqa: E402
from experiment import Experiment                                 # noqa: E402

FIG5_Q = dict(  # the detection tabs' defaults, which Figure 5 measures with
    k=None, mt=None, win="15", prom="0.1", lo="0.1", burnin="1",
              kernel="box", space="lin", prom_abs="0", sep="0", width="0", cens="1",
              start="trough", trough=str(explore.FIG5["trough"]), anchor="emergence",
              gate="start", dip="low")
# S7/S8's levels whose answer is a different /api/explore_panel request, and the
# query parameter each one sets (SIMPLICITY-suite tools/studio/web/episodes.js exploreQuery)
SA_SERVER = {"sdWin": "win", "sdProm": "prom", "brkN": "nmin"}
# The saved rule sets (the studio server writes them, its web/presets.js loads them;
# both in SIMPLICITY-suite tools/studio), and
# what its web/episodes.js exploreQuery sends for each of their keys. brkF, brkH,
# sdPick and originRule act in the browser: they ask nothing new of the server.
PRESETS = os.path.join(HERE, "detection_presets.json")
PRESET_LEGACY = {"sdPromRef": "clade"}      # the studio's presets.js: a set saved before the key existed
PRESET_Q = {"k": "k", "mt": "mt", "burnin": "burnin", "sdKernel": "kernel", "sdWin": "win",
            "sdProm": "prom", "sdPromRef": "promref", "sdWidth": "width", "sdCens": "cens",
            "sdStart": "start", "sdTrough": "trough", "sdFrac": "frac", "sdGate": "gate",
            "brkN": "nmin"}


def sa_levels():
    with open(os.path.join(HERE, "sa_levels.json")) as fh:
        return json.load(fh)["outbreak"]


def grid_pairs():
    return [(k, float(m)) for k in sweep.K for m in sweep.MT]


def preset_query(p):
    """The /api/explore_panel query the page sends with a saved set loaded:
    exploreQuery over the defaults, the set's keys in place of theirs."""
    q = dict(FIG5_Q)
    for key, v in dict(PRESET_LEGACY, **p).items():
        if key in PRESET_Q:
            q[PRESET_Q[key]] = ("1" if v else "0") if key in ("burnin", "sdCens") else str(v)
    return q


def rule_sets(path=PRESETS):
    """(name, query) for the default rules and every saved set."""
    try:
        with open(path) as fh:
            saved = json.load(fh)
    except (OSError, ValueError):
        saved = {}
    return [("defaults", dict(FIG5_Q))] + [(n, preset_query(p)) for n, p in sorted(saved.items())
                                           if isinstance(p, dict)]


def panels_to_warm(pairs, k0, mt0, sets=None):
    """Every Figure 5 panel query Figure 5 and the sensitivity tabs ask for,
    under the default rules and under every saved set: each pair at the set's
    rules (Figure 5, S2), then S3's server-side levels around the set's own
    (k, m_T), the operating point when the set names none."""
    qs = []
    for _, base in (sets if sets is not None else rule_sets()):
        k1 = base["k"] if base.get("k") is not None else str(k0)
        mt1 = base["mt"] if base.get("mt") is not None else str(mt0)
        qs += [dict(base, k=k1, mt=mt1)] + [dict(base, k=str(k), mt=str(mt)) for k, mt in pairs]
        for name, param in SA_SERVER.items():
            qs += [dict(base, k=k1, mt=mt1, **{param: str(v)}) for v in sa_levels()[name]]
    seen, out = set(), []
    for q in qs:
        key = json.dumps(explore.read_params(q), sort_keys=True)
        if key not in seen:
            seen.add(key)
            out.append(q)
    return out


def capped_line(capped, at):
    """The warning for {scenario: daily records capped}, capped at `at` clades
    (compute.MAX_DAILY_CLADES in production), per scenario in SCEN_ORDER."""
    return (f"{sum(capped.values())} daily record(s) capped at {at} clades, the largest kept: "
            + ", ".join(f"{sc} {capped[sc]}" for sc in panels.SCEN_ORDER if capped.get(sc)))


def mt_row_queries(pairs, k0, mt0):
    """The default-rule panels of the m_T row of S7/S8: at k0, each m_T of
    `pairs` other than mt0. Each is also a panel of panels_to_warm(pairs, ...);
    the every-scenario outbreaks answer is warmed after it."""
    return [dict(FIG5_Q, k=str(k), mt=str(mt)) for k, mt in pairs if k == k0 and float(mt) != float(mt0)]


def _fails():
    """How many saves failed so far: records' and panels.write_memo's."""
    return len(records.WRITE_FAILS) + len(panels.WRITE_FAILS)


def _unsaved(n0):
    """None, or the saves that failed since _fails() was n0: computed but not
    saved is a failure, or a full disk passes as a finished warm and the panel
    job re-clusters every lost run (BIG #20261204-2137)."""
    new = (records.WRITE_FAILS + panels.WRITE_FAILS)[-(_fails() - n0):] if _fails() > n0 else []
    return f"{len(new)} memo write(s) failed: {new[0]}" if new else None


def run_clades_query(store, scen, seed, k, mt):
    """The /api/run_clades request for run `seed` (a name) at (k, mt): its
    index in /api/runs order. None when runs/ does not hold it."""
    try:
        names = [r["seed"] for r in panels.run_index(store)["scenarios"].get(scen) or []]
    except FileNotFoundError:
        return None
    return dict(scenario=scen, seed=str(names.index(seed)), k=str(k), mt=str(mt)) if seed in names else None


def outbreak_queries(base, scenarios, seeds):
    """The /api/outbreaks requests the detection pages make at the rules of
    `base`: every scenario (S9), each one (overview), each run (detection
    tabs). `scenarios`: explore_panel's answer for `base`."""
    sc = [s for s in panels.SCEN_ORDER if s in scenarios]
    q = dict(base, seeds=str(seeds))
    return [q] + [dict(q, scenario=s) for s in sc] + \
        [dict(q, scenario=s, seed=str(i)) for s in sc for i in range(min(len(scenarios[s].get("runs", [])), seeds))]


def _one(job):
    exp, scen, seed, k, mt, *op = job
    store = exp.store
    t0, n0 = time.time(), _fails()
    try:
        explore.pool(exp, scen, seed, k, mt)
        explore._POOL.clear(), explore._META.clear()      # the memos on disk are the product
        q = run_clades_query(store, scen, seed, k, mt) if op and op[0] else None
        if q:
            clades.run_clades(store, q)
        return scen, seed, round(time.time() - t0, 1), _unsaved(n0), explore.daily_capped(exp, scen, seed, k, mt)
    except Exception as exc:                                     # noqa: BLE001
        return scen, seed, round(time.time() - t0, 1), f"{type(exc).__name__}: {exc}", None


def warm_figure5(store, qs, k0, mt0, row, seeds, bad):
    """Each panel of `qs` and its outbreak grid; after the default panel at
    (k0, mt0) its outbreaks (outbreak_queries), after a panel of `row`
    (mt_row_queries) its every-scenario outbreaks. A failure is appended to `bad`."""
    base = dict(FIG5_Q, k=str(k0), mt=str(mt0))
    row = {json.dumps(explore.read_params(x), sort_keys=True) for x in row}
    for i, q in enumerate(qs, 1):
        t1, n0 = time.time(), _fails()
        try:
            ans = explore.explore_panel(store, dict(q, seeds=str(seeds)))
            outbreaks.outbreak_grid(store, dict(q, seeds=str(seeds)))
            if explore.read_params(q) == explore.read_params(base):
                oq, t2 = outbreak_queries(base, ans["scenarios"], seeds), time.time()
                for x in oq:
                    outbreaks.outbreaks(store, x)
                print(f"[warm_explore] outbreaks at the default rules: {len(oq)} answers "
                      f"in {time.time() - t2:.1f} s", flush=True)
            elif json.dumps(explore.read_params(q), sort_keys=True) in row:
                outbreaks.outbreaks(store, dict(q, seeds=str(seeds)))
            err = _unsaved(n0)
            if err:
                bad.append(f"panel k={q['k']} m_T={q['mt']}: {err}")
                err = f"  FAILED {err}"
            else:
                err = ""
        except Exception as exc:                             # noqa: BLE001
            err = f"  FAILED {type(exc).__name__}: {exc}"
            bad.append(f"panel k={q['k']} m_T={q['mt']}: {exc}")
        print(f"[warm_explore] Figure 5 panel {i}/{len(qs)} k={q['k']} m_T={q['mt']} "
              f"win={q['win']} prom={q['prom']} N={q.get('nmin', 'default')}: "
              f"{time.time() - t1:.1f} s{err}", flush=True)


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--stamp", default="latest")
    ap.add_argument("--exp-name", default=compute.EXP_NAME)
    ap.add_argument("--store", default=None, help="default: the experiment's own store")
    ap.add_argument("--k", type=int, default=7)
    ap.add_argument("--mt", type=float, default=0.01)
    ap.add_argument("--seeds", type=int, default=50)
    ap.add_argument("--procs", type=int, default=3)
    ap.add_argument("--shard", default="0/1")
    ap.add_argument("--pairs", choices=("op", "all"), default="op",
                    help="op: --k and --mt only; all: every (k, m_T) of the build grid")
    ap.add_argument("--no-panel", action="store_true",
                    help="skip warming the Figure 5 panels")
    ap.add_argument("--panel-only", action="store_true",
                    help="the Figure 5 panels, after the shards warmed the runs: their memos "
                         "are read back on --procs first, so a run a shard lost is computed "
                         "in parallel, not serially inside a panel")
    a = ap.parse_args()
    from _scenarios import resolve_stamp
    a.stamp = resolve_stamp(a.stamp, a.exp_name)
    store = os.path.expanduser(a.store) if a.store else \
        sweep.store_dir(sweep.DEFAULT_STORE, a.stamp, a.exp_name)
    exp = Experiment(a.exp_name, str(a.stamp), store)
    exp.write()
    si, sn = (int(x) for x in a.shard.split("/"))

    pairs = grid_pairs() if a.pairs == "all" else [(a.k, a.mt)]
    jobs = [] if a.panel_only and sn > 1 else [
        (exp, sc, seed, k, mt, (k, mt) == (a.k, a.mt))
        for k, mt in pairs for sc in compute.SCEN_ORDER
        for seed in explore._seed_names(exp, sc)[:a.seeds]][si::sn]
    print(f"[warm_explore] {a.exp_name} #{a.stamp}  {len(pairs)} (k, m_T) pair(s)  "
          f"{len(jobs)} runs (shard {si}/{sn})  store={store}", flush=True)
    t0, bad = time.time(), []
    shrink = lambda n, left: print(f"[warm_explore] a worker was killed (out of memory?): "
                                   f"{left} unfinished runs again on {n} process(es)", flush=True)
    capped, at = {}, 0
    for i, (job, res, killed) in enumerate(procpool.run(_one, jobs, a.procs, on_shrink=shrink), 1):
        sc, seed, s, err, cap = res or (job[1], job[2], 0, killed, None)
        if cap:
            capped[sc], at = capped.get(sc, 0) + 1, max(at, cap)
        if err:
            bad.append(f"{sc}/{seed}: {err}")
        if err or i % 25 == 0 or i == len(jobs):
            print(f"  {i}/{len(jobs)}  {sc}/{seed}  {s} s{'  ' + err if err else ''}"
                  f"   elapsed {time.time() - t0:.0f} s", flush=True)
    if not a.no_panel and sn == 1 and not bad:
        warm_figure5(store, panels_to_warm(pairs, a.k, a.mt), a.k, a.mt, mt_row_queries(pairs, a.k, a.mt),
                     a.seeds, bad)
    if capped:
        print(f"[warm_explore] WARNING {capped_line(capped, at)}", flush=True)
    unsaved = sum("memo write" in b for b in bad)
    print(f"[warm_explore] {len(jobs) - len(bad)}/{len(jobs)} runs in {time.time() - t0:.0f} s, "
          f"{unsaved} with memo writes failed{'; FAILED: ' + '; '.join(bad[:5]) if bad else ''}",
          flush=True)
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
