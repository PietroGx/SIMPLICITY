"""Figure 5's outbreaks and cryptic outbreaks, counted per simulation, with their
bootstrap bands and significance tests, from one /api/explore_panel answer.

Moved from the studio page (SIMPLICITY-suite tools/studio/web: episodes.js
breakoutPick/breakoutOf/sdGateDay, tab_panel3.js p3Breakouts/p3OutbreakOf/
p3Class, tab_sweep.js swScenCounts) and the suite server's count_tests. The
page's outputs are pinned in test_reference_page/ and test_outbreaks.py holds
these functions equal to them; the bands are panels._boot's, not the page's.

The pure core works on explore_panel's `scenarios` dict:
    outbreak_of     one clade's outbreak (breakoutOf)
    clade_record    one clade's record, or None when the "start" gate drops it
    scenario_runs   per kept run: seed, n_outbreaks, n_cryptic, clade records
    summarise       per-run vectors -> mean, sd, median, lo, hi, n
    pooled_medians  the scenario's medians over all its runs' outbreaks
    count_tests     Kruskal-Wallis, pairwise Mann-Whitney, both Holm families:
                    Figure 5's stars use p_holm_all (Holm over ALL scenario
                    pairs, the owner's decision); p_holm_control is the
                    control-only family (the page's pC)
`outbreaks` and `outbreak_grid` wrap it with explore.explore_panel, memoised
on disk through explore._xmemo (see `_key_parts`).
"""
import ast
import inspect
import math

import numpy as np
import scipy
from scipy.stats import kruskal, mannwhitneyu

import codehash as ch
import explore
import panels

BRK_F = [round(i * 0.05, 2) for i in range(19)]
BRK_H = [0, 7, 15, 30, 45, 60, 90, 120, 180, 270, 365]
PICKS = ("first", "largest")
DEFAULTS = dict(F=0.05, H=60, pick="first")          # the studio's settings.js
GROUPS = ("founding", "standard", "mostly_std", "mostly_long", "only_long")
GROUP_RULE = "ndef <= 0 founding; nlong <= 0 standard; nlong >= ndef only_long; 2*nlong > ndef mostly_long; else mostly_std"
MEDIANS = ("hidden", "hidden_intra", "hidden_between", "time_to_peak", "rise", "launch")
ALPHA = 0.05                                          # tab_sweep.js swVerdict
HOLM = ("Figure 5's stars use p_holm_all: Holm over ALL scenario pairs (the owner's decision); "
        "p_holm_control is the control-only family (the page's pC)")
NOTES = dict(
    would_be="a clade without an outbreak: the episode the same pick takes among all its episodes with F "
             "ignored, [a_day, top, amp, days, pre, b_day]; top against F shows how close it came",
    dropped="clades whose outbreak starts on or before gate_day under the start gate: in no count",
    medians="per run, the median over its outbreaks of each field's non-null values; null when none",
    by_group="per group, the mean over kept runs of each run's outbreaks (cryptic outbreaks) in clades of "
             "that group, zeros included; the groups' means sum to the scenario's",
    seed_index="the run's position in explore_panel's runs (explore._seed_names order), skipped runs included",
    verdict="per pair: null without p_holm_all, ns when p_holm_all >= alpha, else hi/lo/eq by mean(a) vs mean(b)",
    holm=HOLM,
    pooled_medians="summary.pooled_medians: per field of medians, {median, n} over every outbreak of every kept "
                   "run of the scenario pooled (not a median of run medians), the same non-null values as "
                   "medians; median null when n is 0",
    episode_list="per clade record, its episodes in time order as parallel arrays: start (a_day, not clamped to "
                 "tem), peak_day (b_day, null if none), top (peak frequency), reaches_f (top >= F, the outbreak "
                 "rule's comparison); picked is the outbreak's index in them, null without an outbreak")


def _num(v):
    return isinstance(v, (int, float)) and not isinstance(v, bool) and math.isfinite(v)


def pick_episode(eps, F, pick):
    """Index of the outbreak episode among those with top >= F: the first in
    list order, or the tallest (the earlier on a tie). None when none reaches F."""
    best = None
    for i, e in enumerate(eps or []):
        if e[1] >= F:
            if pick != "largest":
                return i
            if best is None or e[1] > eps[best][1]:
                best = i
    return best


def would_be(eps, pick):
    i = pick_episode(eps, -math.inf, pick)
    return None if i is None else eps[i]


def gate_day(burnin, gate, phi):
    return phi if burnin and gate == "start" and _num(phi) else None


def outbreak_of(eps, tem, F, H, pick, gate=None, t_cross=None):
    """breakoutOf: the clade's outbreak, or None (nothing reaches F, no anchor,
    or it starts on or before the gate day). Episodes are [a_day, top, amp,
    days, pre, b_day]."""
    i = pick_episode(eps, F, pick)
    if i is None or not _num(tem):
        return None
    e = eps[i]
    start = max(e[0], tem)
    if _num(gate) and not start > gate:
        return None
    h_end = max(tem, t_cross if _num(t_cross) else start)
    hidden = h_end - tem
    b_day = e[5] if len(e) > 5 else None
    return dict(i=i, tem=tem, start=start, clamped=e[0] < tem, hidden=hidden, h_end=h_end,
                launch=max(0, e[1] - e[2]), peak=e[1], pre=e[4],
                peak_day=b_day if _num(b_day) else None, rise=e[3], cryptic=hidden >= H)


def group_of(nlong, ndef):
    return ("founding" if ndef <= 0 else "standard" if nlong <= 0 else "only_long" if nlong >= ndef
            else "mostly_long" if 2 * nlong > ndef else "mostly_std")


_NO = dict.fromkeys(("episode", "start", "clamped", "peak", "rise", "launch", "peak_day", "hidden",
                     "h_end", "hidden_intra", "hidden_between", "time_to_peak", "cryptic"))


def episode_list(eps, F, i):
    eps = eps or []
    o = sorted(range(len(eps)), key=lambda k: eps[k][0])
    pd = lambda e: e[5] if len(e) > 5 and _num(e[5]) else None
    return dict(start=[eps[k][0] for k in o], peak_day=[pd(eps[k]) for k in o], top=[eps[k][1] for k in o],
                reaches_f=[eps[k][1] >= F for k in o], picked=None if i is None else o.index(i))


def clade_record(row, end, F, H, pick, gate):
    nlong, ndef, tem, eps, name, t_em, t_tx, t_cross = row
    rec = dict(name=name, nlong=nlong, ndef=ndef, group=group_of(nlong, ndef), tem=tem,
               t_emerge=t_em, t_tx1=t_tx, t_cross=t_cross)
    i = pick_episode(eps, F, pick)
    if i is not None and _num(tem) and _num(gate) and not max(eps[i][0], tem) > gate:
        return None
    b = outbreak_of(eps, tem, F, H, pick, gate, t_cross)
    if b is None:
        return dict(rec, outbreak=False, **_NO,
                    t_censored=max(0, end - tem) if _num(end) and _num(tem) else None,
                    would_be=would_be(eps, pick), episode_list=episode_list(eps, F, None))
    pk = b["peak_day"]
    return dict(rec, outbreak=True, episode=eps[b["i"]], start=b["start"], clamped=b["clamped"],
                peak=b["peak"], rise=b["rise"], launch=b["launch"], peak_day=pk, hidden=b["hidden"],
                h_end=b["h_end"],
                hidden_intra=(min(t_tx, t_cross if _num(t_cross) else math.inf) - t_em
                              if _num(t_em) and _num(t_tx) else None),
                hidden_between=max(0, t_cross - t_tx) if _num(t_tx) and _num(t_cross) else None,
                time_to_peak=pk - t_tx if _num(t_tx) and _num(pk) else None,
                cryptic=b["cryptic"], t_censored=None, would_be=None, episode_list=episode_list(eps, F, b["i"]))


def dropped_record(row, F, pick):
    nlong, ndef, tem, eps, name = row[:5]
    a = eps[pick_episode(eps, F, pick)][0]
    return dict(name=name, nlong=nlong, ndef=ndef, group=group_of(nlong, ndef), tem=tem, a_day=a,
                start=max(a, tem), reason="start_on_or_before_gate")


def _median(v):
    s, n = sorted(v), len(v)
    return (s[n >> 1] if n % 2 else (s[(n >> 1) - 1] + s[n >> 1]) / 2) if n else None


def run_medians(cl):
    return {f: _median([c[f] for c in cl if c["outbreak"] and _num(c[f])]) for f in MEDIANS}


def pooled_medians(runs):
    cl = [c for r in runs for c in r["clades"] if c["outbreak"]]
    out = {}
    for f in MEDIANS:
        v = [c[f] for c in cl if _num(c[f])]
        out[f] = dict(median=_median(v), n=len(v))
    return out


def scenario_runs(sc, F, H, pick, burnin, gate, seed=None):
    """(kept runs, skipped): with the burn-in on a run without phi is skipped.
    seed: only the run at that seed_index."""
    runs, skipped = [], 0
    for si, r in enumerate(sc.get("runs", [])):
        if seed is not None and si != seed:
            continue
        if burnin and r.get("phi") is None:
            skipped += 1
            continue
        g = gate_day(burnin, gate, r.get("phi"))
        recs = [(row, clade_record(row, r.get("end"), F, H, pick, g)) for row in r["clades"]]
        cl = [c for _, c in recs if c is not None]
        runs.append(dict(seed=r["seed"], seed_index=si, n_outbreaks=sum(c["outbreak"] for c in cl),
                         n_cryptic=sum(bool(c["cryptic"]) for c in cl), clades=cl, gate_day=g,
                         dropped=[dropped_record(row, F, pick) for row, c in recs if c is None],
                         medians=run_medians(cl)))
    return runs, skipped


def _stats(v):
    b = panels._boot(v)
    n = len(v)
    m = sum(v) / n if n else None
    sd = math.sqrt(sum((x - m) ** 2 for x in v) / (n - 1)) if n >= 2 else None
    return dict(mean=b["mean"], sd=sd, median=_median(v), lo=b["lo"], hi=b["hi"], n=b["n"])


def summarise(counts, cryptic):
    to, tc = sum(counts), sum(cryptic)
    return dict(outbreaks=_stats(counts), cryptic=_stats(cryptic), outbreaks_total=to,
                cryptic_total=tc, cryptic_share=tc / to if to else None)


def by_group(per_run):
    """per_run: per kept run, [(group, cryptic), ...] for each outbreak. Per
    group the mean over runs of the run's outbreaks (cryptic) in that group."""
    n, out = len(per_run), {}
    for g in GROUPS:
        o = [sum(x == g for x, _ in r) for r in per_run]
        c = [sum(x == g and cr for x, cr in r) for r in per_run]
        out[g] = dict(outbreaks=dict(mean=sum(o) / n if n else None, n=n),
                      cryptic=dict(mean=sum(c) / n if n else None, n=n))
    return out


def _holm(pairs, idx):
    out, run, m = {}, 0.0, len(idx)
    for rank, k in enumerate(sorted(idx, key=lambda k: pairs[k]["p"])):
        run = max(run, min(1.0, (m - rank) * pairs[k]["p"]))
        out[k] = run
    return out


def holm_control(pairs):
    """The page's pC: Holm over the pairs with exactly one side "control" and a
    numeric p, sorted stably by p. One value per pair, None for the others.
    The control-only family: Figure 5's stars use p_holm_all, not this."""
    idx = [k for k, x in enumerate(pairs)
           if (x["a"] == "control") != (x["b"] == "control") and _num(x.get("p"))]
    h = _holm(pairs, idx)
    return [h.get(k) for k in range(len(pairs))]


def verdict(p, ma, mb):
    """swVerdict: null without a numeric p; ns at p >= ALPHA; else the means'
    order (NaN or missing means compare as neither, giving eq)."""
    if not _num(p):
        return None
    if p >= ALPHA:
        return "ns"
    ma, mb = (math.nan if m is None else m for m in (ma, mb))
    return "hi" if ma > mb else "lo" if ma < mb else "eq"


def count_tests(groups):
    """The suite server's count_tests on {scenario: per-run vector}, plus the
    control-only Holm family: p_holm_all is its p_holm (Holm over ALL scenario
    pairs; Figure 5's stars use it, the owner's decision), p_holm_control the
    control-only family (the page's pC); diff, mean(a) - mean(b) as the
    summaries give them, and the page's verdict on p_holm_all."""
    names = [n for n, v in groups.items() if isinstance(v, list) and len(v) >= 2]
    vals = {n: [float(x) for x in groups[n]] for n in names}
    out = dict(kruskal=None, pairs=[])
    if len(names) >= 2:
        try:
            with np.errstate(invalid="ignore", divide="ignore"):
                h, p = kruskal(*(vals[n] for n in names))
        except ValueError:
            h, p = float("nan"), float("nan")
        if not (np.isfinite(h) and np.isfinite(p)):
            h, p = 0.0, 1.0
        out["kruskal"] = dict(H=float(h), p=float(p), groups=len(names))
    pairs = []
    for i, a in enumerate(names):
        for b in names[i + 1:]:
            if len(set(vals[a] + vals[b])) < 2:
                u, p = len(vals[a]) * len(vals[b]) / 2, 1.0
            else:
                u, p = mannwhitneyu(vals[a], vals[b], alternative="two-sided")
            pairs.append(dict(a=a, b=b, U=float(u), p=float(p)))
    allh = _holm(pairs, range(len(pairs)))
    mean = {n: float(np.asarray(vals[n], float).mean()) for n in names}
    for x, pa, pc in zip(pairs, (allh[k] for k in range(len(pairs))), holm_control(pairs)):
        x.update(p_holm_all=pa, p_holm_control=pc, diff=mean[x["a"]] - mean[x["b"]],
                 verdict=verdict(pa, mean[x["a"]], mean[x["b"]]))
    out["pairs"] = pairs
    return out


def _order(scenarios):
    return [s for s in panels.SCEN_ORDER if s in scenarios] + \
           [s for s in scenarios if s not in panels.SCEN_ORDER]


def outbreaks_of(scenarios, F, H, pick, burnin, gate, scenario=None, seed=None):
    """Every scenario's runs and summary, and the tests over scenarios with a
    kept run. scenario (and seed, a seed_index): only those runs, no tests."""
    sc_out = {}
    for s in ([scenario] if scenario is not None else _order(scenarios)):
        runs, skipped = scenario_runs(scenarios[s], F, H, pick, burnin, gate, seed)
        summ = summarise([r["n_outbreaks"] for r in runs], [r["n_cryptic"] for r in runs])
        summ["by_group"] = by_group([[(c["group"], c["cryptic"]) for c in r["clades"] if c["outbreak"]]
                                     for r in runs])
        summ["pooled_medians"] = pooled_medians(runs)
        sc_out[s] = dict(n_runs=len(runs), skipped=skipped, runs=runs, summary=summ)
    if scenario is not None:
        return sc_out, None
    kept = [s for s in sc_out if sc_out[s]["n_runs"]]
    vec = lambda f: {s: [r[f] for r in sc_out[s]["runs"]] for s in kept}
    return sc_out, dict(outbreaks=count_tests(vec("n_outbreaks")), cryptic=count_tests(vec("n_cryptic")))


def gate_name(burnin, gate):
    return gate if burnin else "off"


def cell_key(F, H, pick, gate):
    return f"{F:g}|{int(H)}|{pick}|{gate}"


def grid_of(scenarios, burnin, gate):
    """Every F x H x pick cell, keyed by cell_key. Records are made once per
    (F, pick): H only moves which outbreaks are cryptic. Identical vectors are
    tested once. pooled_medians do not depend on H: one per (F, pick)."""
    g, cells, memo = gate_name(burnin, gate), {}, {}

    def tests(vs):
        k = repr(vs)
        if k not in memo:
            memo[k] = count_tests(vs)
        return memo[k]

    for F in BRK_F:
        for pick in PICKS:
            per, skipped, pm = {}, {}, {}
            for s in _order(scenarios):
                runs, skipped[s] = scenario_runs(scenarios[s], F, 0, pick, burnin, gate)
                pm[s] = pooled_medians(runs)
                per[s] = [[(c["hidden"], c["group"]) for c in r["clades"] if c["outbreak"]] for r in runs]
            for H in BRK_H:
                sc_out, vo, vc = {}, {}, {}
                for s, rs in per.items():
                    co, cr = [len(h) for h in rs], [sum(x >= H for x, _ in h) for h in rs]
                    summ = summarise(co, cr)
                    summ["by_group"] = by_group([[(g, x >= H) for x, g in h] for h in rs])
                    summ["pooled_medians"] = pm[s]
                    sc_out[s] = dict(counts=co, cryptic=cr, skipped=skipped[s], summary=summ)
                    if rs:
                        vo[s], vc[s] = co, cr
                cells[cell_key(F, H, pick, g)] = dict(
                    scenarios=sc_out, tests=dict(outbreaks=tests(vo), cryptic=tests(vc)))
    return cells


# ------------------------------------------------------------------ store entry points

OWN_DEPS = ("_num", "pick_episode", "would_be", "gate_day", "outbreak_of", "group_of", "clade_record",
            "dropped_record", "_median", "run_medians", "episode_list", "pooled_medians", "scenario_runs", "_stats", "summarise", "by_group",
            "_holm", "holm_control", "verdict", "count_tests", "_order", "outbreaks_of", "gate_name",
            "cell_key", "grid_of", "_boot")


def _panel_deps():
    """The deps explore_panel passes to explore._xmemo, read off its source so
    they cannot drift from it."""
    for n in ast.walk(ast.parse(inspect.getsource(explore.explore_panel).strip())):
        if isinstance(n, ast.Call) and getattr(n.func, "id", None) == "_xmemo" \
                and isinstance(n.args[1], ast.Constant) and n.args[1].value == "panel":
            return tuple(ast.literal_eval(n.args[3]))
    raise RuntimeError("explore_panel's memo deps not found")


def own_hash():
    ns = dict(globals(), _boot=panels._boot)
    return ch.names_hash(ns, OWN_DEPS, extra=repr([BRK_F, BRK_H, PICKS, panels.NBOOT, panels.SEED,
                                                   panels.SCEN_ORDER, scipy.__version__, GROUPS,
                                                   GROUP_RULE, MEDIANS, ALPHA, NOTES, HOLM]))


def read_rules(q, grid=False):
    r = explore.read_params(q)
    out = dict(r, seeds=int(q.get("seeds", 50)), gate_name=gate_name(r["burnin"], r["gate"]))
    if not grid:
        F = float(q.get("F", q.get("brkF", DEFAULTS["F"])))
        H = float(q.get("H", q.get("brkH", DEFAULTS["H"])))
        pick = q.get("pick", q.get("sdPick", DEFAULTS["pick"]))
        if not 0.0 <= F <= 1.0 or H < 0 or pick not in PICKS:
            raise ValueError(f"F={F} must be in 0..1, H={H} >= 0, pick one of {PICKS}")
        out.update(F=F, H=int(H) if H == int(H) else H, pick=pick)
        sc, seed = q.get("scenario") or None, q.get("seed")
        seed = None if seed in (None, "") else int(seed)
        if seed is not None and sc is None:
            raise ValueError("seed needs scenario")
        if sc is not None and sc not in panels.SCEN_ORDER:
            raise ValueError(f"scenario {sc!r} is not one of {panels.SCEN_ORDER}")
        if seed is not None and not 0 <= seed < out["seeds"]:
            raise ValueError(f"seed index {seed} outside 0..{out['seeds'] - 1}")
        out.update(scenario=sc, seed=seed)
    return out


def _key_parts(r):
    """explore._xmemo's parts: explore_panel's own (its rules without mf, its
    seeds), this module's code (own_hash) and, for one answer, F, H and pick.
    The deps handed to _xmemo are explore_panel's and explore_panel itself, so
    the key also carries explore's detection code and compute's build hash
    exactly as explore_panel's own key does."""
    panel = {k: v for k, v in r.items()
             if k not in ("mf", "seeds", "gate_name", "F", "H", "pick", "scenario", "seed")}
    return [panel, r["seeds"], own_hash()] + [r.get(k) for k in ("F", "H", "pick") if k in r] + \
        [r.get(k) for k in ("scenario", "seed") if r.get(k) is not None]


def _panel(store, q):
    return explore.explore_panel(store, {k: v for k, v in q.items() if k not in ("scenario", "seed")})["scenarios"]


def _rules_out(r):
    return dict(r, group_rule=GROUP_RULE, alpha=ALPHA, stars="p_holm_all", holm=HOLM)


def outbreaks(store, q):
    """Figure 5's outbreaks under F, H and pick (`F`/`brkF`, `H`/`brkH`,
    `pick`) on explore_panel's answer for the rest of `q`. `scenario`, and
    `seed` (a seed_index) with it, restrict the runs; then tests is null."""
    r = read_rules(q)

    def build():
        sc, tests = outbreaks_of(_panel(store, q), r["F"], r["H"], r["pick"], r["burnin"], r["gate"],
                                 r["scenario"], r["seed"])
        notes = dict(NOTES, **({"tests": "null: only one scenario is returned"} if tests is None else {}))
        return dict(kind="outbreaks", rules=_rules_out(r), scenarios=sc, tests=tests, notes=notes)
    return explore._xmemo(store, "outbreaks", _key_parts(r), _panel_deps() + ("explore_panel",), build)


def outbreak_grid(store, q):
    """Every F (BRK_F) x H (BRK_H) x pick cell for the burn-in and gate in `q`,
    from one explore_panel answer. cells["<F>|<H>|<pick>|<gate>"], F as
    f"{F:g}" (0.05 -> "0.05", 0 -> "0"), H an int, gate "off" | "start" |
    "trunc" ("off" when burnin is off): {scenarios: {sc: {counts, cryptic,
    skipped, summary}}, tests}; summary carries pooled_medians. No clade
    records. tests: Figure 5's stars use p_holm_all (Holm over ALL scenario
    pairs, the owner's decision); p_holm_control is the control-only family."""
    r = read_rules(q, grid=True)

    def build():
        return dict(kind="outbreak_grid", rules=_rules_out(r), F=BRK_F, H=BRK_H, picks=list(PICKS),
                    gate=r["gate_name"], cells=grid_of(_panel(store, q), r["burnin"], r["gate"]))
    return explore._xmemo(store, "outbreak_grid", _key_parts(r), _panel_deps() + ("explore_panel",), build)
