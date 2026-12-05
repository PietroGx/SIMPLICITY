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
    count_tests     Kruskal-Wallis, pairwise Mann-Whitney, both Holm families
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
                     "hidden_intra", "hidden_between", "time_to_peak", "cryptic"))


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
                    t_censored=max(0, end - tem) if _num(end) and _num(tem) else None)
    pk = b["peak_day"]
    return dict(rec, outbreak=True, episode=eps[b["i"]], start=b["start"], clamped=b["clamped"],
                peak=b["peak"], rise=b["rise"], launch=b["launch"], peak_day=pk, hidden=b["hidden"],
                hidden_intra=(min(t_tx, t_cross if _num(t_cross) else math.inf) - t_em
                              if _num(t_em) and _num(t_tx) else None),
                hidden_between=max(0, t_cross - t_tx) if _num(t_tx) and _num(t_cross) else None,
                time_to_peak=pk - t_tx if _num(t_tx) and _num(pk) else None,
                cryptic=b["cryptic"], t_censored=None)


def scenario_runs(sc, F, H, pick, burnin, gate):
    """(kept runs, skipped): with the burn-in on a run without phi is skipped."""
    runs, skipped = [], 0
    for r in sc.get("runs", []):
        if burnin and r.get("phi") is None:
            skipped += 1
            continue
        g = gate_day(burnin, gate, r.get("phi"))
        cl = [c for c in (clade_record(row, r.get("end"), F, H, pick, g) for row in r["clades"])
              if c is not None]
        runs.append(dict(seed=r["seed"], n_outbreaks=sum(c["outbreak"] for c in cl),
                         n_cryptic=sum(bool(c["cryptic"]) for c in cl), clades=cl))
    return runs, skipped


def _stats(v):
    b = panels._boot(v)
    n = len(v)
    m = sum(v) / n if n else None
    sd = math.sqrt(sum((x - m) ** 2 for x in v) / (n - 1)) if n >= 2 else None
    s = sorted(v)
    med = (s[n >> 1] if n % 2 else (s[(n >> 1) - 1] + s[n >> 1]) / 2) if n else None
    return dict(mean=b["mean"], sd=sd, median=med, lo=b["lo"], hi=b["hi"], n=b["n"])


def summarise(counts, cryptic):
    to, tc = sum(counts), sum(cryptic)
    return dict(outbreaks=_stats(counts), cryptic=_stats(cryptic), outbreaks_total=to,
                cryptic_total=tc, cryptic_share=tc / to if to else None)


def _holm(pairs, idx):
    out, run, m = {}, 0.0, len(idx)
    for rank, k in enumerate(sorted(idx, key=lambda k: pairs[k]["p"])):
        run = max(run, min(1.0, (m - rank) * pairs[k]["p"]))
        out[k] = run
    return out


def holm_control(pairs):
    """The page's pC: Holm over the pairs with exactly one side "control" and a
    numeric p, sorted stably by p. One value per pair, None for the others."""
    idx = [k for k, x in enumerate(pairs)
           if (x["a"] == "control") != (x["b"] == "control") and _num(x.get("p"))]
    h = _holm(pairs, idx)
    return [h.get(k) for k in range(len(pairs))]


def count_tests(groups):
    """The suite server's count_tests on {scenario: per-run vector}, plus the
    control-only Holm family: p_holm_all is its p_holm, p_holm_control the
    page's pC."""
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
    for x, pa, pc in zip(pairs, (allh[k] for k in range(len(pairs))), holm_control(pairs)):
        x.update(p_holm_all=pa, p_holm_control=pc)
    out["pairs"] = pairs
    return out


def _order(scenarios):
    return [s for s in panels.SCEN_ORDER if s in scenarios] + \
           [s for s in scenarios if s not in panels.SCEN_ORDER]


def outbreaks_of(scenarios, F, H, pick, burnin, gate):
    """Every scenario's runs and summary, and the tests over scenarios with a kept run."""
    sc_out = {}
    for s in _order(scenarios):
        runs, skipped = scenario_runs(scenarios[s], F, H, pick, burnin, gate)
        sc_out[s] = dict(n_runs=len(runs), skipped=skipped, runs=runs,
                         summary=summarise([r["n_outbreaks"] for r in runs],
                                           [r["n_cryptic"] for r in runs]))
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
    tested once."""
    g, cells, memo = gate_name(burnin, gate), {}, {}

    def tests(vs):
        k = repr(vs)
        if k not in memo:
            memo[k] = count_tests(vs)
        return memo[k]

    for F in BRK_F:
        for pick in PICKS:
            per, skipped = {}, {}
            for s in _order(scenarios):
                runs, skipped[s] = scenario_runs(scenarios[s], F, 0, pick, burnin, gate)
                per[s] = [[c["hidden"] for c in r["clades"] if c["outbreak"]] for r in runs]
            for H in BRK_H:
                sc_out, vo, vc = {}, {}, {}
                for s, rs in per.items():
                    co, cr = [len(h) for h in rs], [sum(x >= H for x in h) for h in rs]
                    sc_out[s] = dict(counts=co, cryptic=cr, skipped=skipped[s], summary=summarise(co, cr))
                    if rs:
                        vo[s], vc[s] = co, cr
                cells[cell_key(F, H, pick, g)] = dict(
                    scenarios=sc_out, tests=dict(outbreaks=tests(vo), cryptic=tests(vc)))
    return cells


# ------------------------------------------------------------------ store entry points

OWN_DEPS = ("_num", "pick_episode", "gate_day", "outbreak_of", "group_of", "clade_record",
            "scenario_runs", "_stats", "summarise", "_holm", "holm_control", "count_tests",
            "_order", "outbreaks_of", "gate_name", "cell_key", "grid_of", "_boot")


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
                                                   panels.SCEN_ORDER, scipy.__version__]))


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
    return out


def _key_parts(r):
    """explore._xmemo's parts: explore_panel's own (its rules without mf, its
    seeds), this module's code (own_hash) and, for one answer, F, H and pick.
    The deps handed to _xmemo are explore_panel's and explore_panel itself, so
    the key also carries explore's detection code and compute's build hash
    exactly as explore_panel's own key does."""
    panel = {k: v for k, v in r.items() if k not in ("mf", "seeds", "gate_name", "F", "H", "pick")}
    return [panel, r["seeds"], own_hash()] + [r.get(k) for k in ("F", "H", "pick") if k in r]


def _panel(store, q):
    return explore.explore_panel(store, q)["scenarios"]


def outbreaks(store, q):
    """Figure 5's outbreaks under F, H and pick (`F`/`brkF`, `H`/`brkH`,
    `pick`) on explore_panel's answer for the rest of `q`."""
    r = read_rules(q)

    def build():
        sc, tests = outbreaks_of(_panel(store, q), r["F"], r["H"], r["pick"], r["burnin"], r["gate"])
        return dict(kind="outbreaks", rules=r, scenarios=sc, tests=tests)
    return explore._xmemo(store, "outbreaks", _key_parts(r), _panel_deps() + ("explore_panel",), build)


def outbreak_grid(store, q):
    """Every F (BRK_F) x H (BRK_H) x pick cell for the burn-in and gate in `q`,
    from one explore_panel answer. cells["<F>|<H>|<pick>|<gate>"], F as
    f"{F:g}" (0.05 -> "0.05", 0 -> "0"), H an int, gate "off" | "start" |
    "trunc" ("off" when burnin is off): {scenarios: {sc: {counts, cryptic,
    skipped, summary}}, tests}. No clade records."""
    r = read_rules(q, grid=True)

    def build():
        return dict(kind="outbreak_grid", rules=r, F=BRK_F, H=BRK_H, picks=list(PICKS),
                    gate=r["gate_name"], cells=grid_of(_panel(store, q), r["burnin"], r["gate"]))
    return explore._xmemo(store, "outbreak_grid", _key_parts(r), _panel_deps() + ("explore_panel",), build)
