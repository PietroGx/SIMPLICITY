"""Clade designation for one simulation, from its packed record in runs/.

Moved from the studio page (SIMPLICITY-suite tools/studio/web: rundata.js
computeClades and cladeSeries, paint.js labelOf, tab_clustering.js
clusteringStats). The page's outputs are pinned in
test_reference_page/A1_A4_B1.json; test_clades.py holds this equal to them.
The tree layout (buildTopology) and the colours stay in the page.

The record's `starts[k]` are cluster_lin_into_clades_with_meta's own clade
starts at m_T = 0. Rule B's support term is hereditary down the tree, so the
starts kept at m_T are exactly those whose subtree carries >= m_T of the
run's transmissions; a refused start folds into its parent clade.

    run_clades       one run at (k, m_T): membership, clades, labels, series
    clade_counts     every run of a scenario at (k, m_T): counts only
    scenario_clades  chosen runs of a scenario at (k, m_T): run_clades without series

run_clades and clade_counts are saved records through explore._xmemo, keyed on
the request and the run files' content. The notes, the origin rules' wording,
the series' unit and the picking of fields and seeds are added when an answer
is served (views.py).
"""
import base64

import numpy as np

import explore
import outbreaks
import panels
import views

TAG, COUNTS_TAG = "run_clades", "clade_counts"
RULES = ("frac", "vote", "root")
# wording and selection, applied when an answer is served: views.py
UNIT, ORIGIN_RULES, NOTES, UNSEEN_NOTE, FLOOR_RULE = (
    views.UNIT, views.ORIGIN_RULES, views.CLADE_NOTES, views.UNSEEN_NOTE, views.FLOOR_RULE)
CLADE_FIELDS, pick_fields, pick_seeds = views.CLADE_FIELDS, views.pick_fields, views.pick_seeds
EDGE = ("egain_ptr", "egain", "eloss_ptr", "eloss")
_DT = dict(parent="<i4", host="u1", nedge="u1", depth="<u2", tem="<u2", hosts="<u4",
           times="<u2", f_start="<i4", f_len="<u2", f_vals="<u2")


def _dec(s, dt):
    return np.frombuffer(base64.b64decode(s), dtype=dt)


def b64(a, dt):
    return base64.b64encode(np.ascontiguousarray(a, dtype=dt).tobytes()).decode("ascii")


def decode_run(o):
    """rundata.js decodeRun, the arrays this module reads."""
    D = {n: _dec(o[n], dt) for n, dt in _DT.items()}
    D["n"] = int(o["n"])
    D["starts"] = o["starts"]
    if "sib_rank" in o:
        D["sib_rank"] = _dec(o["sib_rank"], "<u4")
    if "total_tx" in o:
        D["total_tx"] = int(o["total_tx"])
    if all(x in o for x in EDGE):
        D.update({x: _dec(o[x], "<u4") for x in EDGE})
    if "in_daily" in o:
        D["in_daily"] = _dec(o["in_daily"], "u1")
    return D


def tree_root(D, starts):
    """The clustering's one root: the parentless lineage among the clade
    starts (Clade_0's root), else the first parentless one by sib_rank or row."""
    tops = np.flatnonzero(D["parent"] < 0)
    cand = np.intersect1d(tops, starts) if len(starts) else tops
    cand = cand if len(cand) else tops
    rank = D.get("sib_rank")
    return int(cand[np.argmin(rank[cand])] if rank is not None else cand[0]) if len(cand) else -1


def designate(D, k, mt):
    """computeClades, with the clustering's rules where they differ:
    (base, roots, pclade, stx, total, min_tx, n_base). base[i] the root lineage
    of lineage i's clade, -1 for a lineage not under the tree's root (a second
    parentless lineage and its descendants: the clustering walks one tree);
    roots ascending. total: the record's total_tx (cl.transmission_total, the
    build's floor total) when present, else the sum of hosts."""
    n, par = D["n"], D["parent"]
    key = str(int(k))
    if key not in D["starts"]:
        raise ValueError(f"this simulation carries no clade starts at k={k} "
                         f"(it has {', '.join(D['starts'])})")
    starts = _dec(D["starts"][key], "<u4")
    stx = D["hosts"].astype(np.float64)
    total = float(D["total_tx"]) if "total_tx" in D else float(stx.sum())
    for i in range(n - 1, -1, -1):
        if par[i] >= 0:
            stx[par[i]] += stx[i]
    min_tx = mt * total if mt > 0 else 0.0
    start = np.zeros(n, bool)
    for v in starts:
        if min_tx <= 0 or par[v] < 0 or stx[v] >= min_tx:
            start[v] = True
    root = tree_root(D, starts)
    base = np.empty(n, np.int64)
    for i in range(n):
        p = par[i]
        base[i] = (i if i == root else -1) if p < 0 else (-1 if base[p] < 0 else i if start[i] else base[p])
    roots = np.flatnonzero(base == np.arange(n))
    pclade = {int(r): (int(base[par[r]]) if par[r] >= 0 else -1) for r in roots}
    return base, roots, pclade, stx, total, min_tx, len(starts)


def defining_rule(D):
    return "distinct_last_gain" if "egain" in D else "gain_count_legacy"


def _definers(D, r, pr):
    """(nl, ns) of clade root r, parent clade root pr: the mutations whose first
    event on the segment (pr exclusive, r inclusive, top down) is a gain and
    whose last is a gain, each credited to the host of its last gain."""
    par, host = D["parent"], D["host"]
    gp, g, lp, l = (D[x] for x in EDGE)
    seg, v = [], r
    while v >= 0 and v != pr:
        seg.append(v)
        v = int(par[v])
    first, last = {}, {}
    for v in reversed(seg):
        for m in g[gp[v]:gp[v + 1]]:
            first.setdefault(m, True)
            last[m] = v
        for m in l[lp[v]:lp[v + 1]]:
            first.setdefault(m, False)
            last[m] = -1
    hs = [int(host[v]) for m, v in last.items() if v >= 0 and first[m]]
    return sum(hs), len(hs) - sum(hs)


def clade_info(D, base, roots, pclade):
    """Per clade root: computeClades' info; nl/ns by _definers when the record
    has the edge arrays, else by summing nedge (gain_count_legacy)."""
    par, host, nedge = D["parent"], D["host"], D["nedge"]
    exact = "egain" in D
    m = base >= 0
    size = np.bincount(base[m], minlength=D["n"])
    hosts = np.bincount(base[m], weights=D["hosts"][m].astype(np.float64), minlength=D["n"])
    out = {}
    for r in roots:
        r = int(r)
        pr, nl, ns, v = pclade[r], 0, 0, r
        if exact:
            nl, ns = _definers(D, r, pr)
            v = pr
        while v >= 0 and v != pr:
            if host[v]:
                nl += int(nedge[v])
            else:
                ns += int(nedge[v])
            v = int(par[v])
        tot = nl + ns
        vote = ("founder" if pr < 0 and tot == 0 else "long" if nl > ns
                else "standard" if ns > nl else "mixed")
        out[r] = dict(nl=nl, ns=ns, p=nl / tot if tot else 0, vote=vote,
                      root="long" if host[r] else "standard", size=int(size[r]),
                      hosts=int(hosts[r]), isRoot=pr < 0, ndef=tot)
    return out


def label_of(inf, rule):
    """paint.js labelOf."""
    if inf["isRoot"]:
        return "founder"
    return inf["root"] if rule == "root" else inf["vote"]


def clade_names(D, base, roots, pclade):
    """The clustering's names (cluster_lin_into_clades_with_meta): Clade_0 at the
    root, then parent.<i>, i counting the parent's child clades in depth-first
    order, children by (Time_emergence, name): by the record's sib_rank when it
    has one (exact), else by row order, which is emergence order but cannot
    break same-day ties (name_ties). Only the tree's root is walked."""
    n, par = D["n"], D["parent"]
    rank = D.get("sib_rank")
    kids = [[] for _ in range(n)]
    for i in range(n):
        if par[i] >= 0:
            kids[par[i]].append(i)
    if rank is not None:
        kids = [sorted(c, key=lambda i: rank[i]) for c in kids]
    names, cnt = {}, {}
    stack = [int(r) for r in roots if pclade[int(r)] < 0]
    while stack:
        v = stack.pop()
        if base[v] == v:
            pr = pclade[v]
            if pr < 0:
                names[v] = "Clade_0"
            else:
                names[v] = f"{names[pr]}.{cnt.get(pr, 0)}"
                cnt[pr] = cnt.get(pr, 0) + 1
        stack.extend(reversed(kids[v]))
    return [names[int(r)] for r in roots]


def name_ties(D, base, roots, pclade):
    """Per clade, in roots order: could its name change if same-day siblings
    were taken in another order? The clustering orders siblings by
    (Time_emergence, name); the record keeps row order and whole-day `tem`.
    Swapping siblings a, b (parent P) renumbers the child clades of base[P]
    that each subtree holds, but only when both hold one; a clade under a
    renumbered one inherits the new prefix. With the record's sib_rank the
    order is the clustering's own: no clade is flagged."""
    if "sib_rank" in D:
        return [False] * len(roots)
    n, par, tem = D["n"], D["parent"], D["tem"].astype(np.int64)
    isr = base == np.arange(n)
    has, sub = isr.copy(), np.zeros(n, bool)
    for u in range(n - 1, -1, -1):
        has[u] = isr[u] or sub[u]
        if has[u] and par[u] >= 0:
            sub[par[u]] = True
    c = np.flatnonzero(has & (par >= 0))
    key = par[c].astype(np.int64) * 65536 + tem[c]
    _u, inv, cnt = np.unique(key, return_inverse=True, return_counts=True)
    hot = np.zeros(n, bool)
    hot[c[cnt[inv] >= 2]] = True
    acc, tie = np.zeros(n, bool), {}
    for u in range(n):
        up = par[u] >= 0 and acc[par[u]]
        if isr[u]:
            tie[u] = bool(hot[u] or up or (pclade[u] >= 0 and tie[pclade[u]]))
        else:
            acc[u] = hot[u] or up
    return [tie[int(r)] for r in roots]


def sampled(D):
    """Per lineage: any nonzero value in its packed series."""
    fl = D["f_len"].astype(np.int64)
    out, has = np.zeros(D["n"], bool), np.flatnonzero(fl)
    if len(has):
        cs = np.concatenate([[0], np.cumsum(D["f_vals"] > 0)])
        end = np.cumsum(fl[has])
        out[has] = cs[end] > cs[end - fl[has]]
    return out


def never_sampled(D, base, roots):
    """Per clade, in roots order: zero on every packed sample day."""
    m = base >= 0
    return np.bincount(base[m], weights=sampled(D)[m], minlength=D["n"])[roots] == 0


def unseen(D, base, roots):
    """Per clade, in roots order: no lineage of it in the daily record (the
    record's in_daily), compute.run_context's `seen` negated; None for a
    record without in_daily."""
    if "in_daily" not in D:
        return None
    m = base >= 0
    return np.bincount(base[m], weights=D["in_daily"][m], minlength=D["n"])[roots] == 0


def clade_series(D, base, roots):
    """cladeSeries over every clade, in clade-id order: each lineage's
    trajectory / 65535 added in lineage order, the sum held in float32."""
    nt = len(D["times"])
    cid = np.full(D["n"], -1, np.int64)
    cid[roots] = np.arange(len(roots))
    F = np.zeros((len(roots), nt), np.float32)
    fs, fl, fv = D["f_start"], D["f_len"], D["f_vals"]
    k = 0
    for i in np.flatnonzero(fl):
        ln, t0 = int(fl[i]), int(fs[i])
        if base[i] >= 0:
            c = cid[base[i]]
            F[c, t0:t0 + ln] = (F[c, t0:t0 + ln].astype(np.float64) + fv[k:k + ln] / 65535).astype(np.float32)
        k += ln
    return F


def singletons(sizes):
    """clusteringStats: clades of at most one lineage, and their share in %."""
    s = int(sum(1 for x in sizes if x <= 1))
    return s, 100 * s / max(len(sizes), 1)


def _read(q):
    k, mt = int(q.get("k", 7)), float(q.get("mt", 0.01))
    if not 0.0 <= mt <= 1.0:
        raise ValueError("m_T is a fraction of the simulation's own transmissions")
    return k, mt


def answer(obj, k, mt):
    """run_clades' saved record from one run_file object: the answer less its
    wording (views.run_clades_served adds origin_rules, notes and series.unit).

    never_sampled: zero on every packed sample day, an approximation of the
    build's "no row in lineage_frequency" (packed series are downsampled).
    With the record's in_daily the build's rule itself applies: unseen clades
    are dropped (unseen, views.UNSEEN_NOTE).
    name_tie: the name could swap with a same-day sibling's (name_ties), a
    superset of the real swaps. Both explained in the served `notes`."""
    D = decode_run(obj)
    base, roots, pclade, stx, total, min_tx, n_base = designate(D, k, mt)
    info = clade_info(D, base, roots, pclade)
    names = clade_names(D, base, roots, pclade)
    ties, zero = name_ties(D, base, roots, pclade), never_sampled(D, base, roots)
    drop = unseen(D, base, roots)
    F = clade_series(D, base, roots)
    if drop is not None:
        n_unseen_lin = int(np.isin(base, roots[drop]).sum())
        keep = ~drop
        names, ties, zero, F = [x for x, y in zip(names, keep) if y], [x for x, y in zip(ties, keep) if y], zero[keep], F[keep]
        roots = roots[keep]
    cid = {int(r): j for j, r in enumerate(roots)}
    clades = []
    for j, r in enumerate(roots):
        r, f = int(r), info[int(r)]
        clades.append(dict(id=j, root=r, name=names[j], parent=cid.get(pclade[r], -1),
                           size=f["size"], hosts=f["hosts"], stx=int(stx[r]), nl=f["nl"],
                           ns=f["ns"], ndef=f["ndef"], p=f["p"], vote=f["vote"],
                           root_host=f["root"], is_root=f["isRoot"],
                           group=outbreaks.group_of(f["nl"], f["ndef"]),
                           labels={rl: label_of(f, rl) for rl in RULES},
                           never_sampled=bool(zero[j]), name_tie=ties[j]))
    lc = np.array([cid.get(int(b), -1) for b in base], np.int32)
    s, spct = singletons([c["size"] for c in clades])
    times = D["times"]
    a = dict(kind="run_clades", scenario=obj.get("scenario"), seed_index=obj.get("seed_index"),
                seed=obj.get("seed"), k=k, mt=mt,
                floor=dict(mt=mt, total_tx=int(total), min_tx=min_tx,
                           total_source="record" if "total_tx" in D else "sum_hosts"),
                n_lineages=D["n"], n_no_clade=int((base < 0).sum()), n_base=n_base, lineage_clade=b64(lc, "<i4"),
                clades=clades,
                n_clades=len(clades), singletons=s, singleton_pct=spct,
                n_never_sampled=int(zero.sum()), n_name_tie=int(sum(ties)), defining_rule=defining_rule(D),
                series=dict(times=[int(t) for t in times],
                            same_days_as_run=bool(np.array_equal(times, _dec(obj["times"], "<u2"))),
                            f=b64(F, "<f4")))
    if drop is not None:
        a["n_unseen_dropped"], a["n_unseen_lineages"] = int(drop.sum()), n_unseen_lin
    return a


def counts_of(obj, k, mt):
    """clade_counts' row for one run: designation only, no series."""
    D = decode_run(obj)
    base, roots, _p, _s, _t, _m, n_base = designate(D, k, mt)
    drop = unseen(D, base, roots)
    if drop is not None:
        n_unseen_lin = int(np.isin(base, roots[drop]).sum())
        roots = roots[~drop]
    s, spct = singletons(np.bincount(base[base >= 0], minlength=D["n"])[roots])
    row = dict(seed_index=obj.get("seed_index"), seed=obj.get("seed"), n_lineages=D["n"],
               n_base=n_base, n_clades=len(roots), singletons=s, singleton_pct=spct,
               n_never_sampled=int(never_sampled(D, base, roots).sum()))
    if drop is not None:
        row["n_unseen_dropped"], row["n_unseen_lineages"] = int(drop.sum()), n_unseen_lin
    return row


def _in_run(store, scen, i, k, mt):
    """run_clades' input: the run's file in the per-seed export, by content."""
    runs = panels.run_index(store)["scenarios"].get(scen) or []
    if not 0 <= i < len(runs):
        return {}
    return {"per_seed_export": panels.run_contents(store, scen)[runs[i]["seed"]]}


def _in_scenario(store, scen, k, mt):
    """clade_counts' inputs: every file of the scenario in the per-seed export."""
    return {f"per_seed_export:{s}": c for s, c in panels.run_contents(store, scen).items()}


def _run_answer(store, scen, i, k, mt):
    return answer(panels.run_file(store, dict(scenario=scen, seed=i)), k, mt)


def _counts_build(store, scen, k, mt):
    n = len(panels.run_index(store)["scenarios"].get(scen) or [])
    rows = [counts_of(panels.run_file(store, dict(scenario=scen, seed=i)), k, mt) for i in range(n)]
    return dict(kind="clade_counts", scenario=scen, k=k, mt=mt, runs=rows)


def run_clades(store, q, memo=None):
    """One simulation's clades at (k, mt); q: scenario, seed (index), k, mt,
    series ("0"/"false": the answer without `series`), fields (pick_fields: each
    clade record only those). Both applied to the saved record, which holds the full answer.
    `memo`: the store the record is kept under, `store` by default."""
    k, mt = _read(q)
    sel = pick_fields(q.get("fields"))
    scen = q.get("scenario") or panels.SCEN_ORDER[0]
    i = int(q.get("seed", 0))
    a = views.run_clades_served(explore._xmemo(store, TAG, [scen, i, k, mt], (), None, memo=memo))
    return views.run_clades_pick(a, q.get("series", "1"), sel)


def scenario_clades(store, q, memo=None):
    """Chosen runs of one scenario at (k, mt), in /api/runs order; q: scenario,
    k, mt, seeds (pick_seeds), fields (pick_fields). Each run: its run_clades answer without series
    and without the fields given once at the top. Built from run_clades' records,
    one full run answer in memory at a time; no record of its own."""
    k, mt = _read(q)
    pick_fields(q.get("fields"))
    scen = q.get("scenario") or panels.SCEN_ORDER[0]
    runs = panels.run_index(store)["scenarios"].get(scen) or []
    if not runs:
        raise FileNotFoundError(f"no exported simulations for {scen}")
    out = []
    for i in pick_seeds(q.get("seeds"), runs):
        a = run_clades(store, dict(scenario=scen, seed=i, k=k, mt=mt, series="0",
                                           fields=q.get("fields")), memo=memo)
        out.append(views.scenario_run(a))
        del a
    return views.scenario_clades_of(scen, k, mt, out)


def clade_counts(store, q, memo=None):
    """Every run of one scenario at (k, mt), in /api/runs order: counts only,
    one run in memory at a time."""
    k, mt = _read(q)
    scen = q.get("scenario") or panels.SCEN_ORDER[0]
    runs = panels.run_index(store)["scenarios"].get(scen) or []
    if not runs:
        raise FileNotFoundError(f"no exported simulations for {scen}")
    return explore._xmemo(store, COUNTS_TAG, [scen, k, mt], (), None, memo=memo)
