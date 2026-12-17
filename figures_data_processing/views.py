"""Derived values: what is computed on every request from saved records and the
request. A derived value is in no record's key and in no record kind's closure
(kinds.py), and is never saved, so an edit here recomputes nothing.

    served, with_prevalence, prevalence      panels: notes, the cached flag, what is not served
    outbreak_rules, outbreaks_served, outbreak_grid_served
    run_clades_served, run_clades_pick, scenario_clades_of, pick_fields, pick_seeds
    run_daily, explore                       one simulation's episodes from its daily record
    capped                                   which simulations behind an answer have a capped daily record

This module writes no record and opens no simulation output; it imports numpy
and pure helpers only (test_import_rules.py). The record-kind modules import it
and keep the names they had.
"""
import json
import os

import numpy as np

import clade_preprocess as cp
import storefile as sf
import detection as dt

# ------------------------------------------------------------------ panels

# Display text, attached by `served` on every answer and never saved or keyed:
# rewording a note neither discards a record nor is hidden by one.
PANEL_NOTES = {
    "p1": "fractions are of the simulation's clades as defined; the founding clade "
          "is the `wt` class, so the classes sum to 1",
    "p1h": "hosts: long shedders among infected individuals, whole "
           "simulation; frequency AUC: shares of each simulation's frequency AUC",
    "p2": "the starting infected have no transmitter and are excluded; "
          "they are counted separately per simulation",
    "p3": "rise and latency have different denominators: a clade already "
          "rising at the burn-in day keeps its rise time and loses its "
          "latency. The counts are of CLADES, over the simulations that produced a "
          "rise, and they reconcile: n_with_rise = n_with_latency + "
          "n_truncated + n_latency_before_start. The intervals bootstrap over "
          "SIMULATIONS, so their n is a simulation count, not a clade count.",
    "across": lambda o: (
        "each m_T value is its own clade build, because rule B makes m_T part "
        "of designation" + (f" -- {len(o['values_missing'])} of "
                            f"{len(o['values_full'])} values are not built yet"
                            if o["values_missing"] else "")),
}
# per scenario of a saved record: the per-simulation values behind its
# statistics, kept so another statistic needs no clade build; not served
PER_SIMULATION = "sims"


def served(tag, out, cached):
    """The answer as served: without the per-simulation values, then the
    current note, then the cache flag, in the order the payload always had."""
    out.pop("note", None)
    out.pop("cached", None)
    for d in (out.get("scenarios") or {}).values() if isinstance(out.get("scenarios"), dict) else ():
        if isinstance(d, dict):
            d.pop(PER_SIMULATION, None)
    n = PANEL_NOTES.get(tag)
    if n is not None:
        out["note"] = n(out) if callable(n) else n
    out["cached"] = cached
    return out


def total_prevalence(shares):
    """Total prevalence over a scenario's simulations: the mean of the
    per-simulation shares and the 2.5-97.5 percentile range OF THE SIMULATIONS
    (their spread, not an interval on the mean); no range below 3."""
    v = np.asarray([x for x in shares if x is not None and np.isfinite(x)], float)
    ok = len(v) >= 3
    return dict(n=int(len(v)), mean=float(v.mean()) if len(v) else None,
                lo=float(np.percentile(v, 2.5)) if ok else None,
                hi=float(np.percentile(v, 97.5)) if ok else None)


_prevs = {}


def prevalence(store):
    """{scenario: design prevalence, its scope, the onset, total prevalence},
    from the transmission table: total is n_long / n_infected per simulation.
    `scope` is "after_onset" or "whole"; None when the table predates the onset
    record (meta has no `onset`). {} without a table."""
    f = os.path.join(store, "tx", "index.json")
    if not os.path.exists(f):
        return {}
    st = os.stat(f)
    key = (os.path.realpath(f), st.st_mtime_ns, st.st_size)
    if key not in _prevs:
        idx = json.load(open(f))
        out = {}
        for sc in idx.get("scenarios", []):
            m = (idx.get("meta") or {}).get(sc) or {}
            tf = os.path.join(store, "tx", f"tx_{sc}.json")
            runs = sf.load(tf)["runs"] if os.path.exists(tf) else []
            out[sc] = dict(
                design=m.get("ratio"),
                scope=(None if "onset" not in m else
                       "after_onset" if m["onset"] else "whole"),
                onset=m.get("onset"),
                total=total_prevalence([r["n_long"] / r["n_infected"]
                                        for r in runs if r.get("n_infected")]))
        _prevs[key] = out
    return _prevs[key]


def with_prevalence(store, out):
    """Per scenario of a served answer: prevalence_scope, onset, prevalence_total.
    In no saved record, so a re-exported table is never served stale."""
    pv = prevalence(store)
    for sc, d in (out.get("scenarios") or {}).items():
        x = pv.get(sc)
        if isinstance(d, dict) and x:
            d.update(prevalence_scope=x["scope"], onset=x["onset"],
                     prevalence_total=x["total"])
    return out


# ------------------------------------------------------------------ one simulation's daily answer

def _episode(r, emg):
    return dict(a=int(r["a"]), b=int(r["b"]), ia=int(r["ia"]), ib=int(r["ib"]),
                days=round(float(r["days"]), 4), amp=round(float(r["amp"]), 6),
                top=round(float(r["top"]), 6), emg=bool(r is emg), cens=bool(r["cens"]))


def run_daily(p, scen, i, seed, mt, mf, burnin, ser):
    """panels.run_daily's answer from one daily record `ser`: each clade's
    episodes at the rules in `p`, measured by the clade build's own
    clade_preprocess.smooth, episodes_of and rise_of. `tem` and `trunc` are the
    daily record's, which holds them as a post-window build does; a whole-record
    build (window "all") truncates nothing."""
    t_all = np.asarray(ser["t"], float)
    phi = ser.get("phi")
    j0 = 0
    if burnin and phi is not None:
        j0 = int(np.searchsorted(t_all, float(phi), side="left"))
    t = t_all[j0:]
    post = p.get("window", "post") == "post"

    out = []
    for c in ser["clades"]:
        y = np.asarray(c["y"], float)[j0:]
        rec = dict({k: v for k, v in c.items() if k not in ("tem", "trunc")},
                   y=c["y"], j0=j0, eps=[], main=None, h=0.0,
                   peak=float(y.max()) if len(y) else 0.0,
                   tem=c.get("tem"), trunc=bool(post and c.get("trunc", False)))
        if len(t) >= 3:
            ys = cp.smooth(y, t, float(p["win"]))
            h, eps = cp.episodes_of(ys, float(p["prom"]))
            rs = [dict(r, cens=cens) for r, cens in
                  ((cp.rise_of(ys, t, a, b, float(p["lo"]), float(p["hi"])), cens)
                   for a, b, cens in eps) if r is not None]
            # before m_F, so the tab can say WHY a clade has no episode
            rec["n_found"] = len(rs)
            # m_F drops an episode that never reaches that share of the viral
            # population, before the emergence pick, so the headline episode is
            # chosen among the ones that count.
            rs = [r for r in rs if r["top"] >= mf]
            rec["h"] = round(float(h), 6)
            if rs:
                imax = int(np.argmax(ys))
                emg = min(rs, key=lambda r: (not (r["a"] <= imax <= r["b"]),
                                             -r["amp"]))
                # indices are relative to the slice, and `j0` travels with
                # them, so the browser slices where this did rather than
                # recomputing the burn-in index and landing one sample off
                rec["eps"] = [_episode(r, emg) for r in rs]
                rec["main"] = next(j for j, r in enumerate(rs) if r is emg)
        out.append(rec)

    return dict(kind="run_daily", params=p, scenario=scen, seed_index=i,
                seed=seed, mt=mt, burnin=bool(burnin), j0=j0,
                t=ser["t"], phi=phi, end=ser.get("end"),
                n_tx_run=ser.get("n_tx_run"), n_groups=ser.get("n_groups"),
                n_kept=ser.get("n_kept"), capped=ser.get("capped"),
                clades=out)


def explore(r, scen, i, seed, ser, meta):
    """explore.explore's answer from one daily record `ser` and its anchors
    `meta`: each clade measured under the rules `r` (detection.py), in
    run_daily's shape. `tem` is the anchor `r` picks and `trunc` follows the
    rules' gate, so the daily record's own are left out."""
    t_all = np.asarray(ser["t"], float)
    phi = ser.get("phi")
    j0 = dt._slice(t_all, phi, r)
    t = t_all[j0:]

    out = []
    for c in ser["clades"]:
        y = np.asarray(c["y"], float)[j0:]
        m = meta.get(str(c.get("name", "")))
        t_em, t_tx = (m[0], m[1]) if m else (None, None)
        tem = t_em if r["anchor"] == "emergence" else t_tx
        rec = dict({k: v for k, v in c.items() if k not in ("tem", "trunc")},
                   y=c["y"], j0=j0, eps=[], main=None, h=0.0,
                   peak=float(y.max()) if len(y) else 0.0,
                   tem=tem, t_emerge=t_em, t_tx1=t_tx, trunc=dt._trunc(r, phi, tem, y))
        if len(t) >= 3:
            ys, h, rs = dt.detect(y, t, r)
            rec["n_found"] = len(rs)
            rs = [e for e in rs if e["top"] >= r["mf"]]
            rec["h"] = round(float(h), 6)
            if rs:
                imax = int(np.argmax(ys))
                emg = min(rs, key=lambda e: (not (e["a"] <= imax <= e["b"]), -e["amp"]))
                rec["eps"] = [dict(a=int(e["a"]), b=int(e["b"]),
                                   ia=int(e["ia"]), ib=int(e["ib"]),
                                   days=round(float(e["days"]), 4),
                                   amp=round(float(e["amp"]), 6),
                                   top=round(float(e["top"]), 6),
                                   emg=bool(e is emg), cens=bool(e["cens"]),
                                   pre=dt._pre(ys, t, tem, int(e["a"])))
                              for e in rs]
                rec["main"] = next(j for j, e in enumerate(rs) if e is emg)
            # the smoothed series the peaks were found on, so the tab draws
            # what was measured rather than re-smoothing with a box
            rec["ys"] = [round(float(v), 7) for v in ys]
            n_all = dt._hosts_arr(m, len(t_all))
            rec["hosts"] = [int(v) for v in n_all]
            rec["t_cross"] = dt._cross(n_all[j0:], t, tem, r["nmin"])
            rec["wid"] = dt.widths(ys, t, r)
        out.append(rec)

    return dict(kind="explore", rules=r, scenario=scen, seed_index=i, seed=seed,
                mt=r["mt"], burnin=r["burnin"], j0=j0, t=ser["t"], phi=phi,
                end=ser.get("end"), n_tx_run=ser.get("n_tx_run"),
                n_groups=ser.get("n_groups"), n_kept=ser.get("n_kept"),
                capped=ser.get("capped"), clades=out)


# ------------------------------------------------------------------ capped daily records

def capped(kept):
    """The `capped` value of an answer built on daily records: `kept` is
    {scenario: [per simulation the answer uses, n_kept of its daily record when
    that record is capped (compute.run_daily keeps at most max_clades clades),
    0 when not, None when the record is absent]}. None when none is capped,
    else n_simulations capped, of_simulations the answer uses (n_runs of
    outbreaks, the length of counts of outbreak_grid, the runs of
    explore_panel), max_clades (the largest n_kept of the capped records: each
    record's own cap, compute.MAX_DAILY_CLADES for any written under it) and
    by_scenario (scenarios with one or more)."""
    n = {sc: sum(1 for v in vs if v) for sc, vs in kept.items()}
    if not any(n.values()):
        return None
    return dict(n_simulations=sum(n.values()), of_simulations=sum(len(vs) for vs in kept.values()),
                max_clades=max(v for vs in kept.values() for v in vs if v),
                by_scenario={sc: c for sc, c in n.items() if c})


# ------------------------------------------------------------------ outbreaks

GROUP_RULE = "ndef <= 0 founding; nlong <= 0 standard; nlong >= ndef only_long; 2*nlong > ndef mostly_long; else mostly_std"
HOLM = ("Figure 5's stars use p_holm_all: Holm over ALL scenario pairs (the owner's decision); "
        "p_holm_control is the control-only family (the page's pC)")
OUTBREAK_NOTES = dict(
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
                   "medians; median null when n is 0; in outbreaks() only, not the grid",
    episode_list="per clade record, its episodes in time order as parallel arrays: start (a_day, not clamped to "
                 "tem), peak_day (b_day, null if none), top (peak frequency), reaches_f (top >= F, the outbreak "
                 "rule's comparison); picked is the outbreak's index in them, null without an outbreak. "
                 "dropped entries carry it too, picked null")


def outbreak_rules(r, alpha):
    """The request as served back, with the rules' wording; `alpha` is outbreaks.ALPHA."""
    return dict(r, group_rule=GROUP_RULE, alpha=alpha, stars="p_holm_all", holm=HOLM)


def outbreaks_served(a, r, alpha):
    """outbreaks' answer from its saved record `a` and the request `r`."""
    notes = dict(OUTBREAK_NOTES, **({"tests": "null: only one scenario is returned"} if a["tests"] is None else {}))
    return dict(kind=a["kind"], rules=outbreak_rules(r, alpha), scenarios=a["scenarios"], tests=a["tests"],
                notes=notes)


def outbreak_grid_served(a, r, alpha):
    """outbreak_grid's answer from its saved record `a` and the request `r`."""
    return dict(kind=a["kind"], rules=outbreak_rules(r, alpha), **{k: v for k, v in a.items() if k != "kind"})


# ------------------------------------------------------------------ clades

UNIT = "share of all virus that day"
ORIGIN_RULES = {
    "frac": "Ratio: p, the long-born share of the clade's defining mutations "
            "(nl / (nl + ns), 0 when none), drawn as long mixed into standard at "
            "p rounded to a whole percent; the label is the majority vote's; "
            "founder for the founding clade",
    "vote": "Majority: long when nl > ns, standard when ns > nl, mixed when equal; "
            "founder for the founding clade",
    "root": "Root: the host type of the clade's root lineage (long or standard); "
            "founder for the founding clade",
}
CLADE_NOTES = dict(
    never_sampled="zero on every packed sample day: an approximation of the clade "
                  "build's 'no row in lineage_frequency' (compute.run_context), which "
                  "omits such clades; the packed series are downsampled, so a clade "
                  "seen only between sample days is flagged too",
    name_tie="set only for a record without sib_rank (exported before v2.6.42): the "
             "clade's name, or an ancestor clade's, could swap with a same-day "
             "sibling's: the clustering orders siblings by (Time_emergence, name), "
             "such a record keeps only row order and whole-day tem, so it cannot "
             "tell exact ties from same-day ones; a superset of the real swaps. "
             "With sib_rank the names are the clustering's and none is flagged",
    second_root="a parentless lineage other than the tree's root, and its "
                "descendants, belong to no clade (lineage_clade -1) and are not "
                "counted, as in the clustering, which walks one tree",
    total_tx="the m_T floor's total: the record's total_tx (cl.transmission_total, "
             "every transmission event, the clade build's) when present "
             "(total_source 'record'), else the sum of the record's hosts "
             "('sum_hosts', records exported before v2.6.42)",
    defining_rule="which rule gave nl/ns/ndef: 'distinct_last_gain' (the record has "
                  "egain/eloss, v2.6.46): a clade's defining mutations are its root's "
                  "minus its parent clade root's, each once, credited to the host of "
                  "its last gain on the segment, as the clustering since v2.6.44; "
                  "'gain_count_legacy': every gain on the segment counted by nedge, "
                  "which overcounts a mutation lost or regained there")
UNSEEN_NOTE = ("set only for a record with in_daily (exported from v2.6.54): a clade none of whose "
               "lineages has a row in lineage_frequency is dropped, as the clade build "
               "(compute.run_context `seen`) drops it; n_unseen_dropped counts them. Its lineages "
               "carry lineage_clade -1 and n_unseen_lineages counts them (n_no_clade counts only those "
               "under a second root, so every -1 is n_no_clade + n_unseen_lineages); names are the clustering's, computed before the drop; a "
               "clade whose parent clade is dropped keeps is_root false and gets parent -1, as the "
               "build keeps it non-founding")
FLOOR_RULE = ("a clade start is kept when m_T = 0, at the tree root, or when its subtree "
              "carries at least m_T of the simulation's transmissions (stx >= min_tx, "
              "min_tx = m_T x total_tx, inclusive); a refused start folds into its parent "
              "clade. Each run's floor gives its own total_tx and min_tx")
CLADE_FIELDS = ("id", "root", "name", "parent", "size", "hosts", "stx", "nl", "ns", "ndef", "p", "vote",
                "root_host", "is_root", "group", "labels", "never_sampled", "name_tie")
_TOP = ("kind", "scenario", "k", "mt", "origin_rules", "notes", "series")


def clade_notes(unseen):
    return dict(CLADE_NOTES, unseen=UNSEEN_NOTE) if unseen else dict(CLADE_NOTES)


def run_clades_served(a):
    """run_clades' answer from its saved record: origin_rules after clades,
    notes after defining_rule and the series' unit, where they always were."""
    out = {}
    for k, v in a.items():
        out[k] = dict(unit=UNIT, **v) if k == "series" and isinstance(v, dict) else v
        if k == "clades":
            out["origin_rules"] = dict(ORIGIN_RULES)
        elif k == "defining_rule":
            out["notes"] = clade_notes("n_unseen_dropped" in a)
    return out


def pick_fields(fields):
    """`fields`: comma-separated per-clade field names (CLADE_FIELDS); `id`
    always kept. Empty or None: None, every field."""
    want = {x.strip() for x in str(fields or "").split(",")} - {""}
    if not want:
        return None
    bad = sorted(want - set(CLADE_FIELDS))
    if bad:
        raise ValueError(f"unknown clade field(s) {', '.join(bad)}: known {', '.join(CLADE_FIELDS)}")
    return want | {"id"}


def run_clades_pick(a, series, sel):
    """A served run_clades answer without `series` (series "0"/"false") and
    with each clade record cut to `sel` (pick_fields)."""
    if str(series).strip().lower() in ("0", "false"):
        a.pop("series", None)
    if sel:
        a["clades"] = [{x: v for x, v in c.items() if x in sel} for c in a["clades"]]
    return a


def pick_seeds(seeds, runs):
    """`seeds`: comma-separated items, each a seed index (3), an inclusive index
    range (0-9) or a seed name (seed_0003); empty or None: every run. Indices are
    positions in /api/runs order. Returns the indices, ascending, each once."""
    if seeds is None or not str(seeds).strip():
        return list(range(len(runs)))
    pos, out = {r["seed"]: i for i, r in enumerate(runs)}, set()
    for it in (x.strip() for x in str(seeds).split(",")):
        a, sep, b = it.partition("-")
        if it.isdigit() or (sep and a.isdigit() and b.isdigit()):
            lo, hi = int(a), int(b if sep else a)
            if lo > hi or hi >= len(runs):
                raise ValueError(f"seed {it!r} outside 0..{len(runs) - 1}")
            out.update(range(lo, hi + 1))
        elif it in pos:
            out.add(pos[it])
        else:
            raise ValueError(f"unknown seed {it!r}: give an index 0..{len(runs) - 1}, a range a-b or a seed name")
    return sorted(out)


def scenario_run(a):
    """One served run_clades answer as a row of scenario_clades: without the
    fields given once at the top."""
    return {x: v for x, v in a.items() if x not in _TOP}


def scenario_clades_of(scen, k, mt, rows):
    """scenario_clades' answer from its runs' rows (scenario_run)."""
    return dict(kind="scenario_clades", scenario=scen, k=k, mt=mt, floor_rule=FLOOR_RULE, runs=rows,
                origin_rules=dict(ORIGIN_RULES), notes=clade_notes(any("n_unseen_dropped" in r for r in rows)))
