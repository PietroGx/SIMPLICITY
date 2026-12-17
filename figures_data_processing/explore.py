"""Episode, peak and hidden-time detection with every rule exposed, for the
Sweep time tab's exploration controls (/api/explore).

Figure 5 reads the clade build, which measured its episodes at ONE set of
rules (compute.py, clade_preprocess.episodes_of). /api/run_daily re-measures on
the daily record but still needs a build at the requested window and
prominence, so the Sweep sliders could only reach the grid's own values. This
module measures on the same daily record with no build at all, and lets every
rule move:

    smoothing   kernel (box | gauss | savgol | median | none), window in days,
                and whether to smooth the frequency or its log10
    peaks       prominence relative to the clade's height AND/OR absolute, a
                minimum separation and a minimum width in days, censored peaks
    start       where an episode begins: the last trough deeper than a bar
                (Figure 5), the last day below a fraction of the peak, or
                scipy's prominence base
    anchor      where hidden time starts: the clade's intra-host emergence
                (Time_emergence of its root lineage -- what Figure 5 uses) or
                the first transmission of any of its lineages

At the build's values every rule reduces to the build's own code, called, not
copied: `cp.smooth`, scipy's `find_peaks` with the same arguments, the same
trough bar and censored test, `cp.rise_of`, the same m_F filter and emergence
pick -- with one deliberate difference: a clade still rising on the last day
counts as a censored peak (see `episodes`). figures_data_processing/check_explore.py holds
the two to equality against /api/run_daily on every other clade.

Results are saved records under <store>/cache/_explore/ (`_xmemo`, records.py):
the anchors per run and the Figure 5 panel per rule set, the panel keyed on the
content of every run's daily record and anchors.
"""
import functools
import json
import os
import re
import sys

import numpy as np

import compute
import panels
import records
import storefile as sf
import views
import clade_preprocess as cp
# the detection rules themselves: pure functions, shared with views.explore
from detection import (KERNELS, SPACES, STARTS, ANCHORS, GATES, DIPS, PROMREFS, LOG_FLOOR, FIG5,   # noqa: F401
                       smooth, _peaks, episodes, widths, detect, _cross, _pre, _slice, _trunc, _hosts_arr)
import simplicity.clustering as cl
import simplicity.dir_manager as dm
from _scenarios import one_sod
from experiment import Experiment

def read_params(q):
    """The detection rules from a query, validated. k and m_T name the
    partition, as everywhere else; the rest is this module's own."""
    def num(name, default, lo, hi):
        v = float(q.get(name, default))
        if not lo <= v <= hi:
            raise ValueError(f"{name}={v} outside {lo}..{hi}")
        return v

    def choice(name, options, default):
        v = q.get(name, default)
        if v not in options:
            raise ValueError(f"{name} must be one of {options}, got {v!r}")
        return v

    k = int(q.get("k", compute.DEFAULTS["k"]))
    if k not in (0, 3, 5, 7, 10, 15, 20):
        raise ValueError(f"k={k} is not one of the k values")
    lo = num("lo", 0.10, 0.0, 0.49)
    return dict(
        k=k, mt=num("mt", compute.DEFAULTS["mt"], 0.0, 1.0),
        kernel=choice("kernel", KERNELS, FIG5["kernel"]),
        space=choice("space", SPACES, FIG5["space"]),
        win=num("win", 15.0, 1.0, 365.0),
        prom=num("prom", 0.10, 0.0, 1.0),
        prom_abs=num("prom_abs", 0.0, 0.0, 1.0),
        sep=num("sep", 0.0, 0.0, 1000.0),
        width=num("width", 0.0, 0.0, 1000.0),
        cens=str(q.get("cens", "1")) not in ("0", "", "false", "False"),
        start=choice("start", STARTS, FIG5["start"]),
        trough=num("trough", FIG5["trough"], 0.0, 1.0),
        frac=num("frac", 0.10, 0.0, 1.0),
        lo=lo, hi=round(1.0 - lo, 6),
        anchor=choice("anchor", ANCHORS, FIG5["anchor"]),
        gate=choice("gate", GATES, FIG5["gate"]),
        dip=choice("dip", DIPS, FIG5["dip"]),
        promref=choice("promref", PROMREFS, FIG5["promref"]),
        # the cryptic threshold N: hidden time ends when N infected hosts carry the clade
        nmin=num("nmin", 5.0, 0.0, 100000.0),
        mf=panels.read_mf(q),
        burnin=str(q.get("burnin", "1")) not in ("0", "", "false", "False"))


# ------------------------------------------------------------------ saved records

def _xmemo(store, tag, parts, deps, build, memo=None):
    """The saved record of kind `tag` at `parts` (records.py): the kind's entry
    is called with (store, *parts) when it is absent. `store`: the store, or an
    Experiment. `deps` is ignored. `build`: None, or a callable run first on a
    miss (the suite's server passes one that refuses). `memo`: another store to
    keep the record in."""
    return records.of_kind(store, tag, parts, build, memo)[0]


def _content(store, tag, parts):
    """Content digest of the saved record of kind `tag` at `parts`, computed if absent."""
    return records.content_of(store, tag, parts, lambda: _xmemo(store, tag, parts, (), None))


def _hosts_of(ind, c2l, cols, t):
    """Per clade, how many infected hosts carry any of its lineages at each
    sample time of `t`, each host once: from every host's
    IH_lineages_trajectory, a lineage present over [ih_birth, ih_death), a
    host's spans in one clade merged. Per lineage this reproduces
    lineage_frequency's Individuals_infected_at_t exactly."""
    lin2c = {m: c for c in cols for m in c2l.get(c, [])}
    spans = {}
    for h, dic in zip(ind.index, ind["IH_lineages_trajectory"]):
        if not isinstance(dic, dict):
            continue
        for lin, v in dic.items():
            c, b = lin2c.get(lin), v.get("ih_birth")
            if c is None or b is None:
                continue
            e = v.get("ih_death")
            spans.setdefault((c, h), []).append((float(b), np.inf if e is None else float(e)))
    cnt = {c: np.zeros(len(t) + 1, np.int64) for c in cols}
    for (c, _h), iv in spans.items():
        iv.sort()
        merged = [list(iv[0])]
        for b, e in iv[1:]:
            if b <= merged[-1][1]:
                merged[-1][1] = max(merged[-1][1], e)
            else:
                merged.append([b, e])
        for b, e in merged:
            cnt[c][np.searchsorted(t, b, "left")] += 1
            cnt[c][np.searchsorted(t, e, "left")] -= 1
    return {c: np.cumsum(v[:-1]) for c, v in cnt.items()}


def _run_meta_build(exp, scen, seed, k, mt):
    """Per clade name: [t_emerge, t_tx1, nlong, ndef, founding, hosts].

    t_emerge is intra-host emergence, its root lineage's Time_emergence (the
    build's `tem`); t_tx1 the earliest infection inheriting any of its
    lineages, None if none did; nlong how many of its defining mutations arose
    in a long shedder, as compute._one counts them. From the run's raw output,
    clustered as the build clusters it. hosts is _hosts_of on the run's daily
    sample times, packed as [first nonzero index, [counts to the last nonzero]]."""
    ssod = compute.ssod_for(scen, seed, exp.stamp, exp.name)
    if ssod is None:
        raise FileNotFoundError(f"no simulation output for {scen}/{seed}: the "
                                f"exploration reads the run itself")
    ctx, err = compute.run_context(ssod, k, "all", mt)
    if err:
        raise RuntimeError(err)
    ind = ctx["ind"]
    lin = cl.transmitted_lineages(ind)
    first = (ind.loc[lin.index, "t_infection"].astype(float)
             .groupby(lin.astype(str)).min().to_dict())
    hosts = _hosts_of(ind, ctx["c2l"], ctx["cols"], ctx["t_all"])
    out = {}
    for c in ctx["cols"]:
        tx = [first[m] for m in ctx["c2l"].get(c, []) if m in first]
        nz = np.nonzero(hosts[c])[0]
        packed = [int(nz[0]), [int(v) for v in hosts[c][nz[0]:nz[-1] + 1]]] if len(nz) else None
        d = ctx["pcm"].get(c)
        nlong = int((d["host_type"].astype(str).str.lower()
                     .str.startswith("long")).sum()) if d is not None and len(d) else 0
        out[str(c)] = [float(ctx["tem_of"].get(c, 0) or 0),
                       float(min(tx)) if tx else None, nlong,
                       int(ctx["ndef_of"].get(c, 0) or 0),
                       not isinstance(ctx["par_of"].get(c), str), packed]
    return out


_META = {}


def run_meta(exp, scen, seed, k, mt):
    key = (exp, scen, seed, k, mt)
    if key not in _META:
        if len(_META) > 2000:
            _META.clear()
        _META[key] = _xmemo(exp, "anchors", [scen, seed, k, mt], (), None)
    return _META[key]


def _store_seeds(store, scen):
    """The seeds the store's exports read for `scen`, sorted as the folders list:
    runs/index.json, tx/tx_<scen>.json and tx's failed seeds, each the first
    --seeds folders of 04_Output."""
    got = set()
    for f, pick in ((os.path.join(store, panels.RUNS_DIR, "index.json"), lambda j: j["seeds"]),
                    (os.path.join(store, "tx", f"tx_{scen}.json"), lambda j: j["runs"]),
                    (os.path.join(store, "tx", "index.json"), lambda j: j.get("failed", []))):
        if os.path.isfile(f):
            got |= {r["seed"] for r in pick(sf.load(f)) if r.get("scenario", scen) == scen}
    return sorted(got)


@functools.lru_cache(maxsize=16)
def _seed_names(exp, scen):
    """A scenario's seed names in folder order: from the store when its exports
    hold any, else listed under 04_Output."""
    names = _store_seeds(exp.store, scen)
    if names:
        return names
    sod = one_sod(exp.name, scen, exp.stamp)
    if sod is None:
        raise FileNotFoundError(f"{scen} has no simulation output here and no seeds in the store")
    return [os.path.basename(d) for d in dm.get_seeded_simulation_output_dirs(sod)]


def seed_name(exp, scen, i):
    names = _seed_names(exp, scen)
    if not 0 <= int(i) < len(names):
        raise ValueError(f"seed index {i} outside 0..{len(names) - 1}")
    return names[int(i)]


_POOL = {}


def pool(exp, scen, seed, k, mt):
    """Figure 5's candidates from one run, compact: the daily axis, phi, end,
    and each non-founding clade with a defining mutation, its series as an
    array. Held in memory, about 0.2 MB a run, so a panel over 250 runs does
    not re-read 250 daily records on every slider move."""
    key = (exp, scen, seed, k, mt)
    if key not in _POOL:
        if len(_POOL) > 2000:
            _POOL.clear()
        ser = panels._daily_series(exp, k, scen, seed, mt)
        meta = run_meta(exp, scen, seed, k, mt)
        kept = []
        for c in ser["clades"]:
            m = meta.get(str(c.get("name", "")))
            if m is None or c["founding"] or int(c["ndef"]) <= 0:
                continue
            kept.append(dict(name=str(c["name"]), y=np.asarray(c["y"], float),
                           n=_hosts_arr(m, len(ser["t"])),
                           t_em=m[0], t_tx=m[1], nlong=m[2], ndef=int(c["ndef"])))
        _POOL[key] = dict(t=np.asarray(ser["t"], float), phi=ser.get("phi"),
                          end=ser.get("end"), clades=kept)
    return _POOL[key]


_RUNS = {}


def explore(store, q):
    """One run's clades, measured under the rules in `q`, in /api/run_daily's
    shape so the Sweep tab draws either. Each clade also carries both anchors,
    t_emerge and t_tx1; `tem` is whichever `anchor` picks. The last answers are
    held in memory: going back to a slider stop costs nothing."""
    r = read_params(q)
    scen = q.get("scenario") or compute.SCEN_ORDER[0]
    if scen not in compute.SCEN_ORDER:
        raise ValueError(f"unknown scenario {scen!r}")
    i = int(q.get("seed", 0))
    exp = Experiment.of(store)
    seed = seed_name(exp, scen, i)
    key = json.dumps([store, scen, seed, r], sort_keys=True)
    if key in _RUNS:
        return _RUNS[key]
    ser = panels._daily_series(exp, r["k"], scen, seed, r["mt"])
    meta = run_meta(exp, scen, seed, r["k"], r["mt"])
    res = views.explore(r, scen, i, seed, ser, meta)
    if len(_RUNS) >= 48:
        _RUNS.pop(next(iter(_RUNS)))
    _RUNS[key] = res
    return res


def _panel_build(exp, r, seeds):
    out = {}
    for sc in compute.SCEN_ORDER:
        runs = []
        for seed in _seed_names(exp, sc)[:seeds]:
            P = pool(exp, sc, seed, r["k"], r["mt"])
            phi = P["phi"]
            # the build measures on its post-burn-in window, which is empty for
            # a run that never reaches phi: its clades stay, with no episodes
            empty = r["burnin"] and phi is None
            j0 = _slice(P["t"], phi, r)
            t = P["t"][j0:]
            clades = []
            for c in P["clades"]:
                y = c["y"][j0:] if not empty else c["y"][:0]
                tem = c["t_em"] if r["anchor"] == "emergence" else c["t_tx"]
                if tem is None or _trunc(r, phi, tem, y):
                    continue
                eps, cross = [], None
                if len(t) >= 3 and not empty:
                    ys, _, rs = detect(y, t, r)
                    cross = _cross(c["n"][j0:], t, tem, r["nmin"])
                    eps = sorted([round(float(t[e["a"]]), 2), round(float(e["top"]), 5),
                                  round(float(e["amp"]), 5), round(float(e["days"]), 2),
                                  _pre(ys, t, tem, int(e["a"])), round(float(t[e["b"]]), 2)]
                                 for e in rs)
                rnd = lambda v: None if v is None else round(float(v), 2)
                clades.append([int(c["nlong"]), int(c["ndef"]), round(float(tem), 2),
                               eps, c["name"], rnd(c["t_em"]), rnd(c["t_tx"]), cross])
            runs.append(dict(seed=seed, phi=phi, end=P["end"], clades=clades))
        out[sc] = dict(runs=runs)
    return out


_RUN_CONTENT = {}


def _in_runs(exp, rules, seeds):
    """explore_panel's inputs: the daily record and the anchors of every run it
    reads, by content, computed where absent."""
    out = {}
    for sc in compute.SCEN_ORDER:
        for seed in _seed_names(exp, sc)[:seeds]:
            key = (exp, sc, seed, rules["k"], rules["mt"])
            if key not in _RUN_CONTENT:
                if len(_RUN_CONTENT) > 20000:
                    _RUN_CONTENT.clear()
                _RUN_CONTENT[key] = (panels._content(exp, "daily", [rules["k"], sc, seed, rules["mt"]]),
                                     _content(exp, "anchors", [sc, seed, rules["k"], rules["mt"]]))
            out[f"daily:{sc}/{seed}"], out[f"anchors:{sc}/{seed}"] = _RUN_CONTENT[key]
    return out


def _panel_parts(q):
    r = read_params(q)
    return r, [{k: v for k, v in r.items() if k != "mf"}, int(q.get("seeds", 50))]


def panel_content(store, q):
    """Content digest of the explore_panel record that answers `q`, computed if absent."""
    return _content(Experiment.of(store), "explore_panel", _panel_parts(q)[1])


# ------------------------------------------------------------------ derived: capped daily records

_CAPPED = {}
_CAPPED_AT = re.compile(rb'"phi":(null|[-+.eE0-9]+),.{0,400}?"n_kept":(\d+),"capped":(true|false)', re.S)
_UNKNOWN = set()


def _peek_capped(f):
    """(n_kept when capped else 0, phi) of the daily record in file `f`. Line 2
    is read only as far as `capped`, which compute.run_daily writes after phi
    and before the clades; the whole record only when the pattern is not found."""
    with sf.reader(f) as fh:
        fh.readline()
        buf = b""
        while True:
            b = fh.read(1 << 16)
            buf += b
            m = _CAPPED_AT.search(buf)
            if m or not b:
                break
    if m is None:
        with sf.reader(f) as fh:
            fh.readline()
            d = json.loads(fh.read())
        return (int(d.get("n_kept") or 0) if d.get("capped") else 0), d.get("phi")
    return (int(m.group(2)) if m.group(3) == b"true" else 0), (None if m.group(1) == b"null" else float(m.group(1)))


def daily_peek(exp, scen, seed, k, mt):
    """_peek_capped of one simulation's daily record, held per record file; None
    when the record is absent."""
    f = records.path(exp.store, "daily", records.key_of(exp, "daily", [k, scen, seed, mt])[0])
    if f not in _CAPPED:
        try:
            _CAPPED[f] = _peek_capped(f)
        except FileNotFoundError:
            return None
    return _CAPPED[f]


def daily_capped(exp, scen, seed, k, mt):
    """n_kept of one simulation's daily record when capped, else 0; None when absent."""
    p = daily_peek(exp, scen, seed, k, mt)
    return None if p is None else p[0]


def used_by_grid(exp, r, seeds):
    """{scenario: simulation names} an outbreak_grid answer at rules `r` counts:
    the first `seeds`, less with the burn-in on those whose phi is None
    (outbreaks.scenario_runs's rule, on the daily record's phi, which is the
    phi explore_panel's runs carry); a simulation whose daily record is absent
    is kept, its phi unknown."""
    out = {}
    for sc in compute.SCEN_ORDER:
        names = _seed_names(exp, sc)[:seeds]
        pk = [daily_peek(exp, sc, s, r["k"], r["mt"]) for s in names]
        out[sc] = [s for s, p in zip(names, pk) if not (r["burnin"] and p is not None and p[1] is None)]
    return out


def capped(store, r, used=None, seeds=50):
    """views.capped over the simulations an answer at rules `r` uses: `used`,
    {scenario: [simulation names]} as the answer lists them, else
    used_by_grid(..., seeds). None when the store lists no simulations. A
    simulation whose daily record is absent counts in of_simulations, not in
    n_simulations, and is reported once per process on stderr."""
    exp = Experiment.of(store)
    try:
        used = used_by_grid(exp, r, seeds) if used is None else used
    except FileNotFoundError:
        return None
    kept = {sc: [daily_capped(exp, sc, s, r["k"], r["mt"]) for s in names] for sc, names in used.items()}
    unk = sum(v is None for vs in kept.values() for v in vs)
    if unk and (store, r["k"], r["mt"], unk) not in _UNKNOWN:
        _UNKNOWN.add((store, r["k"], r["mt"], unk))
        print(f"[explore] capped: {unk} simulation(s) at k={r['k']} m_T={r['mt']} have no daily record "
              f"in {store}; counted as not capped", file=sys.stderr, flush=True)
    return views.capped(kept)


def explore_panel(store, q):
    """Figure 5 under the rules in `q`: /api/panel?n=3b's shape -- per
    scenario, per run, each candidate clade as [nlong, ndef, anchor, [[a_day,
    top, amp, days, pre, b_day], ...], name, t_emerge, t_tx1, t_cross] -- so the Figure 5 tab plots it unchanged and
    applies F, H and m_F itself (N, the cryptic threshold, sets t_cross here). Cached on disk per rule set; the first
    answer for new rules re-measures every run (seconds once the runs' daily
    records and anchors are on disk, see warm_explore.py). `capped`, added
    when served: views.capped over the runs' daily records."""
    r, parts = _panel_parts(q)
    scen = _xmemo(Experiment.of(store), "explore_panel", parts, (), None)
    return dict(kind="explore_panel", rules=r, seeds=parts[1], scenarios=scen,
                capped=capped(store, r, {sc: [x["seed"] for x in v["runs"]] for sc, v in scen.items()}))
