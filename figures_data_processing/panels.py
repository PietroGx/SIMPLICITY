"""The panel cache: the aggregations each panel plots, over the clade builds.

Two rules hold everywhere in this file.

1. The simulation is the independent unit. Every interval is a bootstrap over
   SIMULATIONS, never over clades. A percentage is formed inside a simulation and
   then averaged across simulations, so a simulation with 3000 clades does not
   outvote one with 300.

2. Scenarios are never pooled. The five scenarios are a designed pair of
   contrasts -- SOT against HIV_low holds prevalence and moves duration,
   HIV_low against HIV_high holds duration and moves prevalence -- so a
   statistic that averages across them destroys the experiment.
"""
import hashlib, json, os, socket, sys

import numpy as np

import codehash as ch
import compute
import layout
import simplicity.clustering as cl
from experiment import Experiment

SCEN_ORDER = ["control", "SOT", "HIV_low", "HIV_high", "edge_case"]
CELLS = ["ll", "ls", "sl", "ss"]
NBOOT = 2000
SEED = 20261116


def code_hash():
    """This whole file's behaviour. Kept for /api/index to report and as a
    tripwire recorded INSIDE each memo, not for keying one -- see scoped_hash."""
    return ch.files_hash([os.path.abspath(__file__)])


# What each memoised answer actually depends on. `@tag` means "everything that
# tag depends on", so a row built from two panels inherits both.
#
# Explicit, never derived from the call graph. A list that silently misses a
# dependency serves a stale answer under a correct-looking name, which is the
# failure this repo has paid for four times; a list that names a function that
# does not exist raises instead (codehash.names_hash), so the cheap mistake is
# the loud one. A tag with no entry has no key and raises too.
MEMO_DEPS = {
    "p1": ("panel1", "_load_builds", "_build_dir", "classes_for", "class_of",
           "_boot", "_prev", "_dur"),
    "p1c": ("panel1_clades", "_load_builds", "_build_dir", "_prev", "_dur"),
    "p3b": ("panel3_breakouts", "_load_builds", "_build_dir", "_prev", "_dur"),
    "p1h": ("panel1_hosts", "_load_builds", "_build_dir", "_boot", "_prev", "_dur"),
    "p2": ("panel2", "_boot", "_jump_summary", "_violin", "_intensity_ratio"),
    "p3": ("panel3", "_load_builds", "_build_dir", "classes_for", "class_of",
           "emergence_of", "_boot", "_prev", "_dur"),
    "episodes": ("episode_view", "_load_builds", "_build_dir", "emergence_of",
                 "class_of", "_mean_n"),
    "across": ("across", "across_the_set", "values_on_disk", "_load_builds",
               "_build_dir", "_doubling_bins", "_median_per_value", "_median"),
    "across_ci": ("@across", "across_ci", "_across_ci_of", "_boot"),
    "across_size": ("@across", "across_size", "_across_size_of"),
    "daily": ("run_daily", "_daily_series", "_load_builds", "_build_dir"),
}

# Deliberately outside every key, and checked as such by
# figures_data_processing/test_memo_deps_complete.py rather than tolerated silently:
#
#   the caching machinery   decides WHERE an answer is stored, not what it is.
#                           Keying on it would mean every change to how keys
#                           are made discards every memo -- the very thing
#                           scoped_hash exists to stop.
#   the request parsers     clean_params and read_mf produce the `parts` that
#                           are ALREADY in the key, so a change to them shows
#                           up as a different key by itself.
MEMO_INFRA = ("_memo", "write_memo", "_panel_cache_path", "scoped_hash", "_deps",
              "code_hash", "clean_params", "read_mf", "tx_stamp", "_served")

# Module constants no function's source carries. NBOOT and SEED decide every
# interval, so they belong in every key.
_CONSTS = ("NBOOT", "SEED", "SCEN_ORDER", "CELLS")

# Display text, attached by _served on every answer and never memoised or
# keyed: rewording a note neither discards a cache nor is hidden by one.
NOTES = {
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

# Scoped hash -> the value it had before the notes moved out of the panel
# functions (into NOTES), so the memos warmed then stay valid. A real code change
# gives a new hash with no entry here and re-keys as it should.
LEGACY = {
    "5297124c2dc5": "005ed956b867",   # p1
    "0b111e030809": "f135f6adeb5c",   # p1h
    "b4c0186321ca": "bd57dddc47d8",   # p2
    "0163fc8a0d25": "a0606385be42",   # p3
    "ce38af1273d5": "88049222a406",   # across
}

_scoped = {}


def _deps(tag, seen=None):
    """`MEMO_DEPS[tag]` with every `@tag` reference resolved."""
    seen = seen or set()
    if tag in seen:
        return set()
    seen.add(tag)
    out = set()
    for n in MEMO_DEPS[tag]:
        out |= _deps(n[1:], seen) if n.startswith("@") else {n}
    return out


def scoped_hash(tag):
    """The code THIS answer depends on, as an AST digest.

    One whole-file hash meant a change to panel 2 discarded panels 1, 3 and 4,
    `across` and `daily` with it -- about 10,200 memos and an hour of warming
    for an edit that touched none of them. This names only what computes the
    answer, plus compute.py's hash because every one of them reads a clade
    build, plus the constants above.
    """
    if tag not in _scoped:
        consts = repr([(n, globals()[n]) for n in _CONSTS])
        h = ch.names_hash(globals(), _deps(tag),
                          extra=compute.code_hash() + consts)
        _scoped[tag] = LEGACY.get(h, h)
    return _scoped[tag]


def tx_code_hash():
    """What the transmission exporter hashes to RIGHT NOW, so a table stamped by
    older code shows up as such instead of being trusted silently."""
    return ch.published("tx", ch.files_hash([os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                                           "export_transmissions.py")]))


def tx_stamp(store):
    """The transmission table's own identity, for panel 2's key: re-exporting
    it with other code or another seed count must not serve the old answer.
    No mtime: tar keeps whole seconds, so a store warmed on the cluster would
    miss every key after unpacking."""
    f = os.path.join(store, "tx", "index.json")
    if not os.path.exists(f):
        return None
    idx = json.load(open(f))
    return [idx.get("code"), idx.get("counts")]


def _panel_cache_path(store, tag, parts):
    """The panel cache on disk. Keyed by the request and by the code that
    computes THIS answer -- scoped_hash, not the whole file, so editing one
    panel does not discard the others.

    The set of clade builds on disk used to be in this key, because panel 4
    reads every build. It is not any more: panel 4 caches one ROW per build
    instead, so adding a build no longer discards every other panel's answer.
    """
    raw = json.dumps([tag, parts, scoped_hash(tag)], sort_keys=True)
    h = hashlib.sha256(raw.encode()).hexdigest()[:16]
    d = layout.memo_dir(store, tag)
    os.makedirs(d, exist_ok=True)
    return os.path.join(d, f"{tag}_{h}.json")


def _served(tag, out, cached):
    """The answer as served: the current note, then the cache flag, in the
    order the payload always had. A memo from before NOTES carries a note."""
    out.pop("note", None)
    out.pop("cached", None)
    n = NOTES.get(tag)
    if n is not None:
        out["note"] = n(out) if callable(n) else n
    out["cached"] = cached
    return out


def _memo(store, tag, parts, build):
    f = _panel_cache_path(store, tag, parts)
    if os.path.exists(f):
        try:
            with open(f) as fh:
                out = json.load(fh)
            return _served(tag, out, True)
        except Exception:
            pass
    out = build()
    out["cached"] = False
    write_memo(f, out)
    return _served(tag, out, False)


WRITE_FAILS = []    # memo writes that failed in this process; the warm scripts fail on any


def write_memo(f, out):
    """Write a memo atomically, per writer (warm shards on different nodes can
    build the same key). A failed write (disk full, quota) still serves the
    answer, but is warned on stderr and counted in WRITE_FAILS."""
    tmp = f"{f}.{socket.gethostname()}.{os.getpid()}.tmp"
    try:
        with open(tmp, "w") as fh:
            json.dump(out, fh)
        os.replace(tmp, f)
        return True
    except Exception as exc:                                     # noqa: BLE001
        WRITE_FAILS.append(f"{f}: {type(exc).__name__}: {exc}")
        print(f"[memo] NOT SAVED {f}: {type(exc).__name__}: {exc}", file=sys.stderr, flush=True)
        try:
            os.remove(tmp)
        except OSError:
            pass
        return False


def clean_params(q):
    d = dict(compute.DEFAULTS)
    d["window"] = "post"
    for name, cast in (("k", int), ("mt", float), ("win", float),
                       ("prom", float), ("lo", float), ("hi", float)):
        if name in q and q[name] not in (None, ""):
            d[name] = cast(q[name])
    if q.get("window") in compute.WINDOWS:
        d["window"] = q["window"]
    if d["k"] not in (0, 3, 5, 7, 10, 15, 20):
        raise ValueError(f"k={d['k']} is not one of the k values")
    for n in ("prom", "lo", "hi"):
        if not 0.0 <= d[n] <= 1.0:
            raise ValueError(f"{n} out of range")
    if not 0.0 <= d["mt"] <= 1.0:
        raise ValueError("m_T is a fraction of the simulation's own transmissions")
    if not 1.0 <= d["win"] <= 120.0:
        raise ValueError("smoothing window out of range")
    if d["lo"] >= d["hi"]:
        raise ValueError("lo must be below hi")
    return d


def _build_dir(store, p):
    return os.path.join(store, "cache", compute.params_key(p))


def index(store):
    """What exists, and what each scenario's design values are."""
    cache = os.path.join(store, "cache")
    keys = sorted(os.listdir(cache)) if os.path.isdir(cache) else []
    built = []
    for kk in keys:
        f = os.path.join(cache, kk, "index.json")
        if os.path.exists(f):
            try:
                built.append(json.load(open(f)))
            except Exception:
                pass
    tx = os.path.join(store, "tx", "index.json")
    txi = json.load(open(tx)) if os.path.exists(tx) else None
    if txi is not None:
        txi["code_now"] = tx_code_hash()
    return dict(store=store, code=compute.code_hash(), panels_code=code_hash(),
                defaults=dict(compute.DEFAULTS, window="post"),
                builds=built, transmissions=txi, prevalence=prevalence(store),
                scen_order=SCEN_ORDER)


def _load_builds(store, p):
    d = _build_dir(store, p)
    idx_f = os.path.join(d, "index.json")
    if not os.path.exists(idx_f):
        raise FileNotFoundError(compute.params_key(p))
    idx = json.load(open(idx_f))
    out = {}
    for sc in idx["scenarios"]:
        f = os.path.join(d, f"clades_{sc}.json")
        if os.path.exists(f):
            out[sc] = json.load(open(f))["runs"]
    return idx, out


def _boot(vals, lo=2.5, hi=97.5):
    """Percentile bootstrap over simulations. Returns None below 3 simulations: with one or
    two there is no interval to quote, and quoting one would invent precision."""
    v = np.asarray([x for x in vals if x is not None and np.isfinite(x)], float)
    if len(v) < 3:
        return dict(n=int(len(v)),
                    mean=float(v.mean()) if len(v) else None, lo=None, hi=None)
    rng = np.random.default_rng(SEED)
    bs = rng.choice(v, size=(NBOOT, len(v)), replace=True).mean(axis=1)
    return dict(n=int(len(v)), mean=float(v.mean()),
                lo=float(np.percentile(bs, lo)), hi=float(np.percentile(bs, hi)))


def _mean_n(vals):
    """Mean over simulations, no interval: {mean, n}; mean None when n = 0."""
    v = [float(x) for x in vals if x is not None and np.isfinite(x)]
    return dict(mean=float(np.mean(v)) if v else None, n=len(v))


def classes_for(k):
    """Composition classes. `j` means "j of the clade's k defining mutations
    arose in a long shedder". Two classes are not j at all and are labelled:
    `wt` is the founding clade, which has no defining mutations, and `other`
    holds clades whose defining-mutation count is not k -- the segment can
    overshoot, so a handful carry 8 at k=7. Neither is dropped; together with
    0..k they account for every clade, so the classes sum to 100% of a simulation."""
    return [str(j) for j in range(k + 1)] + ["other", "wt"]


def class_of(c, k):
    if c["founding"]:
        return "wt"
    if int(c["ndef"]) != int(k):
        return "other"
    return str(int(c["nlong"]))


def panel1(store, p, mt, burnin):
    """Composition class against frequency AUC.

    Classes are "j long of 7" for j = 0..7, plus `wt` for the founding clade,
    which has zero defining mutations -- its long-born ratio is 0/0 and
    undefined, so it is labelled, never merged into j = 0.
    """
    idx, data = _load_builds(store, p)
    bkey = "burden" if burnin else "burden_all"
    k = int(p["k"])
    classes = classes_for(k)
    out = {}
    for sc in SCEN_ORDER:
        runs = data.get(sc) or []
        per = {c: dict(frac_burden=[], frac_clades=[], per_clade=[])
               for c in classes}
        tot_b, tot_n = [], []
        for r in runs:
            ks = cl.keep_designated_clades(r["clades"])
            tb = sum(c[bkey] for c in ks)
            # no frequency AUC in the window (the simulation never reaches the burn-in):
            # out of every share, so %AUC and %clades average the same simulations
            if not ks or tb <= 0:
                continue
            tn = len(ks)
            tot_b.append(tb)
            tot_n.append(tn)
            byc = {}
            for c in ks:
                byc.setdefault(class_of(c, k), []).append(c)
            for cls in classes:
                sel = byc.get(cls, [])
                b = sum(c[bkey] for c in sel)
                per[cls]["frac_burden"].append(b / tb)
                per[cls]["frac_clades"].append(len(sel) / tn if tn else None)
                per[cls]["per_clade"].append(b / len(sel) if sel else None)
        out[sc] = dict(
            runs=len(tot_b),
            total_burden=_boot(tot_b), total_clades=_boot(tot_n),
            classes={c: {m: _boot(v[m]) for m in
                         ("frac_burden", "frac_clades", "per_clade")}
                     for c, v in per.items()},
            prevalence=_prev(idx, sc), duration=_dur(idx, sc))
    return dict(kind="panel1", params=p, mt=mt, burnin=burnin,
                classes=classes, scenarios=out)


def panel1_clades(store, p, burnin):
    """One point per designated clade: x the share of its defining mutations
    that arose in a long shedder (nlong/ndef), y its share of its simulation's
    frequency AUC. The founding clade has no defining mutations, so x is 0/0; it is
    reported apart, as its frequency-AUC share per simulation, never placed on the x axis."""
    idx, data = _load_builds(store, p)
    bkey = "burden" if burnin else "burden_all"
    out = {}
    for sc in SCEN_ORDER:
        pts, wt, nrun = [], [], 0
        for i, r in enumerate(data.get(sc) or []):
            ks = cl.keep_designated_clades(r["clades"])
            tb = sum(c[bkey] for c in ks)
            if not ks or tb <= 0:
                continue
            nrun += 1
            for c in ks:
                if c["founding"]:
                    wt.append(c[bkey] / tb)
                elif int(c["ndef"]) > 0:
                    pts.append([round(int(c["nlong"]) / int(c["ndef"]), 6),
                                round(c[bkey] / tb, 6), i,
                                int(c["nlong"]), int(c["ndef"])])
        out[sc] = dict(runs=nrun, points=pts, wt=wt,
                       prevalence=_prev(idx, sc), duration=_dur(idx, sc))
    return dict(kind="panel1_clades", params=p, burnin=burnin, scenarios=out,
                cols=["x_long_share", "y_burden_share", "run", "nlong", "ndef"])


def panel1_hosts(store, p, burnin):
    """Share of hosts that are long shedders against share of burden by clade
    origin, per simulation, then bootstrapped over simulations. Origin is x = nlong/ndef:
    founding (no definers), standard (x = 0), mostly_std (0 < x <= 1/2),
    mostly_long (1/2 < x < 1), only_long (x = 1). Hosts are n_long / n_infected from the transmission table.
    Infections split the same way by `ntx` -- every transmission event carrying
    one of the clade's lineages, the starting infected excluded since v2.5.24
    (clustering.transmitted_lineages) -- or by `ntx_post`, those on or after
    the burn-in day, when the build has it (pending patch) and the burn-in is
    excluded."""
    idx, data = _load_builds(store, p)
    bkey = "burden" if burnin else "burden_all"
    tx = os.path.join(store, "tx")
    out = {}
    for sc in SCEN_ORDER:
        f = os.path.join(tx, f"tx_{sc}.json")
        hosts = ({r["seed"]: r["n_long"] / r["n_infected"]
                  for r in json.load(open(f))["runs"] if r["n_infected"]}
                 if os.path.exists(f) else {})
        G = ("founding", "standard", "mostly_std", "mostly_long", "only_long", "any_long")
        per, pin = {g: [] for g in G}, {g: [] for g in G}
        hs = []
        runs = data.get(sc) or []
        nkey = ("ntx_post" if burnin and runs and all(
            "ntx_post" in c for r in runs for c in r["clades"]) else "ntx")
        for r in runs:
            ks = cl.keep_designated_clades(r["clades"])
            tb = sum(c[bkey] for c in ks)
            if not ks or tb <= 0 or r["seed"] not in hosts:
                continue
            tn = sum(int(c[nkey]) for c in ks)
            b = dict.fromkeys(G[:5], 0.0)
            n = dict.fromkeys(G[:5], 0.0)
            for c in ks:
                x = int(c["nlong"]) / int(c["ndef"]) if int(c["ndef"]) else None
                g = ("founding" if c["founding"] or x is None else "standard" if x == 0
                     else "mostly_std" if x <= 0.5 else "mostly_long" if x < 1 else "only_long")
                b[g] += c[bkey] / tb
                if tn:
                    n[g] += int(c[nkey]) / tn
            b["any_long"] = b["mostly_std"] + b["mostly_long"] + b["only_long"]
            n["any_long"] = n["mostly_std"] + n["mostly_long"] + n["only_long"]
            for g in G:
                per[g].append(b[g])
                if tn:
                    pin[g].append(n[g])
            hs.append(hosts[r["seed"]])
        out[sc] = dict(runs=len(hs), hosts=_boot(hs),
                       burden={g: _boot(v) for g, v in per.items()},
                       infections={g: _boot(v) for g, v in pin.items()},
                       infections_window="post" if nkey == "ntx_post" else "whole",
                       prevalence=_prev(idx, sc), duration=_dur(idx, sc))
    return dict(kind="panel1_hosts", params=p, burnin=burnin, scenarios=out)


def _prev(idx, sc):
    m = (idx.get("meta") or {}).get(sc) or {}
    v = m.get("ratio")
    # the config's own `long_shedders_ratio`, a fraction. It was scaled to a
    # percentage here; the studio now converts at the display layer only.
    return None if v is None else float(v)


_prevs = {}


def total_prevalence(shares):
    """Total prevalence over a scenario's simulations: the mean of the
    per-simulation shares and the 2.5-97.5 percentile range OF THE SIMULATIONS
    (their spread, not an interval on the mean); no range below 3."""
    v = np.asarray([x for x in shares if x is not None and np.isfinite(x)], float)
    ok = len(v) >= 3
    return dict(n=int(len(v)), mean=float(v.mean()) if len(v) else None,
                lo=float(np.percentile(v, 2.5)) if ok else None,
                hi=float(np.percentile(v, 97.5)) if ok else None)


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
            runs = json.load(open(tf))["runs"] if os.path.exists(tf) else []
            out[sc] = dict(
                design=m.get("ratio"),
                scope=(None if "onset" not in m else
                       "after_onset" if m["onset"] else "whole"),
                onset=m.get("onset"),
                total=total_prevalence([r["n_long"] / r["n_infected"]
                                        for r in runs if r.get("n_infected")]))
        _prevs[key] = out
    return _prevs[key]


def _with_prevalence(store, out):
    """Per scenario of a served answer: prevalence_scope, onset, prevalence_total.
    Outside every memo, so a re-exported table is never served stale."""
    pv = prevalence(store)
    for sc, d in (out.get("scenarios") or {}).items():
        x = pv.get(sc)
        if isinstance(d, dict) and x:
            d.update(prevalence_scope=x["scope"], onset=x["onset"],
                     prevalence_total=x["total"])
    return out


def _dur(idx, sc):
    m = (idx.get("meta") or {}).get(sc) or {}
    return m.get("duration")


# ------------------------------------------------------------------ panel 2

def panel2(store, burnin):
    """Transmission events by host type. All three claims, from one table."""
    d = os.path.join(store, "tx")
    idx_f = os.path.join(d, "index.json")
    if not os.path.exists(idx_f):
        raise FileNotFoundError("transmissions")
    idx = json.load(open(idx_f))
    import base64
    out = {}
    series = {}
    for sc in idx["scenarios"]:
        runs = json.load(open(os.path.join(d, f"tx_{sc}.json")))["runs"]
        who, cells, inten = [], {c: [] for c in CELLS}, dict(long=[], standard=[])
        # by transmitter type, as individuals_data spells it and fig3 filters it
        jumps = {t: ([], []) for t in ("long_shedder", "standard")}
        has_jump = False
        acc = None
        for r in runs:
            nd = r["n_days"]
            ser = {c: np.frombuffer(base64.b64decode(r[c]), np.uint16).astype(float)
                   for c in CELLS}
            d0 = 0
            if burnin:
                if r["phi"] is None:
                    continue
                d0 = int(np.floor(float(r["phi"])))
            for t, j in (r.get("jumps") or {}).items():
                has_jump = True
                if not j["D"]:
                    continue
                hr = np.frombuffer(base64.b64decode(j["h"]), np.uint16).reshape(nd, j["D"])[d0:].sum(0).astype(np.int64)
                jumps[t][0].append(hr)
                if hr.sum():
                    jumps[t][1].append(float((hr * np.arange(len(hr))).sum() / hr.sum()))
            tot = {c: float(ser[c][d0:].sum()) for c in CELLS}
            all_ev = sum(tot.values())
            if all_ev <= 0:
                continue
            lrow = tot["ll"] + tot["ls"]
            who.append(lrow / all_ev)
            for c in CELLS:
                cells[c].append(tot[c] / all_ev)
            if r["n_long"]:
                inten["long"].append(lrow / r["n_long"])
            if r["n_standard"]:
                inten["standard"].append((tot["sl"] + tot["ss"]) / r["n_standard"])
            # mean per-day curve across simulations, on a common 0..nd axis
            cur = np.vstack([ser[c] for c in CELLS])
            if acc is None:
                acc = np.zeros((4, nd))
                cnt = np.zeros(nd)
            m = min(nd, acc.shape[1])
            acc[:, :m] += cur[:, :m]
            cnt[:m] += 1
        it = {h: _boot(v) for h, v in inten.items()}
        out[sc] = dict(
            runs=len(who),
            who_transmits=_boot(who),
            where=({c: _boot(cells[c]) for c in CELLS}),
            intensity=it,
            intensity_ratio=_intensity_ratio(it),
            jump=({t.split("_")[0]: _jump_summary(*v) for t, v in jumps.items()}
                  if has_jump else None))
        if acc is not None:
            with np.errstate(invalid="ignore", divide="ignore"):
                mean = np.where(cnt > 0, acc / np.maximum(cnt, 1), 0.0)
            series[sc] = dict(days=int(acc.shape[1]),
                              mean={c: np.round(mean[i], 4).tolist()
                                    for i, c in enumerate(CELLS)})
    return dict(kind="panel2", burnin=burnin, cells=CELLS, scenarios=out,
                series=series)


def _jump_summary(hists, means):
    """fig3 row 3's violin data: per-simulation counts by jump, pooled over
    simulations, with np.percentile's quartiles of the pooled events and the
    per-simulation mean bootstrapped over simulations."""
    D = max((len(h) for h in hists), default=0)
    hist = np.zeros(D, np.int64)
    for h in hists:
        hist[:len(h)] += h
    n = int(hist.sum())
    if not n:
        return dict(n=0, runs=len(means), hist=[], q=None, violin=None, mean=_boot(means))
    cum = np.cumsum(hist)
    at = lambda i: int(np.searchsorted(cum, i, side="right"))
    def pct(p):
        x = p / 100 * (n - 1)
        lo, hi = int(np.floor(x)), int(np.ceil(x))
        return float(at(lo) + (at(hi) - at(lo)) * (x - lo))
    return dict(n=n, runs=len(means), hist=hist.tolist(),
                q=[pct(p) for p in (25, 50, 75)], violin=_violin(hist), mean=_boot(means))


def _violin(hist):
    """Gaussian KDE of the pooled events, the page's rule on the full sample: bw =
    population sd * n^-0.2 (0.25 when sd = 0), 81 points from the lowest to the
    highest non-empty value, a density (integrates to 1 before the cut). One
    value only: 81 equal points at it, d = 1 / (0.25 sqrt(2 pi))."""
    v = np.arange(len(hist), dtype=float)
    n = int(hist.sum())
    nz = np.flatnonzero(hist)
    lo, hi = float(nz[0]), float(nz[-1])
    m = (hist * v).sum() / n
    sd = np.sqrt(max(0.0, (hist * v * v).sum() / n - m * m))
    bw = float(sd * n ** -0.2) if sd > 0 else 0.25
    y = lo + (hi - lo) * np.arange(81) / 80
    d = (hist * np.exp(-0.5 * ((y[:, None] - v) / bw) ** 2)).sum(1) / (n * bw * np.sqrt(2 * np.pi))
    return dict(y=y.tolist(), d=d.tolist(), bw=bw, kernel="gauss",
                bw_rule="sd*n^-0.2 (population sd; 0.25 when sd = 0)", n=n, points=81)


def _intensity_ratio(inten):
    """Figure 3's long / standard intensity: a ratio of the two means, no interval."""
    L, S = (inten or {}).get("long"), (inten or {}).get("standard")
    n = min((L or {}).get("n") or 0, (S or {}).get("n") or 0)
    miss = lambda x: not x or x.get("mean") is None
    return dict(ratio=None if miss(L) or miss(S) or not S["mean"] else L["mean"] / S["mean"], n=n)


# ------------------------------------------------------------------ panel 3

def emergence_of(r, ks, mf):
    """{clade: its emergence episode}, after dropping episodes whose peak is
    under `mf` of the viral population.

    The stored `emg` flag is kept whenever it survives, so mf=0 is exactly what
    the build recorded. Only when it is dropped is a replacement chosen, by
    largest amplitude -- compute._episodes's own tie-break, since the clade's
    series is not here to test which episode holds its maximum.
    """
    out = {}
    for e in r["episodes"]:
        if e["c"] not in ks or e["top"] < mf:
            continue
        cur = out.get(e["c"])
        if cur is None or (e["emg"] and not cur["emg"]) or \
           (e["emg"] == cur["emg"] and e["amp"] > cur["amp"]):
            out[e["c"]] = e
    return out


def panel3_breakouts(store, p):
    """Every designated, non-founding clade with its episodes, for the browser
    to find each clade's first sweep over a chosen peak and time it from the
    clade's first appearance. Clades already above trace at the burn-in day
    (`trunc`) are left out: their first appearance is outside the window.
    Per clade: [nlong, ndef, tem, [[a_day, top, amp, days], ...], name]; the
    name matches /api/run_daily's, so the browser can draw one clade's curve."""
    idx, data = _load_builds(store, p)
    out = {}
    for sc in SCEN_ORDER:
        runs = []
        for r in data.get(sc) or []:
            ks = {c["c"]: c for c in cl.keep_designated_clades(r["clades"])
                  if not c["founding"] and int(c["ndef"]) > 0 and not c["trunc"]}
            eps = {}
            for e in r["episodes"]:
                if e["c"] in ks:
                    eps.setdefault(e["c"], []).append(
                        [e["a_day"], e["top"], e["amp"], e["days"]])
            runs.append(dict(seed=r["seed"], phi=r["phi"], end=r["end"], clades=[
                [int(c["nlong"]), int(c["ndef"]), round(float(c["tem"]), 2),
                 sorted(eps.get(ci, [])), str(c.get("name", ""))]
                for ci, c in ks.items()]))
        out[sc] = dict(runs=runs, prevalence=_prev(idx, sc), duration=_dur(idx, sc))
    return dict(kind="panel3_breakouts", params=p, scenarios=out)


def panel3(store, p, mt, mf=0.0):
    """Emergence speed and latency.

    The emergence episode is the one containing the clade's highest frequency.
    A clade already rising at the burn-in day keeps its rise time and loses its
    latent interval, so the two metrics have DIFFERENT denominators and both
    counts are reported.
    """
    idx, data = _load_builds(store, p)
    out = {}
    for sc in SCEN_ORDER:
        runs = data.get(sc) or []
        rise, lat, nrise, nlat, ntrunc, nbefore, ncens = [], [], [], [], [], [], []
        by_cls_rise, by_cls_lat = {}, {}
        for r in runs:
            ks = {c["c"]: c for c in cl.keep_designated_clades(r["clades"])}
            emg = emergence_of(r, ks, mf)
            rr, ll = [], []
            # per class, WITHIN this simulation: the simulation is the independent
            # unit, so a class's value is its mean over this simulation's clades and
            # the interval bootstraps those. Pooling clades across simulations instead
            # treated 329 clades as 329 independent draws against 50 simulations,
            # narrowing the band by about 2.6x and letting a simulation with many
            # clades outvote one with few.
            rr_cls, ll_cls = {}, {}
            ntr = nbef = 0
            for ci, e in emg.items():
                c = ks[ci]
                rr.append(e["days"])
                j = class_of(c, p["k"])
                rr_cls.setdefault(j, []).append(e["days"])
                if c["trunc"]:
                    # already circulating when the window opened, so its first
                    # appearance is outside it: the rise stands, the latency
                    # cannot be measured
                    ntr += 1
                    continue
                v = e["a_day"] - c["tem"]
                if v >= 0:
                    ll.append(v)
                    ll_cls.setdefault(j, []).append(v)
                else:
                    # the emergence episode appears to start before the clade
                    # does. Counted, because it is the third reason a latency
                    # is missing and nothing reported it.
                    nbef += 1
            if rr:
                rise.append(float(np.mean(rr)))
                nrise.append(len(rr))
                # the three counts over the SAME simulations as `runs`, so they
                # reconcile: n_with_rise = n_with_latency + n_truncated +
                # n_latency_before_start. ntrunc used to be appended for every
                # simulation, including simulations contributing to neither estimate, which
                # made HIV_high's counts sum past its own total.
                ntrunc.append(ntr)
                nbefore.append(nbef)
                # still high when the record ends: the rise is observed, the
                # peak is a lower bound (clade_preprocess.episodes_of)
                ncens.append(sum(1 for e in emg.values() if e.get("cens")))
            if ll:
                lat.append(float(np.mean(ll)))
                nlat.append(len(ll))
            for j, v in rr_cls.items():
                by_cls_rise.setdefault(j, []).append(float(np.mean(v)))
            for j, v in ll_cls.items():
                by_cls_lat.setdefault(j, []).append(float(np.mean(v)))
        out[sc] = dict(
            runs=len(rise),
            rise_days=_boot(rise), latent_days=_boot(lat),
            n_with_rise=int(sum(nrise)), n_with_latency=int(sum(nlat)),
            n_truncated=int(sum(ntrunc)),
            n_latency_before_start=int(sum(nbefore)),
            n_censored=int(sum(ncens)),
            by_class_rise={j: _boot(v) for j, v in sorted(by_cls_rise.items())},
            by_class_latent={j: _boot(v) for j, v in sorted(by_cls_lat.items())},
            prevalence=_prev(idx, sc), duration=_dur(idx, sc))
    return dict(kind="panel3", params=p, mt=mt, scenarios=out)


def _median(v):
    v = sorted(x for x in v if x is not None)
    if not v:
        return None
    m = len(v) // 2
    return v[m] if len(v) % 2 else (v[m - 1] + v[m]) / 2.0



# ------------------------------------------------------------------ dispatch

def panel1_cached(store, p, mt, burnin):
    """Panel 1 through the cache."""
    return _memo(store, "p1", [p, mt, burnin],
                 lambda: panel1(store, p, mt, burnin))


def panel3_cached(store, p, mt, mf=0.0):
    return _memo(store, "p3", [p, mt, mf], lambda: panel3(store, p, mt, mf))


def read_mf(q):
    """m_F: the smallest peak frequency an episode must reach to be counted.

    A READ parameter, like the burn-in toggle: episodes are stored, so moving
    it filters an existing build instead of naming a new one. 0 counts every
    episode, which is what the build recorded.
    """
    mf = float(q.get("mf", 0.0))
    if not 0.0 <= mf <= 1.0:
        raise ValueError("m_F is a fraction of the viral population")
    return mf


def panel(store, q):
    return _with_prevalence(store, _panel(store, q))


def _panel(store, q):
    which = q.get("n", "1")
    mt = float(q.get("mt", compute.DEFAULTS["mt"]))
    if not 0.0 <= mt <= 1.0:
        raise ValueError("m_T is a fraction of the simulation's transmissions")
    burnin = str(q.get("burnin", "1")) not in ("0", "false", "")
    mf = read_mf(q)
    if which == "3b":
        p = clean_params(q)
        return _memo(store, "p3b", [p], lambda: panel3_breakouts(store, p))
    if which == "1h":
        p = clean_params(q)
        return _memo(store, "p1h", [p, mt, burnin, tx_stamp(store)],
                     lambda: panel1_hosts(store, p, burnin))
    if which == "1c":
        p = clean_params(q)
        return _memo(store, "p1c", [p, mt, burnin],
                     lambda: panel1_clades(store, p, burnin))
    if which == "2":
        return _memo(store, "p2", [burnin, tx_stamp(store)], lambda: panel2(store, burnin))
    p = clean_params(q)
    if which == "1":
        return panel1_cached(store, p, mt, burnin)
    if which == "3":
        return panel3_cached(store, p, mt, mf)
    raise ValueError(f"no panel {which}")


def episode_view(store, q):
    """Page 2: what the current episode rules produce, per scenario, plus a
    sample of clade trajectories' episode structure for eyeballing."""
    p = clean_params(q)
    mt = float(q.get("mt", compute.DEFAULTS["mt"]))
    mf = read_mf(q)
    idx, data = _load_builds(store, p)
    out = {}
    for sc in idx["scenarios"]:
        runs = data.get(sc) or []
        rates, rise, n_rise, n_eps = [], [], 0, 0
        for r in runs:
            ks = {c["c"]: c for c in cl.keep_designated_clades(r["clades"])}
            eps = [e for e in r["episodes"]
                   if e["c"] in ks and e["top"] >= mf]
            if ks:
                rates.append(len(eps) / len(ks))
            d = [e["days"] for e in eps if e["emg"]]
            if d:
                rise.append(float(np.mean(d)))
            n_rise += len(d)
            n_eps += len(eps)
        out[sc] = dict(runs=len(runs),
                       episodes_per_clade=_mean_n(rates),
                       emergence_rise_days=_mean_n(rise),
                       n_episodes=n_eps, n_rise_clades=n_rise)
    return dict(kind="episodes", bands=False, params=p, mt=mt, scenarios=out,
                counts=idx.get("counts"), failed=idx.get("failed"))


# ------------------------------------------------- the inspection endpoints

RUNS_DIR = "runs"

# The m_T axis of the build grid, from compute so the sweep driver and the
# panels cannot disagree about which values exist. Clade sizes stay in doubling
# bins, as the artifact drew them.
MT_VALUES = compute.MT_VALUES
ACROSS_METRICS = ["clades", "singleton_frac", "median_size", "max_div",
                  "never_tx_frac"]


_TX_RUNS = {}


def _tx_runs(store, sc):
    """{seed: (phi, end)} from the transmission table, memoised on its mtime."""
    f = os.path.join(store, "tx", f"tx_{sc}.json")
    if not os.path.exists(f):
        return {}
    key = (f, os.stat(f).st_mtime_ns)
    if key not in _TX_RUNS:
        _TX_RUNS[key] = {r["seed"]: (r.get("phi"), r.get("end"))
                         for r in json.load(open(f))["runs"]}
    return _TX_RUNS[key]


def run_index(store):
    """Which simulations the per-seed export holds, and each one's burn-in day.

    The burn-in comes from this index rather than being re-derived, because the
    exporter took it from `fig2_preprocess_data.phi_day` -- the same function
    the clade pass and the figure use. Re-deriving it here would be a second
    answer to a question that already has one.
    """
    f = os.path.join(store, RUNS_DIR, "index.json")
    if not os.path.exists(f):
        raise FileNotFoundError("the per-seed export (runs/) is not present")
    idx = json.load(open(f))
    by_scen = {}
    for s in idx.get("seeds", []):
        by_scen.setdefault(s["scenario"], []).append(
            dict(seed=s["seed"], phi=s.get("phi"), end=s.get("end")))
    # exports before v2.6.8 wrote no burn-in: the transmission table has it,
    # from the same burnin.phi_day
    for sc, v in by_scen.items():
        if all("end" in s for s in idx["seeds"] if s["scenario"] == sc):
            continue
        tx = _tx_runs(store, sc)
        for r in v:
            r["phi"], r["end"] = tx.get(r["seed"], (None, None))
    for v in by_scen.values():
        v.sort(key=lambda r: r["seed"])
    return dict(scenarios=by_scen,
                thresholds=idx.get("thresholds", []),
                n_times=idx.get("n_times"),
                counts={k: len(v) for k, v in by_scen.items()})


def run_file(store, q):
    """One simulation's packed arrays, with its burn-in day attached.

    The arrays are passed through untouched: the browser decodes them and
    rebuilds clade membership from `starts`, which is the clustering's own
    decision rather than an approximation of it.
    """
    scen = q.get("scenario") or SCEN_ORDER[0]
    if scen not in SCEN_ORDER:
        raise ValueError(f"unknown scenario {scen!r}")
    ri = run_index(store)
    runs = ri["scenarios"].get(scen) or []
    if not runs:
        raise FileNotFoundError(f"no exported simulations for {scen}")
    i = int(q.get("seed", 0))
    if not 0 <= i < len(runs):
        raise ValueError(f"seed index {i} outside 0..{len(runs) - 1} for {scen}")
    rec = runs[i]
    f = os.path.join(store, RUNS_DIR, f"{scen}__{rec['seed']}.json")
    if not os.path.exists(f):
        raise FileNotFoundError(os.path.basename(f))
    obj = json.load(open(f))
    obj["phi"] = rec["phi"]
    obj["end"] = rec["end"]
    obj["seed_index"] = i
    return obj


def _doubling_bins(sizes):
    """Clade sizes as a histogram over doubling bins: 1, 2-3, 4-7, 8-15, ...
    A linear axis is useless here -- most clades hold one lineage and the
    largest hold thousands."""
    out = {}
    for n in sizes:
        b = 0 if n <= 1 else int(n).bit_length() - 1
        out[b] = out.get(b, 0) + 1
    return [dict(bin=b, lo=1 << b, hi=(1 << (b + 1)) - 1, n=out[b])
            for b in sorted(out)]


def across_the_set(store, p):
    """The clustering's shape along the m_T axis of the build grid.

    This is the across-the-set tab's data. The artifact drew it from a
    precomputed (seed x k x m) grid, `runs/formation.json`; it reads clade
    builds instead so that one definition answers everywhere, and it keeps that
    grid's values so the axes are unchanged.

    Until v2.5.5 it swept them by FILTERING one build, which was right
    while the studio designated on divergence and dropped clades under m_T.
    Under rule B, m_T is part of designation: each value is a different
    partition, not the same one filtered, so each needs its own build. A
    value with no build on disk is reported as missing rather than guessed --
    `figures_data_processing/slurm_precompute.sh` is what fills the grid.

    m_T = 0 means no transmission minimum, so it is the value where the
    definition is divergence alone. Above it a clade had to have transmitted,
    though a designated clade can still carry no transmissions OF ITS OWN once
    its descendants have split off, which is why `never_tx_pct` is reported at
    every value.
    """
    out = {sc: dict(runs=0, seeds={}, size_bins=[], median=[])
           for sc in SCEN_ORDER}
    values_present, values_missing = [], []
    sizes_by_value = {sc: [] for sc in SCEN_ORDER}

    for m in MT_VALUES:
        try:
            idx, data = _load_builds(store, dict(p, mt=m))
        except Exception:
            values_missing.append(m)
            continue
        values_present.append(m)
        for sc in SCEN_ORDER:
            sizes_by_value[sc].append([])
            for r in (data.get(sc) or []):
                kept = cl.keep_designated_clades(r["clades"])
                n = len(kept)
                nlin = np.array([c["nlin"] for c in kept], float)
                ntx = np.array([c["ntx"] for c in kept], float)
                mdiv = np.array([c.get("max_div", 0) for c in kept], float)
                sizes_by_value[sc][-1].extend(nlin.tolist())
                out[sc]["seeds"].setdefault(r["seed"], dict(
                    seed=r["seed"], per_value=[], n_tx_run=r["n_tx_run"],
                    run_max_div=int(r.get("max_div", 0))))
                out[sc]["seeds"][r["seed"]]["per_value"].append(dict(
                    m=m, clades=n,
                    singleton_frac=float((nlin <= 1).sum() / max(n, 1)),
                    median_size=float(np.median(nlin)) if n else 0.0,
                    max_div=float(mdiv.max()) if n else 0.0,
                    never_tx_frac=float((ntx <= 0).sum() / max(n, 1)),
                ))

    for sc in SCEN_ORDER:
        series = list(out[sc]["seeds"].values())
        out[sc] = dict(runs=len(series), seeds=series,
                       size_bins=[_doubling_bins(z) for z in sizes_by_value[sc]],
                       median=_median_per_value(series, values_present))
    return dict(kind="across", params=p, values=values_present,
                values_missing=values_missing, values_full=MT_VALUES,
                metrics=ACROSS_METRICS, scenarios=out)


def _median_per_value(series, values=None):
    """The median across simulations at each m_T value, for the bold line the artifact drew
    over the faint per-seed ones. Median over SIMULATIONS, never over clades."""
    if not series:
        return []
    out = []
    for j, m in enumerate(values if values is not None else MT_VALUES):
        row = dict(m=m)
        for key in ACROSS_METRICS:
            vals = [s["per_value"][j][key] for s in series
                    if j < len(s["per_value"])]
            row[key] = float(np.median(vals)) if vals else 0.0
        row["n"] = len(series)
        out.append(row)
    return out


def values_on_disk(store, p):
    """Which m_T values of this (k, win, prom) have a build, cheaply.

    The answer is part of the across-the-set memo key: the tab now reads one
    build per value, so a newly built one has to invalidate it. Panel 4 had the
    same problem and solved it by caching per row; there is one answer here, so
    the key carries the set instead.
    """
    return [m for m in MT_VALUES
            if os.path.isdir(_build_dir(store, dict(p, mt=m)))]


def across(store, q):
    """The across-the-set answer, memoised like a panel: it reads one clade
    build per m_T value, tens of MB of JSON each, so it must not be recomputed
    per redraw."""
    p = clean_params(q)
    present = values_on_disk(store, p)
    return _memo(store, "across", [p, present],
                 lambda: across_the_set(store, p))


def _across_ci_of(a):
    """S6's band: _boot over the simulations' values at each m_T, one metric at
    a time. A simulation without that value is skipped, not counted as zero."""
    out = {}
    for sc, d in a["scenarios"].items():
        out[sc] = {}
        for key in a["metrics"]:
            out[sc][key] = [dict(m=m, **_boot(
                [v[key] for s in d["seeds"] for v in s["per_value"] if v["m"] == m]))
                for m in a["values"]]
    return dict(kind="across_ci", params=a["params"], values=a["values"],
                scenarios=out)


def across_ci(store, q):
    """The across answer's confidence band, built from that answer so the two
    cannot disagree, and memoised on the same key."""
    p = clean_params(q)
    present = values_on_disk(store, p)
    return _memo(store, "across_ci", [p, present],
                 lambda: _across_ci_of(across(store, q)))


def _across_size_of(a):
    """The m_T tab's clade-size curve and its "what is left" table. survival: at
    each doubling bin from 0 to the largest over every scenario and value, the
    percentage of clades in that bin and above. left: per value, the median row's
    clades, as a percentage of ref_m's (the first value on disk) and its singleton
    percentage. ref: ref_m and its median row's clades, kept_pct's denominator
    (null for an unbuilt scenario)."""
    vals = a["values"]
    ref_m = vals[0] if vals else None
    top = max((b["bin"] for d in a["scenarios"].values() for sb in d["size_bins"] for b in sb), default=0)
    out = {}
    for sc, d in a["scenarios"].items():
        surv = []
        for m, sb in zip(vals, d["size_bins"]):
            if not sb:
                continue
            per = {b["bin"]: b["n"] for b in sb}
            tot, cum, bins = sum(per.values()), 0, []
            for b in range(top + 1):
                bins.append(dict(bin=b, lo=1 << b, share_pct=100 * (1 - cum / max(tot, 1))))
                cum += per.get(b, 0)
            surv.append(dict(m=m, bins=bins))
        med = d["median"]
        ref = med[0]["clades"] if med else 0
        left = [dict(m=r["m"], clades=r["clades"], kept_pct=100 * r["clades"] / max(ref, 1),
                     singleton_pct=100 * r["singleton_frac"]) for r in med]
        out[sc] = dict(survival=surv, left=left,
                       ref=dict(m=ref_m, clades=med[0]["clades"]) if med else None)
    return dict(kind="across_size", params=a["params"], values=vals, ref_m=ref_m, scenarios=out)


def across_size(store, q):
    """The m_T tab's size curve and table, built from the across answer and
    memoised on its key, as across_ci."""
    p = clean_params(q)
    present = values_on_disk(store, p)
    return _memo(store, "across_size", [p, present],
                 lambda: _across_size_of(across(store, q)))


# read by nothing: the experiment is Experiment.of(store); kept for callers that still set them
EXP_NUM = 1
EXP_NAME = compute.EXP_NAME


def _daily_series(exp, k, scen, seed, mt):
    """One simulation's per-clade DAILY trajectories, memoised.

    Keyed on only what the clustering depends on -- k, the simulation, m_T -- so moving
    the smoothing window or the prominence bar does not re-cluster. The whole
    record is served and the caller slices it, which is why `window` is not in
    the key.
    """
    def build():
        ssod = compute.ssod_for(scen, seed, exp.stamp, exp.name)
        if ssod is None:
            raise FileNotFoundError(f"no simulation output for {scen}/{seed}")
        # m_T must be in the params, not only in the argument: run_context
        # designates under rule B from p["mt"], and leaving it out silently
        # designated on divergence alone -- 199 groups where the build has 10
        payload, err = compute.run_daily(
            ssod, dict(k=k, mt=mt, window="all"), mt)
        if err:
            raise RuntimeError(err)
        return payload

    return _memo(exp.store, "daily", [k, scen, seed, mt], build)


def run_daily(store, q):
    """One simulation's per-clade daily trajectories AND its episodes, for the Sweep
    time tab.

    Two things used to go wrong here. The tab drew its episodes from runs/,
    which samples about every 9.2 days, while panel 3 measured on the daily
    record -- two numbers for one definition. And the browser carried its own
    reimplementation of scipy's prominence test, which chose a different
    trough: on HIV_high seed 0 Clade_0.366.5.11 it started the episode at index
    496 where compute.py starts it at 600, a 71-day difference in the rise.

    So the episodes are measured HERE, by the same `compute.episodes_of` and
    `compute.rise_of` the clade build calls, and the browser draws what it is
    given. The series is memoised on the clustering alone, so a slider move
    costs a peak-finding pass over a few hundred points, not a re-cluster.
    """
    p = clean_params(q)
    scen = q.get("scenario") or SCEN_ORDER[0]
    if scen not in SCEN_ORDER:
        raise ValueError(f"unknown scenario {scen!r}")
    idx, data = _load_builds(store, p)
    runs = data.get(scen) or []
    if not runs:
        raise FileNotFoundError(f"{scen} is not in this build")
    i = int(q.get("seed", 0))
    if not 0 <= i < len(runs):
        raise ValueError(f"seed index {i} outside 0..{len(runs) - 1}")
    seed = runs[i]["seed"]
    mt = float(q.get("mt", compute.DEFAULTS["mt"]))
    mf = read_mf(q)
    burnin = str(q.get("burnin", "1")) not in ("0", "", "false", "False")

    ser = _daily_series(Experiment.of(store), int(p["k"]), scen, seed, mt)
    # first appearance and truncation from the build, for the breakout metric;
    # added here rather than in compute.run_daily so the daily memos stand
    bc = {str(c.get("name", "")): c for c in runs[i]["clades"]}
    t_all = np.asarray(ser["t"], float)
    phi = ser.get("phi")
    j0 = 0
    if burnin and phi is not None:
        j0 = int(np.searchsorted(t_all, float(phi), side="left"))
    t = t_all[j0:]

    out = []
    for c in ser["clades"]:
        y = np.asarray(c["y"], float)[j0:]
        bld = bc.get(str(c.get("name", "")), {})
        rec = dict(c, y=c["y"], j0=j0, eps=[], main=None, h=0.0,
                   peak=float(y.max()) if len(y) else 0.0,
                   tem=bld.get("tem"), trunc=bool(bld.get("trunc", False)))
        if len(t) >= 3:
            ys = compute.smooth(y, t, float(p["win"]))
            h, eps = compute.episodes_of(ys, float(p["prom"]))
            rs = [dict(r, cens=c) for r, c in
                  ((compute.rise_of(ys, t, a, b, float(p["lo"]), float(p["hi"])), c)
                   for a, b, c in eps) if r is not None]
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
                rec["eps"] = [dict(a=int(r["a"]), b=int(r["b"]),
                                   ia=int(r["ia"]), ib=int(r["ib"]),
                                   days=round(float(r["days"]), 4),
                                   amp=round(float(r["amp"]), 6),
                                   top=round(float(r["top"]), 6),
                                   emg=bool(r is emg),
                                   cens=bool(r["cens"])) for r in rs]
                rec["main"] = next(j for j, r in enumerate(rs) if r is emg)
        out.append(rec)

    return dict(kind="run_daily", params=p, scenario=scen, seed_index=i,
                seed=seed, mt=mt, burnin=bool(burnin), j0=j0,
                t=ser["t"], phi=phi, end=ser.get("end"),
                n_tx_run=ser.get("n_tx_run"), n_groups=ser.get("n_groups"),
                n_kept=ser.get("n_kept"), capped=ser.get("capped"),
                clades=out)


def build_run(store, q):
    """The clade build's own record for ONE simulation: its clades and its episodes,
    exactly as the pass wrote them.

    Added for check_episodes.js (now SIMPLICITY-suite tools/studio/checks), which pins the browser's episode
    detection to compute.py's. Every other endpoint aggregates, so there was no
    way to compare the two implementations simulation by simulation -- and an aggregate can
    agree while the per-clade numbers do not.
    """
    p = clean_params(q)
    scen = q.get("scenario") or SCEN_ORDER[0]
    if scen not in SCEN_ORDER:
        raise ValueError(f"unknown scenario {scen!r}")
    idx, data = _load_builds(store, p)
    runs = data.get(scen) or []
    if not runs:
        raise FileNotFoundError(f"{scen} is not in this build")
    i = int(q.get("seed", 0))
    if not 0 <= i < len(runs):
        raise ValueError(f"seed index {i} outside 0..{len(runs) - 1}")
    r = runs[i]
    return dict(kind="build_run", params=p, scenario=scen, seed_index=i, run=r)
