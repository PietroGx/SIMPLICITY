#!/usr/bin/env python3
"""Derived values (views.py) and what the records keep for them. Made-up clade
builds and a made-up transmission table in a throwaway directory, then the
refactoring fixture's answers on a scratch copy of its store:

  sims      p1, p1h and p3 keep per-simulation values (`sims`): every
            statistic of the record is recomputed from them alone, exactly;
            a simulation left out of the statistics is still listed
  across    the across answer aggregated from across_rows records is byte for
            byte v2.7.18's across_the_set on the same made-up builds, whose
            seed sets differ between m_T values; a simulation without clades
            is a row with clades = 0; across_ci and across_size read the rows
  served    no served answer holds `sims`; a record that holds a note or a
            cached flag is served with the current ones
  wording   on the fixture, no saved record holds any wording of views.py, nor
            the request's rules; the served answers carry them (the pins)

    python -I figures_data_processing/test_views.py [--keep]
"""
import argparse, glob, importlib.util, json, os, random, shutil, subprocess, sys, tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path[:0] = [HERE, ROOT]
import test_fixture_answers as tfa                                # noqa: E402
import storefile as sf                                             # noqa: E402

os.environ.update(SIMPLICITY_SMOKE="1", SIMPLICITY_EXPERIMENT_SETTINGS=tfa.SETTINGS)
SCRATCH = os.path.join(tfa.FIXTURE, "test_views_scratch")
BEFORE = "f455d64"        # v2.7.18: across was one record kind over every build of its set
ok = fail = 0


def check(cond, what):
    global ok, fail
    ok, fail = ok + bool(cond), fail + (not cond)
    print(f"  {'ok  ' if cond else 'FAIL'} {what}", flush=True)


# ------------------------------------------------------------------ made-up builds

def made_up_run(rng, seed, k=7, empty=False):
    """One simulation of a clade build: a founding clade and designated or
    undesignated groups with episodes; empty: no clade at all."""
    clades, eps = [], []
    for c in range(0 if empty else rng.randrange(2, 9)):
        founding = c == 0
        ndef = 0 if founding else rng.choice([0, k, k, k, k + 1])
        clades.append(dict(c=c, name=f"test_clade_{c}", founding=founding, ndef=ndef,
                           nlong=0 if not ndef else rng.randrange(0, ndef + 1),
                           ntx=rng.randrange(0, 40), ntx_post=rng.randrange(0, 20),
                           tem=round(rng.uniform(0, 200), 3), trunc=rng.random() < 0.2,
                           burden=round(rng.uniform(0, 30), 4), burden_all=round(rng.uniform(0, 60), 4),
                           nlin=rng.choice([1, 1, 2, 3, 9, 40, 700]), max_div=rng.randrange(0, 30)))
        for e in range(rng.randrange(0, 3)):
            top = round(rng.uniform(0.01, 0.9), 5)
            eps.append(dict(c=c, a_day=round(rng.uniform(0, 300), 2), days=round(rng.uniform(5, 90), 2),
                            amp=round(top * rng.uniform(0.3, 1), 5), top=top, emg=e == 0, cens=rng.random() < 0.2))
    return dict(seed=seed, phi=40.0, end=365.0, n_tx_run=rng.randrange(50, 500),
                max_div=max((c["max_div"] for c in clades), default=0), clades=clades, episodes=eps)


def made_up_builds(panels, n=7):
    """{m_T: (index, {scenario: runs})}: n simulations a scenario; at the first
    m_T value two seeds are missing, one scenario has no file, one simulation
    has no clades and one no frequency AUC; one m_T value has no build."""
    rng = random.Random(20261216)
    out = {}
    for m in panels.MT_VALUES:
        if m == 0.05:
            continue
        data = {}
        for sc in panels.SCEN_ORDER[:-1]:
            seeds = [f"test_seed_{i:04d}" for i in range(n) if not (m == 0.0 and i in (1, 4))]
            data[sc] = [made_up_run(rng, s, empty=(i == 2 and sc == "SOT")) for i, s in enumerate(seeds)]
            for c in data[sc][-1]["clades"]:
                c["burden"] = 0.0
        out[m] = (dict(scenarios=list(data), meta={sc: dict(ratio=0.01, duration=90) for sc in data}), data)
    return out


def with_builds(panels, builds):
    """panels._load_builds and _build_content answering from `builds`."""
    def load(store, p):
        if p["mt"] not in builds:
            raise FileNotFoundError("test: no build")
        return builds[p["mt"]]
    panels._load_builds = load
    panels._build_content = lambda store, p: load(store, p) and f"test_{p['mt']:g}"


def sims_cases(top):
    print("sims (the per-simulation values behind p1, p1h, p3):")
    import panels
    real = panels._load_builds, panels._build_content
    builds = made_up_builds(panels)
    with_builds(panels, builds)
    p = panels.clean_params({"k": "7", "mt": "0.01"})
    store = os.path.join(top, "test_views_store")
    os.makedirs(os.path.join(store, "tx"))
    rng = random.Random(7)
    for sc in panels.SCEN_ORDER[:-1]:
        with open(os.path.join(store, "tx", f"tx_{sc}.json"), "w") as fh:
            json.dump(dict(runs=[dict(seed=f"test_seed_{i:04d}", n_long=rng.randrange(1, 9), n_infected=100 + i)
                                 for i in range(7) if i != 5]), fh)
    B = panels._boot
    try:
        for burnin in (True, False):
            a = panels.panel1(store, p, 0.01, burnin)
            bad = []
            for sc, d in a["scenarios"].items():
                s = d["sims"]
                kept = [x for x in s if x["classes"] is not None]
                cls = lambda x, c: x["classes"].get(c, [0, 0])
                want = dict(runs=len(kept), total_burden=B([x["burden"] for x in kept]),
                            total_clades=B([x["clades"] for x in kept]),
                            classes={c: dict(frac_burden=B([cls(x, c)[0] / x["burden"] for x in kept]),
                                             frac_clades=B([cls(x, c)[1] / x["clades"] for x in kept]),
                                             per_clade=B([cls(x, c)[0] / cls(x, c)[1] if cls(x, c)[1] else None
                                                          for x in kept]))
                                     for c in a["classes"]})
                if any(d[x] != want[x] for x in want) or len(s) != len(builds[0.01][1].get(sc) or []):
                    bad.append(sc)
            left = sum(x["classes"] is None for d in a["scenarios"].values() for x in d["sims"])
            n3 = sum(d["total_burden"]["lo"] is not None for d in a["scenarios"].values())
            check(not bad and left == (5 if burnin else 1) and n3 >= 4, f"p1 burnin={burnin}: runs, total_burden, total_clades and every "
                  f"class's three bands recomputed from sims, exactly; {left} simulations left out are listed; "
                  f"{n3} scenarios have an interval" + (f"; DIFFER {bad}" if bad else ""))

            a = panels.panel1_hosts(store, p, burnin)
            bad = []
            G = ("founding", "standard", "mostly_std", "mostly_long", "only_long")
            for sc, d in a["scenarios"].items():
                kept = [x for x in d["sims"] if x["burden"] is not None]
                inf = [x["infections"] for x in kept if x["infections"] is not None]
                any_long = lambda v: v[2] + v[3] + v[4]
                want = dict(runs=len(kept), hosts=B([x["hosts"] for x in kept]),
                            burden=dict({g: B([x["burden"][i] for x in kept]) for i, g in enumerate(G)},
                                        any_long=B([any_long(x["burden"]) for x in kept])),
                            infections=dict({g: B([v[i] for v in inf]) for i, g in enumerate(G)},
                                            any_long=B([any_long(v) for v in inf])))
                if any(d[x] != want[x] for x in want):
                    bad.append(sc)
            left = sum(x["burden"] is None for d in a["scenarios"].values() for x in d["sims"])
            check(not bad and left >= 4, f"p1h burnin={burnin}: hosts, burden and infections by origin recomputed "
                  f"from sims, exactly; {left} simulations left out are listed (no AUC, no clade, or no row in "
                  f"the transmission table)" + (f"; DIFFER {bad}" if bad else ""))
        for mf in (0.0, 0.2):
            a = panels.panel3(store, p, 0.01, mf)
            bad = []
            for sc, d in a["scenarios"].items():
                s = d["sims"]
                r = [x for x in s if x["rise"] is not None]
                by = lambda f: {j: B([x[f][j] for x in s if j in x[f]]) for j in sorted({j for x in s for j in x[f]})}
                want = dict(runs=len(r), rise_days=B([x["rise"] for x in r]),
                            latent_days=B([x["latent"] for x in s if x["latent"] is not None]),
                            n_with_rise=sum(x["n_with_rise"] for x in s),
                            n_with_latency=sum(x["n_with_latency"] for x in s),
                            n_truncated=sum(x["n_truncated"] for x in r),
                            n_latency_before_start=sum(x["n_latency_before_start"] for x in r),
                            n_censored=sum(x["n_censored"] for x in r),
                            by_class_rise=by("by_class_rise"), by_class_latent=by("by_class_latent"))
                if any(d[x] != want[x] for x in want) or list(d["by_class_rise"]) != list(want["by_class_rise"]):
                    bad.append(sc)
            n = sum(d["n_with_rise"] for d in a["scenarios"].values())
            check(not bad and n > 20, f"p3 m_F={mf}: rise, latency, the five counts and the per-class bands "
                  f"recomputed from sims, exactly ({n} clades with a rise)" + (f"; DIFFER {bad}" if bad else ""))
        out = panels._served("p1", json.loads(json.dumps(panels.panel1(store, p, 0.01, True))), False)
        check(not any("sims" in d for d in out["scenarios"].values()) and list(out)[-2:] == ["note", "cached"],
              "served: no scenario holds sims; note and cached last")
        old = panels._served("p3", dict(kind="panel3", note="test old wording", cached=True, scenarios={}), False)
        check(old["note"] == panels.NOTES["p3"] and old["cached"] is False,
              "a record holding a note and a cached flag is served with the current ones")
    finally:
        panels._load_builds, panels._build_content = real
    return builds


def across_cases(top, builds):
    print("across (rows per clade build, aggregated on request):")
    import kinds, panels, records
    src = subprocess.run(["git", "-C", ROOT, "show", f"{BEFORE}:figures_data_processing/panels.py"],
                         capture_output=True, text=True, check=True).stdout
    f = os.path.join(top, "test_views_panels_before.py")
    with open(f, "w") as fh:
        fh.write(src)
    spec = importlib.util.spec_from_file_location("test_views_panels_before", f)
    before = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(before)
    real = panels._load_builds, panels._build_content
    with_builds(panels, builds)
    before._load_builds = panels._load_builds
    store = os.path.join(top, "test_views_across_store")
    p = panels.clean_params({"k": "7", "mt": "0.01"})
    try:
        want = before.across_the_set(store, p)
        got = panels.across(store, {"k": "7", "mt": "0.01"})
        note, cached = got.pop("note"), got.pop("cached")
        check(json.dumps(got) == json.dumps(want), f"panels.across from {len(got['values'])} across_rows records is "
              f"byte for byte {BEFORE}'s across_the_set: seeds first seen at different m_T values, "
              f"{got['values_missing']} not built, a scenario without a file")
        check(cached is False and "1 of 7 values are not built yet" in note
              and panels.across(store, {"k": "7", "mt": "0.01"})["cached"] is True,
              "cached: false while a rows record was computed, true once all are saved; the note counts the missing value")
        per = [s for s in got["scenarios"]["SOT"]["seeds"]]
        check([s["seed"] for s in per][-2:] == ["test_seed_0001", "test_seed_0004"]
              and len(per[-1]["per_value"]) == len(got["values"]) - 1
              and not any("size_bins" in s or "size_bins" in v for s in per for v in s["per_value"]),
              "the two seeds missing at the first m_T come last, with one value fewer; no size_bins served per seed")
        rows = panels._memo(store, "across_rows", [dict(p, mt=0.01)], None)
        z = [x for x in rows["scenarios"]["SOT"] if x["clades"] == 0]
        check(rows["cached"] is True and len(z) == 1 and z[0]["size_bins"] == [] and z[0]["seed"] == "test_seed_0002"
              and [len(v) for v in rows["scenarios"].values()] == [7, 7, 7, 7, 0],
              "across_rows: one row per simulation of the build, the one without clades a row with clades = 0")
        ci = panels._across_ci_of(want)
        sz = panels._across_size_of(want)
        a, b = panels.across_ci(store, {"k": "7", "mt": "0.01"}), panels.across_size(store, {"k": "7", "mt": "0.01"})
        check({k: a[k] for k in ci} == ci and {k: b[k] for k in sz} == sz,
              f"across_ci and across_size from the rows equal those of {BEFORE}'s across answer")
        k = records.key_of(store, "across_ci", [p])
        check(sorted(k[1]) == [f"across_rows:m{m:g}" for m in got["values"]]
              and kinds.KINDS["across_ci"]["inputs"] == kinds.KINDS["across_size"]["inputs"] == ("across_rows",)
              and "across" not in kinds.KINDS, f"keyed on the content of the {len(k[1])} rows records; "
              f"across is no record kind")
    finally:
        panels._load_builds, panels._build_content = real


# ------------------------------------------------------------------ the fixture's records

def wording():
    """Every string constant of views.py long enough to be wording."""
    import views
    out = set()

    def walk(v):
        if isinstance(v, str) and len(v) >= 25:
            out.add(v)
        elif isinstance(v, dict):
            [walk(x) for x in v.values()]
    for name, v in vars(views).items():
        if name.isupper():
            walk(v)
    return out


def fixture_cases():
    print("wording (the fixture's saved records):")
    import collections
    store = tfa.scratch_copy(os.path.join(SCRATCH, "test_bare"), memos=False)
    out = os.path.join(SCRATCH, "test_pass.json")
    tfa.compute_pass(store, out, None)
    with open(out) as fh:
        ans = json.load(fh)["answers"]
    words = wording()
    n, held, keys, sims = collections.Counter(), collections.Counter(), collections.Counter(), collections.Counter()
    for f in glob.glob(os.path.join(os.path.dirname(store), "**", "*.rec"), recursive=True):
        with sf.reader(f) as fh:
            kind = json.loads(fh.readline())["kind"]
            body = fh.read().decode()
        data = json.loads(body)
        n[kind] += 1
        held[kind] += any(json.dumps(w)[1:-1] in body for w in words)
        keys[kind] += isinstance(data, dict) and bool({"note", "notes", "rules", "origin_rules", "cached"} & set(data)
                                                      or "unit" in (data.get("series") or {}))
        sims[kind] += isinstance(data, dict) and isinstance(data.get("scenarios"), dict) and any(
            isinstance(d, dict) and "sims" in d for d in data["scenarios"].values())
    check(len(words) >= 20 and sum(n.values()) > 100 and not sum(held.values()),
          f"{sum(n.values())} records of {len(n)} kinds: none holds any of the {len(words)} wordings of views.py"
          + (f"; HELD {dict(held)}" if sum(held.values()) else ""))
    check(not sum(keys.values()), "none has a note, notes, rules, origin_rules, cached or series.unit key"
          + (f"; HAS {dict(+keys)}" if sum(keys.values()) else ""))
    check({k for k, v in sims.items() if v} == {"p1", "p1h", "p3"} and all(sims[k] == n[k] for k in ("p1", "p1h", "p3")),
          f"sims in every p1, p1h and p3 record and in no other kind: {dict(+sims)}")
    served = [name for name, a in ans.items() if '"sims"' in a]
    with_words = sum(any(json.dumps(w)[1:-1] in a for w in words) for a in ans.values())
    check(not served and with_words > 60, f"no served answer of the {len(ans)} holds sims; {with_words} carry "
          f"wording of views.py")


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--keep", action="store_true")
    a = ap.parse_args()
    os.chdir(ROOT)
    top = tempfile.mkdtemp(prefix="test_views_")
    shutil.rmtree(SCRATCH, ignore_errors=True)
    try:
        import kinds
        [kinds.code(k) for k in kinds.KINDS]      # the digests, before any function is replaced below
        builds = sims_cases(top)
        across_cases(top, builds)
        if os.path.isdir(tfa.STORE_ROOT):
            os.makedirs(SCRATCH)
            fixture_cases()
        else:
            check(False, f"no fixture store at {tfa.STORE_ROOT}")
    finally:
        if not a.keep:
            shutil.rmtree(top, ignore_errors=True)
            shutil.rmtree(SCRATCH, ignore_errors=True)
    print(f"\n{ok} ok, {fail} failed")
    sys.exit(1 if fail else 0)


if __name__ == "__main__":
    main()
