"""clades.py against the page it replaces: test_reference_page/A1_A4_B1.json holds
the page's computeClades, cladeSeries and labelOf on made-up packed runs over
k x m_T; every case must match exactly (series bit for bit in float32). Then
base64 round trips, the memo (second call from disk, a re-exported run
re-keys, clade_counts in /api/runs order), check_run_clades.py on a made-up
store with one deliberately inconsistent build, and the existing memo keys
(unchanged since BASE_COMMIT). Works in a throwaway directory, never on Data/.

    python figures_data_processing/test_clades.py [--dir DIR] [--keep-store DIR]

--keep-store DIR: also leave the made-up store at DIR/test_clades_store for
running check_run_clades.py on by hand.
"""
import argparse, base64, copy, importlib.util, json, os, shutil, subprocess, sys, tempfile
from collections import Counter

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path[:0] = [HERE, ROOT]
import codehash as ch                                             # noqa: E402
import compute                                                    # noqa: E402
import panels                                                     # noqa: E402
import explore                                                    # noqa: E402
import outbreaks as ob                                            # noqa: E402
import clades                                                     # noqa: E402
import check_run_clades as crc                                    # noqa: E402

PINNED = os.path.join(HERE, "test_reference_page")
BASE_COMMIT = "2aa96b9"   # v2.6.36, before clades.py
INFO = {"nl": "nl", "ns": "ns", "p": "p", "vote": "vote", "root": "root_host", "size": "size",
        "hosts": "hosts", "isRoot": "is_root", "ndef": "ndef"}
ok = fail = 0
tally = Counter()


def check(cond, what, quiet=False):
    global ok, fail
    ok, fail = ok + bool(cond), fail + (not cond)
    if not cond or not quiet:
        print(f"  {'ok  ' if cond else 'FAIL'} {what}")


def field(name, cond, what):
    tally[(name, bool(cond))] += 1
    check(cond, what, quiet=True)


def dec(s, dt):
    return np.frombuffer(base64.b64decode(s), dtype=dt)


def a1():
    print("A1, A2, A4 (computeClades, labelOf, cladeSeries):")
    ref = json.load(open(os.path.join(PINNED, "A1_A4_B1.json")))
    runs = {r["seed"]: r for r in ref["inputs"]["runs"]}
    for c in ref["cases"]:
        s, o = c["settings"], c["output"]
        tag = f"{s['run']} k={s['k']} mt={s['mt']}"
        a = clades.answer(runs[s["run"]], s["k"], s["mt"])
        cc, by_root = o["computeClades"], {x["root"]: x for x in a["clades"]}
        lc = dec(a["lineage_clade"], "<i4")
        field("clade", [a["clades"][j]["root"] for j in lc] == cc["clade"], f"{tag} clade")
        field("alive", [x["root"] for x in a["clades"]] == cc["alive"], f"{tag} alive")
        field("pAlive", {str(x["root"]): (a["clades"][x["parent"]]["root"] if x["parent"] >= 0 else -1)
                         for x in a["clades"]} == cc["pAlive"], f"{tag} pAlive")
        field("nBase", a["n_base"] == cc["nBase"], f"{tag} nBase")
        field("n_clades", a["n_clades"] == len(cc["alive"]), f"{tag} n_clades")
        for r, inf in cc["info"].items():
            x = by_root.get(int(r), {})
            for pk, ok_ in INFO.items():
                field(f"info.{pk}", x.get(ok_) == inf[pk] and isinstance(x.get(ok_), bool) == isinstance(inf[pk], bool),
                      f"{tag} root {r} {pk}")
        F = dec(a["series"]["f"], "<f4").reshape(a["n_clades"], len(a["series"]["times"]))
        for r, v in o["cladeSeries"].items():
            row = F[by_root[int(r)]["id"]]
            field("series", np.array_equal(row.astype(np.float64), np.asarray(v, np.float64))
                  and np.array_equal(row, np.asarray(v, np.float32)), f"{tag} series {r}")
        field("series_rows", set(o["cladeSeries"]) == {str(x["root"]) for x in a["clades"]}, f"{tag} series rows")
        for rule, labs in o["origin"].items():
            for r, v in labs.items():
                field(f"label.{rule}", by_root[int(r)]["labels"][rule] == v["label"], f"{tag} {rule} {r}")
        field("rules", set(a["origin_rules"]) == set(o["origin"]) == set(clades.RULES), f"{tag} rules")
        sizes = [inf["size"] for inf in cc["info"].values()]
        sing = sum(1 for n in sizes if n <= 1)
        field("singletons", a["singletons"] == sing and a["singleton_pct"] == 100 * sing / max(len(sizes), 1),
              f"{tag} singletons")
        field("floor", a["floor"]["min_tx"] == (s["mt"] * a["floor"]["total_tx"] if s["mt"] > 0 else 0)
              and a["floor"]["total_tx"] == int(dec(runs[s["run"]]["hosts"], "<u4").sum()), f"{tag} floor")
        field("times", a["series"]["times"] == dec(runs[s["run"]]["times"], "<u2").tolist()
              and a["series"]["same_days_as_run"] and a["series"]["unit"] == clades.UNIT, f"{tag} times")
    print(f"  {len(ref['cases'])} cases; per field matched / compared:")
    for name in sorted({n for n, _ in tally}):
        print(f"    {name:14s} {tally[(name, True)]} / {tally[(name, True)] + tally[(name, False)]}")
    fl = [c for c in ref["cases"] if c["settings"] == {"run": "made-up-floor", "k": 5, "mt": 0.01}][0]
    check(fl["output"]["computeClades"]["alive"] == [0, 1, 3],
          "made-up-floor k=5 m_T=1%: lineage 1 (stx 10 = floor) kept, lineage 4 (9) folds into 3")


def roundtrip():
    print("base64:")
    ref = json.load(open(os.path.join(PINNED, "A1_A4_B1.json")))
    for r in ref["inputs"]["runs"]:
        D = clades.decode_run(r)
        check(all(clades.b64(D[n], dt) == r[n] for n, dt in clades._DT.items()),
              f"{r['seed']}: decode_run then b64 gives the input back", quiet=True)
        a = clades.answer(r, 7, 0.01)
        lc = dec(a["lineage_clade"], "<i4")
        check(clades.b64(lc, "<i4") == a["lineage_clade"] and len(lc) == r["n"] and lc.dtype == np.int32,
              f"{r['seed']}: lineage_clade Int32 x n", quiet=True)
        f = dec(a["series"]["f"], "<f4")
        check(clades.b64(f, "<f4") == a["series"]["f"] and f.size == a["n_clades"] * len(a["series"]["times"]),
              f"{r['seed']}: series Float32 n_clades x times", quiet=True)
    check(True, f"{len(ref['inputs']['runs'])} runs round-trip")


def make_store(top):
    """A made-up store: the pinned runs as two scenarios' runs/, and one clade
    build per (k, m_T) in BUILT whose records are run_clades' own, renamed to
    the build's fields; SOT's made-up-tree-12 at k=7, m_T=0.01 is tampered."""
    store = os.path.join(top, "test_clades_store")
    rd = os.path.join(store, "runs")
    os.makedirs(rd)
    ref = json.load(open(os.path.join(PINNED, "A1_A4_B1.json")))
    seeds = []
    for sc in ("control", "SOT"):
        for r in ref["inputs"]["runs"]:
            if r["n"] < 2:
                continue
            o = dict(r, scenario=sc)
            json.dump(o, open(os.path.join(rd, f"{sc}__{r['seed']}.json"), "w"))
            seeds.append(dict(tag=f"{sc}__{r['seed']}", scenario=sc, seed=r["seed"], phi=r.get("phi"), end=40.0))
    json.dump(dict(thresholds=[5, 7, 10], n_times=4, seeds=seeds), open(os.path.join(rd, "index.json"), "w"))
    memo = os.path.join(top, "test_clades_build_memo")
    for k, mt in BUILT:
        p = dict(compute.DEFAULTS, k=k, mt=mt, window="post")
        d = panels._build_dir(store, p)
        os.makedirs(d)
        for sc in ("control", "SOT"):
            runs = []
            for i, s in enumerate(x for x in seeds if x["scenario"] == sc):
                a = clades.run_clades(store, dict(scenario=sc, seed=i, k=k, mt=mt), memo=memo)
                cl_ = [dict(c=c["id"], name=c["name"], nlin=c["size"], nlong=c["nl"], ndef=c["ndef"],
                            ntx=c["hosts"], founding=c["is_root"]) for c in a["clades"]]
                if (sc, s["seed"], k, mt) == TAMPER:
                    cl_[1]["nlong"] += 1
                    cl_[-1]["name"] += ".x"
                runs.append(dict(seed=s["seed"], clades=cl_))
            json.dump(dict(scenario=sc, runs=runs), open(os.path.join(d, f"clades_{sc}.json"), "w"))
        json.dump(dict(params=p, key=compute.params_key(p), code=compute.code_hash(),
                       scenarios=["control", "SOT"]), open(os.path.join(d, "index.json"), "w"))
    stale = dict(compute.DEFAULTS, k=5, mt=0.05, window="post")
    os.makedirs(os.path.join(store, "cache", "k5_m0.05_stale"))
    json.dump(dict(params=stale, code="not-this-code", scenarios=["control"]),
              open(os.path.join(store, "cache", "k5_m0.05_stale", "index.json"), "w"))
    shutil.rmtree(memo)
    return store


BUILT = [(5, 0.0), (7, 0.01), (10, 0.1)]
TAMPER = ("SOT", "made-up-tree-12", 7, 0.01)


def memo_and_counts(top, store):
    print("memo and clade_counts (made-up store):")
    memo = os.path.join(top, "test_clades_memo")
    q = dict(scenario="SOT", seed=1, k=7, mt=0.01)
    real, calls = clades.answer, []
    clades.answer = lambda *a: calls.append(1) or real(*a)
    try:
        a1_ = clades.run_clades(store, q, memo=memo)
        a2_ = clades.run_clades(store, q, memo=memo)
        check(len(calls) == 1 and a1_ == a2_, f"second call from disk ({len(calls)} computation)")
        check(not os.path.exists(os.path.join(store, "cache", "_explore")), "nothing written under the store")
        f = os.path.join(store, "runs", "SOT__made-up-tree-11.json")
        o = json.load(open(f))
        check(a1_["seed"] == "made-up-tree-11" and a1_["seed_index"] == 1, "seed index 1 is made-up-tree-11")
        o["f_vals"] = clades.b64(dec(o["f_vals"], "<u2") // 2, "<u2")
        json.dump(o, open(f, "w"))
        a3_ = clades.run_clades(store, q, memo=memo)
        check(len(calls) == 2 and a3_["series"]["f"] != a1_["series"]["f"], "a re-exported run re-keys")
        cc = clades.clade_counts(store, dict(scenario="SOT", k=7, mt=0.01), memo=memo)
        n = len(calls)
        cc2 = clades.clade_counts(store, dict(scenario="SOT", k=7, mt=0.01), memo=memo)
        check(cc == cc2 and len(calls) == n, "clade_counts from disk on the second call")
    finally:
        clades.answer = real
    order = [r["seed"] for r in panels.run_index(store)["scenarios"]["SOT"]]
    check([r["seed"] for r in cc["runs"]] == order and [r["seed_index"] for r in cc["runs"]] == list(range(len(order))),
          f"clade_counts in /api/runs order: {order}")
    same = all({k: v for k, v in r.items()} ==
               {k: clades.run_clades(store, dict(scenario="SOT", seed=i, k=7, mt=0.01), memo=memo)[k]
                for k in r} for i, r in enumerate(cc["runs"]))
    check(same, "each clade_counts row equals run_clades' fields")
    shutil.rmtree(memo)


def checker(store):
    print("check_run_clades.py (made-up store, one build run tampered):")
    rep = crc.check(store, [5, 7, 10], [0.0, 0.01, 0.05, 0.1], os.path.join(os.path.dirname(store), "test_crc_memo"))
    crc.report(rep)
    n = 2 * 5 * len(BUILT)
    check(rep["builds"] == [list(b) for b in BUILT], "the three readable builds found, the stale one skipped")
    check(rep["cases"] == n and rep["matched"] == n - 1, f"{n} cases, {n - 1} matched")
    check(len(rep["runs"]) == 10 and sum(rep["runs"].values()) == 9, "10 runs, 9 matched")
    check(rep["diffs"] == [[*TAMPER, ["names:only_ours", "names:only_build", "nlong"]]],
          f"the tampered case caught, with its fields: {rep['diffs']}")


def base_module(top, path, name):
    src = subprocess.run(["git", "-C", ROOT, "show", f"{BASE_COMMIT}:{path}"], capture_output=True, text=True)
    if src.returncode:
        return None
    f = os.path.join(top, f"{name}.py")
    open(f, "w").write(src.stdout)
    spec = importlib.util.spec_from_file_location(name, f)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def keys(top):
    print("keys:")
    diff = subprocess.run(["git", "-C", ROOT, "diff", "--name-only", BASE_COMMIT, "--", "."],
                          capture_output=True, text=True).stdout.split()
    allowed = {"CHANGELOG", "setup.py", "figures_data_processing/clades.py",
               "figures_data_processing/check_run_clades.py", "figures_data_processing/test_clades.py"}
    check(set(diff) <= allowed, f"tracked files changed since {BASE_COMMIT}: {sorted(diff)}")
    bp = base_module(top, "figures_data_processing/panels.py", "test_clades_panels_base")
    be = base_module(top, "figures_data_processing/explore.py", "test_clades_explore_base")
    bo = base_module(top, "figures_data_processing/outbreaks.py", "test_clades_outbreaks_base")
    if None in (bp, be, bo):
        check(False, f"git show {BASE_COMMIT} failed")
        return
    now = {t: panels.scoped_hash(t) for t in panels.MEMO_DEPS}
    check({t: bp.scoped_hash(t) for t in bp.MEMO_DEPS} == now, f"every panels.scoped_hash as at {BASE_COMMIT}")
    ek = lambda m: {"panel": ch.names_hash(vars(m), ob._panel_deps()),
                    "meta": ch.names_hash(vars(m), ("_run_meta_build", "_hosts_of"))}
    check(ek(be) == ek(explore), f"explore's panel and meta hashes as at {BASE_COMMIT}: {ek(explore)}")
    check(bo.own_hash() == ob.own_hash(), f"outbreaks.own_hash as at {BASE_COMMIT}: {ob.own_hash()}")
    check(compute.code_hash() == ch.published("build", ch.files_hash(
        [os.path.join(HERE, "compute.py"), compute.cl.__file__, compute.cp.__file__])),
        f"compute.code_hash {compute.code_hash()}")
    h = clades.own_hash()
    real = clades.clade_names
    try:
        exec(compile("def clade_names(D, base, roots, pclade):\n    return []\n", "x", "exec"), clades.__dict__)
        check(clades.own_hash() != h, "editing a function on run_clades' path re-keys it")
    finally:
        clades.clade_names = real
    check(clades.own_hash() == h, f"clades.own_hash {h}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dir", default=None)
    ap.add_argument("--keep-store", default=None)
    a = ap.parse_args()
    top = tempfile.mkdtemp(prefix="test_clades_", dir=a.dir)
    try:
        keys(top)
        a1()
        roundtrip()
        store = make_store(top)
        if a.keep_store:
            dst = os.path.join(a.keep_store, "test_clades_store")
            shutil.copytree(store, dst)
            print(f"  made-up store kept at {dst}")
        checker(store)
        memo_and_counts(top, store)
    finally:
        shutil.rmtree(top)
    print(f"\n{ok} ok, {fail} failed")
    sys.exit(1 if fail else 0)


if __name__ == "__main__":
    main()
