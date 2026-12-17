#!/usr/bin/env python3
"""clades.run_clades against the clade builds, run by run (check (b)).

For every scenario and run present in BOTH runs/ and a readable clade build at
(k, m_T) -- readable: its index.json `code` equals compute.code_hash()
(warm_panels.builds_on_disk) -- compares run_clades' designation with the
build's own, cl.keep_designated_clades(run["clades"]):

    names       the set of clade names         build `name`
    size        lineages per clade             build `nlin`   ours `size`
    nlong       long-born defining mutations   build `nlong`  ours `nl`
    ndef        defining mutations             build `ndef`   ours `ndef`
    ntx         the clade's own transmissions  build `ntx`    ours `hosts`
    founding    the founding clade             build `founding` ours `is_root`

Per clade fields are compared on the names both sides hold. Prints counts of
runs and cases (scenario x seed x k x m_T) compared and matched, then each
differing case with WHICH fields differed, no values, and how many of its
differing clades (a name on one side only, or a field differing) carry
run_clades' never_sampled or name_tie flag: a name only the build holds carries
neither. Ends by saying whether the flags explain every difference. A record
with in_daily (exported from v2.6.54) has run_clades drop the clades the build
drops, so the build's own designation is expected: no differences at all. Builds that differ only
in the episode parameters share one clustering: the first per (k, m_T) is read.
One scenario file of one build in memory at a time; run_clades' memo goes to a
temporary directory (or --memo), never into the store.

Local, on a figures pack unpacked on this machine (one CPU, capped):

    systemd-run --user --scope -p MemoryMax=2G \\
      /home/pietro/miniconda3/envs/simplicity/bin/python \\
      figures_data_processing/check_run_clades.py \\
      --store Data/figures/<exp>_<stamp>/exploration --k 5,7,10 --mt 0,0.01,0.05

On the HPC, as a Slurm job, never on the login node:

    sbatch -c 1 --mem=2G -t 2:00:00 -J check_run_clades --wrap \\
      "python figures_data_processing/check_run_clades.py --store <store> --k 5,7,10 --mt 0,0.001,0.005,0.01,0.02,0.05,0.1"
"""
import argparse, json, os, shutil, sys, tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [HERE, os.path.dirname(HERE)]
import compute                                                    # noqa: E402
import panels                                                     # noqa: E402
import warm_panels                                                # noqa: E402
import clades                                                     # noqa: E402
import storefile as sf                                            # noqa: E402
import simplicity.clustering as cl                                # noqa: E402

FIELDS = (("size", "nlin", "size"), ("nlong", "nlong", "nl"), ("ndef", "ndef", "ndef"),
          ("ntx", "ntx", "hosts"), ("founding", "founding", "is_root"))


def builds(store, ks, mts):
    """{(k, mt): params} for the readable builds at the asked values."""
    out = {}
    for p in warm_panels.builds_on_disk(store):
        km = (int(p["k"]), float(p.get("mt", 0.0)))
        if km[0] in ks and any(abs(km[1] - m) < 1e-12 for m in mts):
            out.setdefault(km, p)
    return dict(sorted(out.items()))


def _differs(f, x, y):
    return bool(x) != bool(y) if f == "founding" else int(x) != int(y)


def compare(ours, run):
    """(the fields that differ between run_clades' answer and one build run,
    the differing clades: counts, and how many carry each flag)."""
    a = {c["name"]: c for c in ours["clades"]}
    b = {str(c["name"]): c for c in cl.keep_designated_clades(run["clades"])}
    bad, odd = [], set(a) ^ set(b)
    if set(a) - set(b):
        bad.append("names:only_ours")
    if set(b) - set(a):
        bad.append("names:only_build")
    both = set(a) & set(b)
    for f, fb, fa in FIELDS:
        hit = {n for n in both if _differs(f, b[n][fb], a[n][fa])}
        if hit:
            bad.append(f)
            odd |= hit
    fl = [a.get(n, {}) for n in odd]
    ex = dict(clades=len(odd), never_sampled=sum(bool(c.get("never_sampled")) for c in fl),
              name_tie=sum(bool(c.get("name_tie")) for c in fl),
              explained=sum(bool(c.get("never_sampled") or c.get("name_tie")) for c in fl))
    return bad, ex


def check(store, ks, mts, memo):
    ri = panels.run_index(store)["scenarios"]
    found = builds(store, ks, mts)
    rep = dict(store=store, code=compute.code_hash(), builds=[list(km) for km in found],
               cases=0, matched=0, diffs=[], runs={})
    for (k, mt), p in found.items():
        d = panels._build_dir(store, p)
        idx = json.load(open(os.path.join(d, "index.json")))
        for sc in idx["scenarios"]:
            f = os.path.join(d, f"clades_{sc}.json")
            pos = {r["seed"]: i for i, r in enumerate(ri.get(sc, []))}
            if not os.path.exists(f) or not pos:
                continue
            runs = sf.load(f)["runs"]
            for run in runs:
                if run["seed"] not in pos:
                    continue
                ours = clades.run_clades(store, dict(scenario=sc, seed=pos[run["seed"]], k=k, mt=mt), memo=memo)
                bad, ex = compare(ours, run)
                rep["cases"] += 1
                rep["matched"] += not bad
                key = f"{sc}/{run['seed']}"
                rep["runs"][key] = rep["runs"].get(key, True) and not bad
                if bad:
                    rep["diffs"].append([sc, run["seed"], k, mt, bad, ex])
            del runs
    return rep


def all_explained(rep):
    return all(ex["explained"] == ex["clades"] for *_x, ex in rep["diffs"])


def report(rep):
    nr = len(rep["runs"])
    print(f"store {rep['store']}\ncode state (compute.code_hash) {rep['code']}")
    print(f"readable builds at the asked (k, m_T): {len(rep['builds'])} {rep['builds']}")
    print(f"runs: {nr} compared, {sum(rep['runs'].values())} matched")
    print(f"cases: {rep['cases']} compared, {rep['matched']} matched")
    for sc, seed, k, mt, bad, ex in rep["diffs"]:
        print(f"  DIFF {sc} {seed} k={k} mt={mt:g}: {', '.join(bad)}; {ex['clades']} clades differ, "
              f"never_sampled {ex['never_sampled']}, name_tie {ex['name_tie']}, explained {ex['explained']}")
    if rep["diffs"]:
        print("all differences explained by the flags" if all_explained(rep)
              else "NOT all differences explained by the flags")
    if not rep["cases"]:
        print("NOTHING COMPARED: no run is in both runs/ and a readable build at these (k, m_T)")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--store", required=True)
    ap.add_argument("--k", default="5,7,10")
    ap.add_argument("--mt", default="0,0.01,0.05")
    ap.add_argument("--memo", default=None, help="memo store; default a temporary directory, removed after")
    a = ap.parse_args()
    memo = a.memo or tempfile.mkdtemp(prefix="test_check_run_clades_memo_")
    try:
        rep = check(a.store, [int(x) for x in a.k.split(",")], [float(x) for x in a.mt.split(",")], memo)
    finally:
        if not a.memo:
            shutil.rmtree(memo, ignore_errors=True)
    report(rep)
    sys.exit(1 if rep["diffs"] else 2 if not rep["cases"] else 0)


if __name__ == "__main__":
    main()
