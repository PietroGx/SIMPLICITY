#!/usr/bin/env python3
"""A clade's defining mutations: one definition for n_defining, the definer rows,
n_def_long and the vote (v2.6.44).

The definers are the root lineage's mutations minus the parent clade root's,
each credited to its LAST gain on the segment. Before, n_defining counted
distinct mutations and the rows counted gains, so a regained mutation was one
in n_defining and two in nlong.

Made-up phylogenies only; nothing on disk outside a tempdir named test_*.

    python -I tests/test_clustering_defining.py
"""
import os
import random
import subprocess
import sys
import tempfile
import importlib.util

import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
import simplicity.clustering as cl
import simplicity.output_manager as om

PASS, FAIL = [0], [0]


def ck(cond, msg):
    (PASS if cond else FAIL)[0] += 1
    print(("  ok   " if cond else "  FAIL ") + msg)


def ph(rows):
    """rows: (name, parent, genome dict, host, time)."""
    return pd.DataFrame(rows, columns=["Lineage_name", "Lineage_parent", "Genome",
                                       "Host_type", "Time_emergence"])


def clade_of_root(meta, root):
    return meta.loc[meta["root_lineage"] == root, "clade"].iloc[0]


def defs(pcm, clade):
    d = pcm[clade]
    return {(m, lin, h) for m, lin, h in zip(d["mutation"], d["emergence_lineage"], d["host_type"])}


def nlong(d):
    return int(d["host_type"].astype(str).str.lower().str.startswith("long").sum()) if len(d) else 0


def run(df, k=2, **kw):
    return cl.cluster_lin_into_clades_with_meta(df, shared_mut_threshold=k, **kw)


def votable(pcm, meta):
    par = dict(zip(meta["clade"], meta["parent_clade"]))
    return {c: d for c, d in pcm.items() if not (len(d) == 0 and isinstance(par.get(c), str))}


# ------------------------------------------------------------------ cases
print("plain gain")
df = ph([("wt", None, {}, "standard", 0.0),
         ("a", "wt", {1: "A"}, "standard", 1.0),
         ("b", "a", {1: "A", 2: "C"}, "long_shedder", 2.0)])
c2l, l2c, pcm, meta = run(df)
c = clade_of_root(meta, "b")
ck(defs(pcm, c) == {((1, "A"), "a", "standard"), ((2, "C"), "b", "long_shedder")},
   "two gains, each at its own lineage and host")
ck(int(meta.set_index("clade").loc[c, "n_defining"]) == 2 and nlong(pcm[c]) == 1,
   "n_defining 2, nlong 1")

print("gain, loss, regain on one segment, in different hosts")
df = ph([("wt", None, {}, "standard", 0.0),
         ("a", "wt", {1: "A"}, "standard", 1.0),
         ("b", "a", {}, "standard", 2.0),
         ("c", "b", {1: "A"}, "long_shedder", 3.0),
         ("d", "c", {1: "A", 2: "C"}, "standard", 4.0)])
c2l, l2c, pcm, meta = run(df)
c = clade_of_root(meta, "d")
ck(defs(pcm, c) == {((1, "A"), "c", "long_shedder"), ((2, "C"), "d", "standard")},
   "(1,A) credited to c, the last gain, in a long shedder -- not to a")
ck(len(pcm[c]) == 2 == int(meta.set_index("clade").loc[c, "n_defining"]),
   "one row per defining mutation: rows == n_defining == 2")
ck(float(pcm[c].set_index("emergence_lineage").loc["c", "time"]) == 3.0,
   "time is the last gain's")

print("gain then loss: not a defining mutation")
df = ph([("wt", None, {}, "standard", 0.0),
         ("a", "wt", {1: "A"}, "long_shedder", 1.0),
         ("b", "a", {}, "standard", 2.0),
         ("c", "b", {2: "C"}, "standard", 3.0),
         ("d", "c", {2: "C", 3: "G"}, "standard", 4.0)])
c2l, l2c, pcm, meta = run(df)
c = clade_of_root(meta, "d")
ck((1, "A") not in set(pcm[c]["mutation"]), "the lost (1,A) is absent")
ck(nlong(pcm[c]) == 0 and len(pcm[c]) == 2, "nlong 0 of 2: the long-born gain was lost")
lab, _ = cl.label_clades_from_definers(votable(pcm, meta), meta)
ck(lab[c] == "standard", f"vote standard, got {lab[c]}")

print("founding clade")
df = ph([("wt", None, {}, "standard", 0.0),
         ("a", "wt", {1: "A"}, "standard", 1.0)])
c2l, l2c, pcm, meta = run(df)
f = meta.loc[meta["parent_clade"].isna(), "clade"].iloc[0]
ck(f == "Clade_0" and int(meta.set_index("clade").loc[f, "n_defining"]) == 0 and len(pcm[f]) == 0,
   "wt root carries nothing: Clade_0, n_defining 0, no rows")
lab, _ = cl.label_clades_from_definers(votable(pcm, meta), meta)
ck(lab[f] == "founder", "labelled founder")
df = ph([("r", None, {9: "T"}, "long_shedder", 0.0),
         ("a", "r", {9: "T", 1: "A"}, "standard", 1.0)])
c2l, l2c, pcm, meta = run(df)
ck(defs(pcm, "Clade_0") == {((9, "T"), "r", "long_shedder")},
   "a root with mutations: its own set, credited to itself (as before)")

print("nlong <= ndef where the old rows exceeded it")
df = ph([("wt", None, {}, "standard", 0.0),
         ("a", "wt", {1: "A"}, "long_shedder", 1.0),
         ("b", "a", {}, "long_shedder", 2.0),
         ("c", "b", {1: "A"}, "long_shedder", 3.0),
         ("d", "c", {1: "A", 2: "C"}, "long_shedder", 4.0)])
c2l, l2c, pcm, meta = run(df)
c = clade_of_root(meta, "d")
ck(nlong(pcm[c]) == 2 == int(meta.set_index("clade").loc[c, "n_defining"]),
   "nlong 2 of ndef 2 (gain-per-row counted 3 of 2)")


# --------------------------------------------------------- random phylogenies
def random_ph(rng, n=250, npos=8, p_back=0.3):
    rows = [("wt", None, {}, "standard", 0.0)]
    for i in range(1, n):
        p = rng.choice(rows)
        g = dict(p[2])
        if g and rng.random() < p_back:
            g.pop(rng.choice(sorted(g)))
        else:
            g[rng.randrange(npos)] = rng.choice("ACGT")
        rows.append((f"L{i}", p[0], g, rng.choice(["standard", "long_shedder"]),
                     p[4] + rng.random()))
    return ph(rows)


def old_module():
    """clustering.py as of v2.6.33, for the before/after membership check."""
    try:
        src = subprocess.run(["git", "-C", ROOT, "show", "0cbd0a3:simplicity/clustering.py"],
                             capture_output=True, text=True, check=True).stdout
    except Exception:
        return None
    tmp = tempfile.NamedTemporaryFile("w", prefix="test_clustering_defining_old_",
                                      suffix=".py", delete=False)
    tmp.write(src)
    tmp.close()
    spec = importlib.util.spec_from_file_location("test_clustering_old", tmp.name)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    os.unlink(tmp.name)
    return mod


print("random phylogenies with back-mutation (200 trees x k 2/3/4, with and without m_T)")
old = old_module()
rng = random.Random(7)
bad_le = bad_eq = bad_div = bad_mem = bad_old = old_over = 0
n_clades = 0
for t in range(200):
    df = random_ph(rng)
    lin2mut = cl.build_lineage_to_mutation_dict(df)
    sup = {l: rng.randrange(10) for l in df["Lineage_name"]}
    for k in (2, 3, 4):
        for kw in ({}, dict(support=sup, min_support=4)):
            c2l, l2c, pcm, meta = run(df, k=k, **kw)
            md = meta.set_index("clade")
            root_of = md["root_lineage"].to_dict()
            for c, d in pcm.items():
                n_clades += 1
                nd = int(md.loc[c, "n_defining"])
                bad_le += nlong(d) > nd
                bad_eq += len(d) != nd
                par = md.loc[c, "parent_clade"]
                pm = lin2mut[root_of[par]] if isinstance(par, str) else frozenset()
                bad_div += set(d["mutation"]) != set(lin2mut[root_of[c]] - pm)
            par = dict(zip(df["Lineage_name"],
                           [None if not isinstance(p, str) else p for p in df["Lineage_parent"]]))
            order = list(df.sort_values("Time_emergence", kind="mergesort")["Lineage_name"])
            croot = cl.designate_clades(lin2mut, par, order, k, **kw)
            bad_mem += any(croot[l] != root_of[l2c[l]] for l in l2c)
            if old is not None:
                o = old.cluster_lin_into_clades_with_meta(df, shared_mut_threshold=k, **kw)
                same = (o[0] == c2l and o[1] == l2c
                        and o[3][["clade", "root_lineage", "parent_clade", "start_time"]]
                        .equals(meta[["clade", "root_lineage", "parent_clade", "start_time"]]))
                bad_old += not same
                old_over += sum(nlong(o[2][c]) > int(n) for c, n in zip(o[3]["clade"], o[3]["n_defining"]))
ck(bad_le == 0, f"nlong <= ndef in all {n_clades} clades")
ck(bad_eq == 0, "rows == n_defining in every clade")
ck(bad_div == 0, "definers == root set minus parent root set in every clade")
ck(bad_mem == 0, "membership matches designate_clades (the other rule-B walk)")
if old is None:
    print("  skip  v2.6.33 not reachable through git: before/after not compared")
else:
    ck(bad_old == 0, "clade_to_lineages, lineage_to_clade, names, roots, parents identical to v2.6.33")
    ck(old_over > 0, f"the old rows did exceed n_defining on these trees ({old_over} clades)")


# ------------------------------------------------------- cached table marker
print("cached clustering table")
with tempfile.TemporaryDirectory(prefix="test_clustering_defining_") as td:
    path = os.path.join(td, "test_clustering_defining_#1_clustering.csv")
    cols = dict(shared_mut_threshold=[5], min_tx_frac=[0.01], clade=["Clade_0"])
    pd.DataFrame(cols).to_csv(path, index=False)
    ck(not cl._table_matches(path, 5, 0.01), "a table without defining_rule is refused")
    pd.DataFrame(dict(cols, defining_rule=[1])).to_csv(path, index=False)
    ck(not cl._table_matches(path, 5, 0.01), "a table with an older defining_rule is refused")

    orig = om.get_clustering_table_filepath, om.write_clustering_table
    om.get_clustering_table_filepath = lambda e, s: path
    om.write_clustering_table = lambda e, s, d: d.to_csv(path, index=False)
    try:
        df = ph([("wt", None, {}, "standard", 0.0),
                 ("a", "wt", {1: "A"}, "long_shedder", 1.0),
                 ("b", "a", {}, "standard", 2.0),
                 ("c", "b", {1: "A"}, "long_shedder", 3.0),
                 ("d", "c", {1: "A", 2: "C"}, "standard", 4.0)])
        cl.get_clustering_for_ssod("test_clustering_defining_#1", td, phylogenetic_df=df,
                                   shared_mut_threshold=2, min_tx_frac=0.0)
        t = pd.read_csv(path).set_index("clade")
        ck(cl._table_matches(path, 2, 0.0), "the rebuilt table carries the current rule")
        r = t.loc[clade_of_root(run(df)[3], "d")]
        ck((int(r["n_defining"]), int(r["n_def_long"]), int(r["n_def_standard"])) == (2, 1, 1),
           f"table row n_defining 2, n_def_long 1, n_def_standard 1, got "
           f"{int(r['n_defining'])}, {int(r['n_def_long'])}, {int(r['n_def_standard'])}")
        ck(r["label"] == "mixed", f"tie vote reads mixed, got {r['label']}")
    finally:
        om.get_clustering_table_filepath, om.write_clustering_table = orig

print(f"\n{PASS[0]} ok, {FAIL[0]} failed")
sys.exit(1 if FAIL[0] else 0)
