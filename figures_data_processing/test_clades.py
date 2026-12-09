"""clades.py against the page it replaces: test_reference_page/A1_A4_B1.json holds
the page's computeClades, cladeSeries and labelOf on made-up packed runs over
k x m_T; every case must match exactly (series bit for bit in float32). Then
base64 round trips, the memo (second call from disk, a re-exported run
re-keys, clade_counts in /api/runs order), check_run_clades.py on a made-up
store with one deliberately inconsistent build, and the existing memo keys
(unchanged since BASE_COMMIT); series=0, fields, scenario_clades and its seeds, and
run_clades' memo key (unchanged since KEY_COMMIT). Works in a throwaway
directory, never on Data/.

    python figures_data_processing/test_clades.py [--dir DIR] [--keep-store DIR]

--keep-store DIR: also leave the made-up store at DIR/test_clades_store for
running check_run_clades.py on by hand.
"""
import argparse, base64, copy, glob, importlib.util, json, os, shutil, subprocess, sys, tempfile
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
KEY_COMMIT = "3278f4d"    # v2.6.39, before series=0, scenario_clades and fields
RE_KEYED_2639 = {"across_size", "episodes"}   # v2.6.39: across_size's ref (test_step5.py); v2.6.45: episodes means (test_episodes_means.py)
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


def packed(par, tem, starts, k=5, fl=None, fv=(), **extra):
    """A made-up packed run: tree, whole-day tem, clade starts at k, series;
    extra: sib_rank (a list, packed Uint32), total_tx, hosts."""
    n = len(par)
    fl = [0] * n if fl is None else fl
    if "sib_rank" in extra:
        extra["sib_rank"] = clades.b64(extra["sib_rank"], "<u4")
    host = extra.pop("host", [i % 2 for i in range(n)])
    nedge = extra.pop("nedge", [1] * n)
    hosts = extra.pop("hosts", [1] * n)
    return dict(n=n, scenario="made-up", seed="made-up-flags", parent=clades.b64(par, "<i4"),
                host=clades.b64(host, "u1"), nedge=clades.b64(nedge, "u1"),
                depth=clades.b64(range(n), "<u2"), tem=clades.b64(tem, "<u2"), hosts=clades.b64(hosts, "<u4"),
                starts={str(k): clades.b64(sorted(starts), "<u4")}, times=clades.b64(range(4), "<u2"),
                f_start=clades.b64([0] * n, "<i4"), f_len=clades.b64(fl, "<u2"), f_vals=clades.b64(fv, "<u2"), **extra)


def flag(a, what):
    return {c["name"]: c[what] for c in a["clades"]}


def names_under(o, rng):
    """{root lineage: name} with same-day lineages taken in a random order
    (parents still first): the clustering's (Time_emergence, name) order when
    every same-day pair is an exact tie."""
    D = clades.decode_run(o)
    n, par, tem = D["n"], D["parent"], D["tem"]
    dep = np.zeros(n, int)
    for i in range(n):
        dep[i] = dep[par[i]] + 1 if par[i] >= 0 else 0
    perm = np.lexsort((rng.random(n), dep, tem))
    inv = np.empty(n, int)
    inv[perm] = np.arange(n)
    st = clades._dec(o["starts"]["5"], "<u4")
    q = dict(o, parent=clades.b64([inv[par[i]] if par[i] >= 0 else -1 for i in perm], "<i4"),
             tem=clades.b64(tem[perm], "<u2"), starts={"5": clades.b64(sorted(inv[st]), "<u4")},
             hosts=clades.b64(D["hosts"][perm], "<u4"), nedge=clades.b64(D["nedge"][perm], "u1"),
             host=clades.b64(D["host"][perm], "u1"))
    a = clades.answer(q, 5, 0.0)
    return {int(perm[c["root"]]): c["name"] for c in a["clades"]}


def flags():
    print("never_sampled and name_tie (made-up runs):")
    #        0   1  2  3  4
    par = [-1, 0, 0, 1, 2]
    a = clades.answer(packed(par, [0, 5, 5, 9, 9], [0, 1, 2, 3]), 5, 0.0)
    check(flag(a, "name_tie") == {"Clade_0": False, "Clade_0.0": True, "Clade_0.1": True, "Clade_0.0.0": True}
          and a["n_name_tie"] == 3, "siblings 1, 2 both start clades on day 5: both flagged, and 3 below 1")
    a = clades.answer(packed(par, [0, 5, 6, 9, 9], [0, 1, 2, 3]), 5, 0.0)
    check(a["n_name_tie"] == 0, "the same siblings on days 5 and 6: none flagged")
    a = clades.answer(packed(par, [0, 5, 5, 9, 9], [0, 1, 3]), 5, 0.0)
    check(a["n_name_tie"] == 0, "same day, but 2 holds no child clade of Clade_0: none flagged")
    a = clades.answer(packed(par, [0, 5, 5, 9, 9], [0, 1, 4]), 5, 0.0)
    check(flag(a, "name_tie") == {"Clade_0": False, "Clade_0.0": True, "Clade_0.1": True},
          "same day, 2 not a clade root but 4 below it is Clade_0's child: 1 and 4 flagged")
    rng, hit, extra, n_t = np.random.default_rng(7), 0, 0, 0
    for t in range(40):
        n = 40
        tem = np.sort(rng.integers(0, 12, n))
        tem[0] = 0
        par = [-1] + [int(rng.choice([j for j in range(i) if tem[j] <= tem[i]])) for i in range(1, n)]
        st = [0] + sorted(rng.choice(np.arange(1, n), 14, replace=False).tolist())
        o = packed(par, tem, st)
        a = clades.answer(o, 5, 0.0)
        seen = {}
        for _ in range(60):
            for r, nm in names_under(o, rng).items():
                seen.setdefault(r, set()).add(nm)
        moved = {c["root"] for c in a["clades"] if len(seen[c["root"]]) > 1}
        tied = {c["root"] for c in a["clades"] if c["name_tie"]}
        hit += moved <= tied
        extra += len(tied - moved)
        n_t += len(tied)
    check(hit == 40 and extra == 0, f"40 random trees x 60 same-day orders: every renamed clade flagged "
          f"({hit}/40 trees), and every flagged one renamed ({n_t} flagged, {extra} never renamed)")
    a = clades.answer(packed([-1, 0, 0, 1, 2], [0, 5, 6, 9, 9], [0, 1, 2],
                             fl=[2, 0, 1, 0, 1], fv=[3, 3, 0, 0]), 5, 0.0)
    check(flag(a, "never_sampled") == {"Clade_0": False, "Clade_0.0": True, "Clade_0.1": True}
          and a["n_never_sampled"] == 2, "never_sampled: clade 1 has no series, clade 2's values are all 0")
    a = clades.answer(packed([-1, 0, 0, 1, 2], [0, 5, 6, 9, 9], [0, 1, 2],
                             fl=[0, 0, 1, 1, 0], fv=[0, 4]), 5, 0.0)
    check(flag(a, "never_sampled") == {"Clade_0": True, "Clade_0.0": False, "Clade_0.1": True},
          "never_sampled: clade 1 sampled through lineage 3, Clade_0 and clade 2 not")
    F = dec(a["series"]["f"], "<f4").reshape(a["n_clades"], -1)
    check([bool((r == 0).all()) for r in F] == [c["never_sampled"] for c in a["clades"]],
          "never_sampled is exactly 'every value of the clade's series is 0'")
    row = clades.counts_of(packed([-1, 0, 0, 1, 2], [0, 5, 6, 9, 9], [0, 1, 2], fl=[0, 0, 1, 1, 0], fv=[0, 4]), 5, 0.0)
    check(row["n_never_sampled"] == 2 and set(a["notes"]) == {"never_sampled", "name_tie", "second_root", "total_tx", "defining_rule"}
          and "zero on every packed sample day" in a["notes"]["never_sampled"]
          and "superset" in a["notes"]["name_tie"], "clade_counts' n_never_sampled; the five notes")


def pipeline_rules():
    print("sib_rank, second root, total_tx (made-up runs; the clustering's rules):")
    #        0   1  2  3  4      siblings 1, 2 on day 5 both start a clade; 3 under 1
    tree = ([-1, 0, 0, 1, 2], [0, 5, 5, 9, 9], [0, 1, 2, 3, 4])
    old = clades.answer(packed(*tree), 5, 0.0)
    check([c["name"] for c in old["clades"]] == ["Clade_0", "Clade_0.0", "Clade_0.1", "Clade_0.0.0", "Clade_0.1.0"]
          and old["n_name_tie"] == 4, "no sib_rank: row order, the same-day pair and below flagged (unchanged)")
    a = clades.answer(packed(*tree, sib_rank=[0, 2, 1, 4, 3]), 5, 0.0)
    check([c["name"] for c in a["clades"]] == ["Clade_0", "Clade_0.1", "Clade_0.0", "Clade_0.1.0", "Clade_0.0.0"]
          and a["n_name_tie"] == 0 and not any(c["name_tie"] for c in a["clades"]),
          "sib_rank puts 2 before 1: 2 is Clade_0.0, 1 Clade_0.1, 3 Clade_0.1.0; nothing flagged")
    b = clades.answer(packed(*tree, sib_rank=[0, 1, 2, 3, 4]), 5, 0.0)
    check([c["name"] for c in b["clades"]] == [c["name"] for c in old["clades"]] and b["n_name_tie"] == 0,
          "sib_rank in row order: row order's names, nothing flagged")
    rng = np.random.default_rng(7)
    hit = 0
    for t in range(40):
        n = int(rng.integers(5, 40))
        par = [-1] + [int(rng.integers(0, i)) for i in range(1, n)]
        tem = np.zeros(n, int)
        for i in range(1, n):
            tem[i] = tem[par[i]] + int(rng.integers(0, 2))
        order = np.lexsort((rng.random(n), tem))       # parents first: tem[child] >= tem[parent], ties random
        pos = np.empty(n, int)
        pos[order] = np.arange(n)
        st = sorted({0} | {int(x) for x in rng.choice(n, n // 3, replace=False)})
        a = clades.answer(packed(par, tem, st, sib_rank=list(pos)), 5, 0.0)
        # the clustering's walk: children by rank, preorder, parent.<i>
        kids = {}
        for i in sorted(range(1, n), key=lambda i: pos[i]):
            kids.setdefault(par[i], []).append(i)
        want, cnt, stack = {}, {}, [(0, None)]
        sts = set(st)
        while stack:
            v, pc = stack.pop()
            if pc is None:
                want[v], cur = "Clade_0", v
            elif v in sts:
                want[v] = f"{want[pc]}.{cnt.get(pc, 0)}"
                cnt[pc] = cnt.get(pc, 0) + 1
                cur = v
            else:
                cur = pc
            stack.extend((c, cur) for c in reversed(kids.get(v, [])))
        hit += {c["root"]: c["name"] for c in a["clades"]} == want and a["n_name_tie"] == 0
    check(hit == 40, f"40 random trees with random same-day ranks: names equal a direct (rank, preorder) walk ({hit})")
    #        0   1   2  3  4     2 has no parent in the phylogeny: a second root, 3 under it
    sr = packed([-1, 0, -1, 2, 0], [0, 1, 1, 2, 3], [0, 1, 2, 3], fl=[1, 1, 1, 1, 1], fv=[1, 2, 3, 4, 5])
    a = clades.answer(sr, 5, 0.0)
    lc = dec(a["lineage_clade"], "<i4").tolist()
    F = dec(a["series"]["f"], "<f4").reshape(a["n_clades"], -1)
    check([c["root"] for c in a["clades"]] == [0, 1] and lc == [0, 1, -1, -1, 0] and a["n_no_clade"] == 2
          and [c["size"] for c in a["clades"]] == [2, 1] and [c["hosts"] for c in a["clades"]] == [2, 1]
          and np.allclose(F[:, 0] * 65535, [6, 2]) and a["singletons"] == 1,
          "a second parentless lineage and its child: no clade (-1), not counted in sizes, hosts or series")
    row = clades.counts_of(sr, 5, 0.0)
    check(row["n_clades"] == 2 and row["singletons"] == 1 and row["n_never_sampled"] == 0, "clade_counts agrees")
    a = clades.answer(packed([-1, -1, 1, 1], [0, 0, 1, 2], [1, 3]), 5, 0.0)
    check(dec(a["lineage_clade"], "<i4").tolist() == [-1, 0, 0, 1] and a["clades"][0]["name"] == "Clade_0",
          "the root is the parentless lineage among the clade starts, not the first row")
    #        0   1  2  3  4     stx: 1 -> 3, 2 -> 1; hosts sum 5
    fl_ = ([-1, 0, 0, 1, 1], [0, 1, 2, 3, 4], [0, 1, 2])
    a = clades.answer(packed(*fl_), 5, 0.5)
    b = clades.answer(packed(*fl_, total_tx=10), 5, 0.5)
    check(a["floor"] == dict(mt=0.5, total_tx=5, min_tx=2.5, total_source="sum_hosts")
          and [c["root"] for c in a["clades"]] == [0, 1], "no total_tx: sum(hosts) 5, floor 2.5, lineage 1 (stx 3) kept")
    check(b["floor"] == dict(mt=0.5, total_tx=10, min_tx=5.0, total_source="record")
          and [c["root"] for c in b["clades"]] == [0], "total_tx 10: floor 5, lineage 1 folds into Clade_0")
    check(clades.counts_of(packed(*fl_, total_tx=10), 5, 0.5)["n_clades"] == 1, "clade_counts uses total_tx too")


def edges(gain, loss):
    """egain/eloss CSR from per-lineage id lists, as export_clade_explorer packs them."""
    out = {}
    for key, rows in (("egain", gain), ("eloss", loss)):
        out[key + "_ptr"] = clades.b64(np.concatenate([[0], np.cumsum([len(r) for r in rows])]), "<u4")
        out[key] = clades.b64([x for r in rows for x in r], "<u4")
    return out


def defining():
    print("defining mutations from egain/eloss (made-up runs; clustering.py since v2.6.44):")
    #  chain 0-1-2-3-4, clades at 0 and 4; hosts std, long, long, std, std; ids A0 B1 C2 D3
    #  0 +D | 1 +B +C | 2 +A -B -D | 3 +B +D -C | 4: root 4 carries {A,B,D}, root 0 {D}
    gain, loss = [[3], [1, 2], [0], [1, 3], []], [[], [], [1, 3], [2], []]
    run = packed([-1, 0, 1, 2, 3], [0, 1, 2, 3, 4], [0, 4], host=[0, 1, 1, 0, 0], nedge=[1, 2, 1, 2, 0])
    old = clades.answer(run, 5, 0.0)
    a = clades.answer(dict(run, **edges(gain, loss)), 5, 0.0)
    c0, c1 = a["clades"]
    check(old["defining_rule"] == "gain_count_legacy" and a["defining_rule"] == "distinct_last_gain",
          "defining_rule: gain_count_legacy without the arrays, distinct_last_gain with them")
    check((old["clades"][1]["nl"], old["clades"][1]["ns"]) == (3, 2), "legacy: every gain on 1..4 counted, nl 3 ns 2")
    check((c1["nl"], c1["ns"], c1["ndef"], c1["p"], c1["vote"], c1["group"]) == (1, 1, 2, 0.5, "mixed", ob.group_of(1, 2)),
          "Clade_0.0: A (plain gain, long 2) and B (gain long 1, loss, regain std 3: once, std) define it; "
          "C (gain then loss) and D (on the parent root, lost and regained) do not: nl 1 ns 1")
    check((c0["nl"], c0["ns"], c0["ndef"], c0["vote"], c0["labels"]["vote"]) == (0, 1, 1, "standard", "founder"),
          "Clade_0: its root's own D, credited to the root (standard)")
    b = clades.answer(dict(run, **edges(gain, loss), starts={"5": clades.b64([0, 2, 4], "<u4")}), 5, 0.0)
    check([(c["nl"], c["ns"]) for c in b["clades"]] == [(0, 1), (2, 0), (0, 2)],
          "a start at 2 splits the segment: 0.0 gets C, A (long 1, 2; B gained then lost, D on the parent root), "
          "0.0.0 gets B and D (std 3; root 2 lacks both)")
    # random phylogenies with back-mutation and a support floor against the clustering itself
    import random
    import pandas as pd
    rng, hit, old_hit, n_cl = random.Random(11), 0, 0, 0
    for t in range(60):
        rows = [("wt", None, {}, "standard", 0.0)]
        for i in range(1, rng.randrange(30, 300)):
            p_ = rng.choice(rows)
            g = dict(p_[2])
            if g and rng.random() < 0.3:
                g.pop(rng.choice(sorted(g)))
            else:
                g[rng.randrange(8)] = rng.choice("ACGT")
            rows.append((f"L{i}", p_[0], g, rng.choice(["standard", "long_shedder"]), p_[4] + rng.random()))
        df = pd.DataFrame(rows, columns=["Lineage_name", "Lineage_parent", "Genome", "Host_type", "Time_emergence"])
        df = df.sort_values("Time_emergence", kind="mergesort").reset_index(drop=True)
        names = list(df["Lineage_name"])
        idx = {x: i for i, x in enumerate(names)}
        par = [idx.get(x, -1) for x in df["Lineage_parent"]]
        l2m = compute.cl.build_lineage_to_mutation_dict(df)
        mid, gain, loss = {}, [], []
        for i, x in enumerate(names):
            pm = l2m[names[par[i]]] if par[i] >= 0 else frozenset()
            gain.append(sorted(mid.setdefault(m, len(mid)) for m in l2m[x] - pm))
            loss.append(sorted(mid.setdefault(m, len(mid)) for m in pm - l2m[x]))
        hosts = [rng.randrange(0, 4) for _ in names]
        stx = list(hosts)
        for i in range(len(names) - 1, 0, -1):
            stx[par[i]] += stx[i]
        k, mt = rng.choice([2, 3, 4]), rng.choice([0.0, 0.02, 0.1])
        _c, _l, pcm, meta = compute.cl.cluster_lin_into_clades_with_meta(
            df, shared_mut_threshold=k, support=dict(zip(names, stx)), min_support=mt * sum(hosts))
        st = compute.cl.cluster_lin_into_clades_with_meta(df, shared_mut_threshold=k)[3]["root_lineage"]
        rec = packed(par, range(len(names)), [idx[x] for x in st], k=k, sib_rank=list(range(len(names))),
                     host=[int(h.startswith("long")) for h in df["Host_type"]], hosts=hosts,
                     total_tx=sum(hosts), nedge=[min(255, len(g)) for g in gain], **edges(gain, loss))
        a = clades.answer(rec, k, mt)
        want = {c: (sum(str(h).startswith("long") for h in pcm[c]["host_type"]), len(pcm[c])) for c in meta["clade"]}
        hit += {c["name"]: (c["nl"], c["ndef"]) for c in a["clades"]} == want
        old = clades.answer({x: v for x, v in rec.items() if x not in clades.EDGE}, k, mt)
        old_hit += {c["name"]: (c["nl"], c["ndef"]) for c in old["clades"]} == want
        n_cl += len(want)
    check(hit == 60, f"60 random phylogenies with back-mutation, k 2-4, m_T 0/2%/10%: names, nl, ndef "
                     f"equal the clustering's per_clade_mut_df ({hit}; {n_cl} clades)")
    check(old_hit < 60, f"the same records without egain/eloss (nedge): {old_hit} of 60 equal, so the test can fail")


STATE_COMMIT = "817cb48"   # v2.6.53, before in_daily


def daily_sim(rng, n_lo=30, n_hi=200):
    """A made-up simulation as om would read it: phylogeny with back-mutation,
    lineage_frequency rows (some at frequency 0) for a random subset of
    lineages, individuals and trajectory."""
    import pandas as pd
    rows = [("wt", None, {}, "standard", 0.0)]
    for i in range(1, rng.randrange(n_lo, n_hi)):
        p_ = rng.choice(rows)
        g = dict(p_[2])
        if g and rng.random() < 0.3:
            g.pop(rng.choice(sorted(g)))
        else:
            g[rng.randrange(20)] = rng.choice("ACGT")
        rows.append((f"L{i}", p_[0], g, rng.choice(["standard", "long_shedder"]), p_[4] + rng.random()))
    ph = pd.DataFrame(rows, columns=["Lineage_name", "Lineage_parent", "Genome", "Host_type", "Time_emergence"])
    names = list(ph["Lineage_name"])
    lf = [(x, float(t), rng.choice([0.0, rng.random()])) for x in names if rng.random() < 0.6
          for t in sorted(rng.sample(range(31), rng.randrange(1, 4)))]
    lf = pd.DataFrame(lf or [("wt", 0.0, 1.0)], columns=["Lineage_name", "Time_sampling", "Frequency_at_t"])
    m = 3 * len(names)
    ind = pd.DataFrame(dict(inherited_lineage=[rng.choice(names) for _ in range(m)],
                            parent=["root" if j < 5 else "h" for j in range(m)],
                            t_infection=[rng.random() * 30 for _ in range(m)],
                            type=[rng.choice(["standard", "long_shedder"]) for _ in range(m)]))
    traj = pd.DataFrame(dict(time=np.arange(31.0), infected=np.full(31, 10), susceptibles=np.full(31, 90)))
    return dict(ph=ph, lf=lf, ind=ind, traj=traj)


def daily(top):
    print("in_daily: run_clades drops the clades the clade build drops (made-up simulations through "
          "the exporter, compute.run_context, compute._one and check_run_clades):")
    import random
    import export_clade_explorer as ece
    om, pre = compute.om, compute.pre
    names_ = ("read_phylogenetic_data", "read_lineage_frequency", "read_individuals_data",
              "read_final_time", "read_simulation_trajectory")
    real = {x: getattr(om, x) for x in names_}
    real_pre = (pre.phi_day, pre.phi_of)
    sim = {}
    om.read_phylogenetic_data = lambda s: sim["ph"].copy()
    om.read_lineage_frequency = lambda s: sim["lf"].copy()
    om.read_individuals_data = lambda s: sim["ind"].copy()
    om.read_final_time = lambda s: 30.0
    om.read_simulation_trajectory = lambda s: sim["traj"].copy()
    pre.phi_day, pre.phi_of = (lambda s: 0.0), (lambda t: 0.0)
    src = subprocess.run(["git", "-C", ROOT, "show", f"{STATE_COMMIT}:figures_data_processing/clades.py"],
                         capture_output=True, text=True)
    f = os.path.join(top, "test_clades_daily_state.py")
    open(f, "w").write(src.stdout)
    spec = importlib.util.spec_from_file_location("test_clades_daily_state", f)
    sc_ = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(sc_)
    store = os.path.join(top, "test_clades_daily_store")
    rd = os.path.join(store, "runs")
    os.makedirs(rd)
    KM = [(3, 0.0), (5, 0.0), (3, 0.02), (5, 0.05), (3, 0.1)]   # k among the exporter's THRESHOLDS
    rng, recs, index = random.Random(5), [], []
    eq_ctx = eq_old = sup = drops = n_rec = neg = 0
    try:
        for t in range(30):
            sim.update(daily_sim(rng))
            seed = f"test_daily_seed_{t:04d}"
            tag, _sz, err, run = ece._export_seed(("SOT", seed, rd))
            if err:
                check(False, f"{seed}: export failed: {err}")
                continue
            o = json.load(open(os.path.join(rd, f"{tag}.json")))
            index.append(dict(tag=tag, scenario="SOT", seed=seed, **run))
            ph = sim["ph"].sort_values("Time_emergence", kind="mergesort")
            want = ph["Lineage_name"].isin(set(sim["lf"]["Lineage_name"])).to_numpy()
            n_rec += np.array_equal(dec(o["in_daily"], "u1").astype(bool), want)
            bare = {x: v for x, v in o.items() if x != "in_daily"}
            per = {}
            for k, mt in KM:
                ctx, err = compute.run_context(seed, k, "post", mt)
                a, b = clades.answer(o, k, mt), clades.answer(bare, k, mt)
                eq_ctx += sorted(map(str, ctx["cols"])) == sorted(c["name"] for c in a["clades"])
                eq_old += json.dumps(b) == json.dumps(sc_.answer(bare, k, mt)) \
                    and json.dumps(clades.counts_of(bare, k, mt)) == json.dumps(sc_.counts_of(bare, k, mt))
                gone = {c["name"] for c in b["clades"]} - {c["name"] for c in a["clades"]}
                sup += gone <= {c["name"] for c in b["clades"] if c["never_sampled"]} \
                    and len(gone) == a["n_unseen_dropped"] == clades.counts_of(o, k, mt)["n_unseen_dropped"]
                drops += a["n_unseen_dropped"]
                neg += int((dec(a["lineage_clade"], "<i4") < 0).sum()) == a["n_no_clade"] + a["n_unseen_lineages"] \
                    and a["n_unseen_lineages"] == clades.counts_of(o, k, mt)["n_unseen_lineages"]
                per[(k, mt)] = compute._one(("SOT", seed, dict(compute.DEFAULTS, k=k, mt=mt, window="post"),
                                             [(15.0, 0.1)]))[2][(15.0, 0.1)]
            recs.append(per)
        n = len(recs) * len(KM)
        check(n_rec == len(recs) == 30, f"the exporter's in_daily is 'any row in lineage_frequency', rows at "
              f"frequency 0 included, in its sorted row order ({n_rec}/30)")
        check(eq_ctx == n, f"with in_daily the clade names equal compute.run_context's kept `cols` ({eq_ctx}/{n}); "
              f"{drops} unseen clades dropped over the cases")
        check(drops > 0, "the made-up simulations do hold unseen clades, so the test can fail")
        check(eq_old == n, f"without in_daily: answer and counts byte-identical to {STATE_COMMIT}'s ({eq_old}/{n})")
        check(neg == n, f"every lineage_clade -1 is n_no_clade + n_unseen_lineages, and counts_of agrees ({neg}/{n})")
        check(sup == n, f"the dropped clades are exactly n_unseen_dropped, in both answers, and each is flagged "
              f"never_sampled without the field ({sup}/{n})")
        json.dump(dict(thresholds=ece.THRESHOLDS, n_times=ece.N_TIMES, seeds=index),
                  open(os.path.join(rd, "index.json"), "w"))
        for k, mt in KM:
            p = dict(compute.DEFAULTS, k=k, mt=mt, window="post")
            d = panels._build_dir(store, p)
            os.makedirs(d)
            json.dump(dict(scenario="SOT", runs=[r[(k, mt)] for r in recs]), open(os.path.join(d, "clades_SOT.json"), "w"))
            json.dump(dict(params=p, key=compute.params_key(p), code=compute.code_hash(), scenarios=["SOT"]),
                      open(os.path.join(d, "index.json"), "w"))
        rep = crc.check(store, [k for k, _ in KM], [m for _, m in KM], os.path.join(top, "test_clades_daily_memo"))
        check(rep["cases"] == n and rep["matched"] == n and not rep["diffs"],
              f"check_run_clades on the exported records and compute._one's builds: {rep['matched']}/{rep['cases']} "
              "cases match, no differences")
        for fn in glob.glob(os.path.join(rd, "*__test_daily_seed_*.json")):
            o = json.load(open(fn))
            o.pop("in_daily")
            json.dump(o, open(fn, "w"))
        rep = crc.check(store, [k for k, _ in KM], [m for _, m in KM], os.path.join(top, "test_clades_daily_memo_bare"))
        check(rep["diffs"] and crc.all_explained(rep)
              and all(bad == ["names:only_ours"] for *_x, bad, _e in rep["diffs"]),
              f"the same records without in_daily: {len(rep['diffs'])} cases differ, only by names run_clades "
              "holds extra, all flagged never_sampled")
    finally:
        for x, v in real.items():
            setattr(om, x, v)
        pre.phi_day, pre.phi_of = real_pre
    #        0   1  2  3  4  5     clades 0, 1, 2, 3 (under 1); 4 in 2, 5 in 3
    run = packed([-1, 0, 0, 1, 2, 3], [0, 1, 2, 3, 4, 5], [0, 1, 2, 3],
                 fl=[1, 0, 1, 1, 1, 1], fv=[1, 2, 3, 4, 5], in_daily=clades.b64([1, 0, 1, 1, 0, 1], "u1"))
    a = clades.answer(run, 5, 0.0)
    b = clades.answer({x: v for x, v in run.items() if x != "in_daily"}, 5, 0.0)
    F, G = (dec(x["series"]["f"], "<f4").reshape(x["n_clades"], -1) for x in (a, b))
    check([c["name"] for c in b["clades"]] == ["Clade_0", "Clade_0.0", "Clade_0.1", "Clade_0.0.0"]
          and [(c["id"], c["name"], c["parent"], c["is_root"]) for c in a["clades"]]
          == [(0, "Clade_0", -1, True), (1, "Clade_0.1", 0, False), (2, "Clade_0.0.0", -1, False)],
          "lineage 1 has no daily row: Clade_0.0 dropped; its child Clade_0.0.0 keeps its name, is_root false, "
          "parent -1; ids renumbered")
    check(dec(a["lineage_clade"], "<i4").tolist() == [0, -1, 1, 2, 1, 2] and a["n_no_clade"] == 0
          and a["n_unseen_dropped"] == 1 and a["n_unseen_lineages"] == 1 and a["n_clades"] == 3 and np.array_equal(F, G[[0, 2, 3]]),
          "the dropped clade's lineage gets lineage_clade -1 (n_no_clade still counts second roots only); "
          "series rows are the kept clades'")
    check(clades.counts_of(run, 5, 0.0)["n_unseen_lineages"] == 1
          and "n_unseen_lineages" not in clades.counts_of({x: v for x, v in run.items() if x != "in_daily"}, 5, 0.0),
          "clade_counts' row carries n_unseen_lineages with in_daily only")
    check("unseen" in a["notes"] and "n_unseen_dropped" not in b and "n_unseen_lineages" not in b and "unseen" not in b["notes"]
          and set(b["notes"]) == set(clades.NOTES), "notes.unseen and n_unseen_dropped only with in_daily")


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


def no_series(top, store):
    print("series=0 and scenario_clades (made-up store):")
    memo = os.path.join(top, "test_clades_memo_series")
    real, calls = clades.answer, []
    clades.answer = lambda *a: calls.append(1) or real(*a)
    try:
        for sc in ("SOT", "control"):
            for i in range(5):
                for k, mt in ((5, 0.0), (7, 0.01)):
                    q = dict(scenario=sc, seed=i, k=k, mt=mt)
                    n = len(calls)
                    first = clades.run_clades(store, dict(q, series="0"), memo=memo)
                    full = clades.run_clades(store, q, memo=memo)
                    want = {x: v for x, v in full.items() if x != "series"}
                    check(len(calls) == n + 1 and "series" in full and first == want,
                          f"{sc} {i} k={k} mt={mt}: series=0 first, then the full answer from the same memo entry", quiet=True)
                    for flag_ in ("0", "false", "False", " FALSE ", 0):
                        cold = clades.run_clades(store, dict(q, series=flag_), memo=os.path.join(memo, f"c{flag_!r}"))
                        warm = clades.run_clades(store, dict(q, series=flag_), memo=memo)
                        check("series" not in cold and cold == warm == want,
                              f"{sc} {i} k={k} mt={mt} series={flag_!r}: the full answer minus series", quiet=True)
                    check("series" in clades.run_clades(store, dict(q, series="1"), memo=memo)
                          and "series" in clades.run_clades(store, dict(q, series="true"), memo=memo),
                          f"{sc} {i}: series=1/true keeps series", quiet=True)
        check(len(calls) == 20 * 6, f"one memo entry serves both: {len(calls)} computations for 20 cases "
              "(1 shared + 5 cold spellings each)")
        check(True, "20 run x (k, m_T) cases x series '0'/'false'/'False'/' FALSE '/0: the full answer minus series, "
              "cold and from the memo; '1'/'true' keep it")
        top_keys = {"kind", "scenario", "k", "mt", "floor_rule", "runs", "origin_rules", "notes"}
        run_keys = {"seed_index", "seed", "n_lineages", "n_no_clade", "n_base", "floor", "lineage_clade", "clades", "n_clades",
                    "singletons", "singleton_pct", "n_never_sampled", "n_name_tie", "defining_rule"}
        for sc in ("SOT", "control"):
            for k, mt in ((5, 0.0), (7, 0.01), (10, 0.1)):
                q = dict(scenario=sc, k=k, mt=mt)
                n = len(calls)
                a = clades.scenario_clades(store, q, memo=memo)
                per = [clades.run_clades(store, dict(q, seed=i), memo=memo) for i in range(len(a["runs"]))]
                check(set(a) == top_keys and a["kind"] == "scenario_clades" and (a["scenario"], a["k"], a["mt"]) == (sc, k, mt)
                      and a["floor_rule"] == clades.FLOOR_RULE and "m_T" in a["floor_rule"]
                      and all(set(r) == run_keys for r in a["runs"])
                      and all(r == {x: v for x, v in p_.items() if x not in clades._TOP} for r, p_ in zip(a["runs"], per))
                      and all((p_["scenario"], p_["k"], p_["mt"], p_["origin_rules"], p_["notes"])
                              == (sc, k, mt, a["origin_rules"], a["notes"]) for p_ in per),
                      f"{sc} k={k} mt={mt}: scenario_clades' {len(a['runs'])} runs equal run_clades' minus series and the top fields")
                cc = clades.clade_counts(store, q, memo=memo)
                order = [r["seed"] for r in panels.run_index(store)["scenarios"][sc]]
                check([(r["seed_index"], r["seed"]) for r in a["runs"]] == [(r["seed_index"], r["seed"]) for r in cc["runs"]]
                      == list(enumerate(order))
                      and all(r[x] == c[x] for r, c in zip(a["runs"], cc["runs"]) for x in c),
                      f"{sc} k={k} mt={mt}: order and counts equal clade_counts'", quiet=True)
        check(True, "scenario_clades' order (seed_index, seed) and counts equal clade_counts' and /api/runs, 6 cases")
        n = len(calls)
        before = len(os.listdir(os.path.join(memo, "cache", "_explore")))
        clades.scenario_clades(store, dict(scenario="SOT", k=5, mt=0.0), memo=memo)
        check(len(calls) == n and len(os.listdir(os.path.join(memo, "cache", "_explore"))) == before,
              "scenario_clades from run_clades' memo: no computation, no new memo file")
        fresh = os.path.join(top, "test_clades_memo_scen")
        clades.scenario_clades(store, dict(scenario="SOT", k=5, mt=0.0, seeds="1,3"), memo=fresh)
        fl = sorted(os.listdir(os.path.join(fresh, "cache", "_explore")))
        check(len(fl) == 2 and all(f.startswith(clades.TAG + "_") for f in fl),
              f"a cold scenario_clades writes only run_clades' per-run memo: {fl}")
    finally:
        clades.answer = real
    runs = panels.run_index(store)["scenarios"]["SOT"]
    names = [r["seed"] for r in runs]
    sel = lambda s: [r["seed_index"] for r in clades.scenario_clades(store, dict(scenario="SOT", k=7, mt=0.01, seeds=s),
                                                                    memo=memo)["runs"]]
    for s, want in ((None, [0, 1, 2, 3, 4]), ("", [0, 1, 2, 3, 4]), ("3", [3]), ("3,1", [1, 3]), ("0-2", [0, 1, 2]),
                    ("4, 1-2,1", [1, 2, 4]), (names[2], [2]), (f"{names[4]},0", [0, 4]), (f"1-1,{names[1]}", [1]),
                    ("0-4", [0, 1, 2, 3, 4])):
        check(sel(s) == want, f"seeds={s!r}: {want}")
    check(clades.pick_seeds(None, runs) == list(range(5)), "pick_seeds(None): every run")
    for s in ("5", "-1", "3-1", "0-5", "seed_9999", "made-up", "1,x", "1.5", "a-b"):
        try:
            clades.scenario_clades(store, dict(scenario="SOT", k=7, mt=0.01, seeds=s), memo=memo)
            check(False, f"seeds={s!r} raises ValueError")
        except ValueError as e:
            check(True, f"seeds={s!r} raises ValueError: {e}")
    shutil.rmtree(memo)


def fields_sel(top, store):
    print("fields (made-up store):")
    memo = os.path.join(top, "test_clades_memo_fields")
    real, calls = clades.answer, []
    clades.answer = lambda *a: calls.append(1) or real(*a)
    try:
        full = {(sc, i, k, mt): clades.run_clades(store, dict(scenario=sc, seed=i, k=k, mt=mt), memo=memo)
                for sc in ("SOT", "control") for i in range(5) for k, mt in ((5, 0.0), (7, 0.01))}
        a0 = clades.run_clades(store, dict(scenario="SOT", seed=0, k=5, mt=0.0), memo=memo)
        check(set(a0["clades"][0]) == set(clades.CLADE_FIELDS) and len(a0["clades"][0]) == len(clades.CLADE_FIELDS),
              "CLADE_FIELDS lists every per-clade field")
        n, m = len(calls), 0
        for fl in ("root,is_root,p,labels", "id", "name", " vote , group,vote", ",".join(clades.CLADE_FIELDS)):
            want = {x.strip() for x in fl.split(",")} | {"id"}
            for (sc, i, k, mt), f in full.items():
                for ser in ("1", "0"):
                    a = clades.run_clades(store, dict(scenario=sc, seed=i, k=k, mt=mt, fields=fl, series=ser), memo=memo)
                    exp = dict(f, clades=[{x: v for x, v in c.items() if x in want} for c in f["clades"]])
                    if ser == "0":
                        exp.pop("series")
                    m += 1
                    check(a == exp and all(list(c) == [x for x in clades.CLADE_FIELDS if x in want] for c in a["clades"]),
                          f"{sc} {i} k={k} mt={mt} fields={fl!r} series={ser}", quiet=True)
        for fl in (None, "", " , "):
            check(clades.run_clades(store, dict(scenario="SOT", seed=1, k=7, mt=0.01, fields=fl), memo=memo)
                  == full[("SOT", 1, 7, 0.01)], f"fields={fl!r}: every field")
        check(len(calls) == n, f"{m} selections: the full records projected onto the fields (id always), "
              "from the same memo entry, no computation")
        for sc in ("SOT", "control"):
            for k, mt in ((5, 0.0), (7, 0.01)):
                q = dict(scenario=sc, k=k, mt=mt)
                a, b = (clades.scenario_clades(store, dict(q, fields=fl), memo=memo) for fl in (None, "root,is_root,p,labels"))
                cc = clades.clade_counts(store, q, memo=memo)
                check(len(calls) == n and len(a["runs"]) == len(b["runs"]) == len(cc["runs"])
                      and all({x: v for x, v in rb.items() if x != "clades"} == {x: v for x, v in ra.items() if x != "clades"}
                              and rb["clades"] == [{x: c[x] for x in ("id", "root", "p", "is_root", "labels")} for c in ra["clades"]]
                              and all(rb[x] == rc[x] for x in rc)
                              for ra, rb, rc in zip(a["runs"], b["runs"], cc["runs"]))
                      and {x: v for x, v in a.items() if x != "runs"} == {x: v for x, v in b.items() if x != "runs"},
                      f"{sc} k={k} mt={mt}: scenario_clades fields=root,is_root,p,labels: the projection, "
                      "order and per-run counts unchanged")
    finally:
        clades.answer = real
    for fl in ("root,bogus", "series", "ID", "labels.frac", "clades"):
        for fn, q in ((clades.run_clades, dict(scenario="SOT", seed=0)), (clades.scenario_clades, dict(scenario="SOT"))):
            try:
                fn(store, dict(q, k=7, mt=0.01, fields=fl), memo=os.path.join(top, "test_clades_memo_fields_err"))
                check(False, f"{fn.__name__} fields={fl!r} raises ValueError")
            except ValueError as e:
                check(True, f"{fn.__name__} fields={fl!r} raises ValueError: {str(e)[:60]}")
    check(not os.path.exists(os.path.join(top, "test_clades_memo_fields_err")), "a bad fields value computes and writes nothing")
    shutil.rmtree(memo)


def memo_key(top):
    print(f"run_clades' memo key as at {KEY_COMMIT}:")
    src = subprocess.run(["git", "-C", ROOT, "show", f"{KEY_COMMIT}:figures_data_processing/clades.py"],
                         capture_output=True, text=True)
    if src.returncode:
        check(False, f"git show {KEY_COMMIT} failed")
        return
    f = os.path.join(top, "test_clades_clades_base.py")
    open(f, "w").write(src.stdout)
    spec = importlib.util.spec_from_file_location("test_clades_clades_base", f)
    bc = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(bc)
    check(bc.own_hash() != clades.own_hash(), f"clades.own_hash re-keyed in v2.6.43 (sib_rank, second root, total_tx): {clades.own_hash()}")
    store = os.path.join(top, "test_clades_store")
    seen, real = [], explore._xmemo
    explore._xmemo = lambda st, tag, parts, deps, build: seen.append(json.dumps([st, tag, parts, deps])) or dict(clades=[])
    try:
        for q in (dict(scenario="SOT", seed=1, k=7, mt=0.01), dict(scenario="control", seed=0, k=5, mt=0.0)):
            for m in (bc, clades):
                m.run_clades(store, q, memo="m")
            clades.run_clades(store, dict(q, series="0"), memo="m")
            clades.run_clades(store, dict(q, series="0", fields="root,is_root,p,labels"), memo="m")
            clades.run_clades(store, dict(q, fields="name"), memo="m")
    finally:
        explore._xmemo = real
    own = {bc.own_hash(), clades.own_hash()}
    strip = lambda k: (lambda j: json.dumps(j[:2] + [["OWN" if x in own else x for x in j[2]]] + j[3:]))(json.loads(k))
    seen = [strip(k) for k in seen]
    check(len(seen) == 10 and len(set(seen[:5])) == 1 and len(set(seen[5:])) == 1 and seen[0] != seen[5],
          "the key _xmemo gets (store, tag, parts, deps), own_hash aside, is the same at 3278f4d, now, "
          "now with series=0, and with fields")


def checker(store):
    print("check_run_clades.py (made-up store, one build run tampered):")
    rep = crc.check(store, [5, 7, 10], [0.0, 0.01, 0.05, 0.1], os.path.join(os.path.dirname(store), "test_crc_memo"))
    crc.report(rep)
    n = 2 * 5 * len(BUILT)
    check(rep["builds"] == [list(b) for b in BUILT], "the three readable builds found, the stale one skipped")
    check(rep["cases"] == n and rep["matched"] == n - 1, f"{n} cases, {n - 1} matched")
    check(len(rep["runs"]) == 10 and sum(rep["runs"].values()) == 9, "10 runs, 9 matched")
    check([d[:5] for d in rep["diffs"]] == [[*TAMPER, ["names:only_ours", "names:only_build", "nlong"]]],
          f"the tampered case caught, with its fields: {[d[:5] for d in rep['diffs']]}")
    ex = rep["diffs"][0][5]
    check(ex["clades"] == 3 and ex["explained"] <= 2 and not crc.all_explained(rep),
          f"3 differing clades, the build-only name unexplained: {ex}")
    a = clades.answer(json.load(open(os.path.join(store, "runs", "SOT__made-up-tree-12.json"))), 7, 0.01)
    fake = dict(seed="x", clades=[dict(c=c["id"], name=c["name"], nlin=c["size"] + 1, nlong=c["nl"], ndef=c["ndef"],
                                       ntx=c["hosts"], founding=c["is_root"])
                                  for c in a["clades"] if not c["never_sampled"]])
    for c in a["clades"]:
        c["name_tie"] = not c["is_root"]
    bad, ex = crc.compare(a, fake)
    want = dict(clades=len(a["clades"]), never_sampled=sum(c["never_sampled"] for c in a["clades"]),
                name_tie=len(a["clades"]) - 1,
                explained=sum(c["never_sampled"] or c["name_tie"] for c in a["clades"]))
    check(ex == want and bad == ["names:only_ours", "size"] if want["never_sampled"] else ex == want,
          f"compare counts the flags of the clades it finds differing: {ex}")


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
    allowed = {"CHANGELOG", "setup.py", "BACKLOG.md", "figures_data_processing/clades.py",
               "figures_data_processing/test_episodes_means.py",
               "figures_data_processing/check_run_clades.py", "figures_data_processing/test_clades.py",
               "figures_data_processing/outbreaks.py", "figures_data_processing/panels.py",
               "figures_data_processing/test_outbreaks.py", "figures_data_processing/test_step5.py",
               # v2.6.42, merged from r-switch: the exporter's sib_rank/total_tx, the runs/ refresh, fig1 daily
               "BACKLOG.md", "figures_data_processing/README.md", "figures_data_processing/export_clade_explorer.py",
               "figures_data_processing/slurm_refresh_runs.sh", "figures_data_processing/fig1.py",
               "figures_data_processing/test_fig1_mirrors_pipeline.py",
               # v2.6.44, merged from r-switch: one definition of defining mutations (re-keys every build)
               "simplicity/clustering.py", "tests/test_clustering_defining.py",
               # v2.6.50, merged from r-switch: loud memo writes, explore time limits (no key changes)
               "figures_data_processing/explore.py", "figures_data_processing/warm_explore.py",
               "figures_data_processing/warm_panels.py", "figures_data_processing/test_memo_unsaved.py",
               "figures_data_processing/run_precompute.sh", "figures_data_processing/slurm_explore.sh",
               # v2.6.51, merged from r-switch: explore after tx and runs, atomic exporter writes (tx alias, no key changes)
               "figures_data_processing/codehash.py", "figures_data_processing/export_transmissions.py",
               "figures_data_processing/prep/atomic_json.py", "figures_data_processing/prepare.py",
               "figures_data_processing/slurm_tx.sh", "figures_data_processing/slurm_runs.sh",
               "figures_data_processing/slurm_warm.sh", "figures_data_processing/test_codehash_notes.py",
               "figures_data_processing/test_precompute_order.py",
               # v2.6.53: warm_explore warms run_clades and the default outbreaks (no key changes)
               "figures_data_processing/test_warm_answers.py",
               # v2.6.54: in_daily, run_clades drops unseen clades as the build does (run_clades/clade_counts re-key only)
               "figures_data_processing/README.md",
               # v2.7.1: the global-clock diagnostic, standalone under tests/ (on no key)
               "tests/global_clock_floor.py", "tests/global_clock_floor.sh"}
    check(set(diff) <= allowed, f"tracked files changed since {BASE_COMMIT}: {sorted(diff)}")
    bp = base_module(top, "figures_data_processing/panels.py", "test_clades_panels_base")
    be = base_module(top, "figures_data_processing/explore.py", "test_clades_explore_base")
    bo = base_module(top, "figures_data_processing/outbreaks.py", "test_clades_outbreaks_base")
    if None in (bp, be, bo):
        check(False, f"git show {BASE_COMMIT} failed")
        return
    now = {t: panels.scoped_hash(t) for t in panels.MEMO_DEPS}
    base = {t: bp.scoped_hash(t) for t in bp.MEMO_DEPS}
    check(set(base) == set(now) and {t for t in base if base[t] != now[t]} == RE_KEYED_2639,
          f"every panels.scoped_hash as at {BASE_COMMIT} but {sorted(RE_KEYED_2639)}")
    ek = lambda m: {"panel": ch.names_hash(vars(m), ob._panel_deps()),
                    "meta": ch.names_hash(vars(m), ("_run_meta_build", "_hosts_of"))}
    check(ek(be) == ek(explore), f"explore's panel and meta hashes as at {BASE_COMMIT}: {ek(explore)}")
    check(bo.own_hash() != ob.own_hash(), f"outbreaks.own_hash re-keyed in v2.6.39: {ob.own_hash()}")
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
        flags()
        pipeline_rules()
        defining()
        daily(top)
        store = make_store(top)
        if a.keep_store:
            dst = os.path.join(a.keep_store, "test_clades_store")
            shutil.copytree(store, dst)
            print(f"  made-up store kept at {dst}")
        checker(store)
        memo_and_counts(top, store)
        no_series(top, store)
        fields_sel(top, store)
        memo_key(top)
    finally:
        shutil.rmtree(top)
    print(f"\n{ok} ok, {fail} failed")
    sys.exit(1 if fail else 0)


if __name__ == "__main__":
    main()
