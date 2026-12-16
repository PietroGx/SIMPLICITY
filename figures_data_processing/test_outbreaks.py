"""outbreaks.py against the page it replaces: test_reference_page/ (the pinned
set) holds the page's outputs on made-up explore_panel answers; every case must
match, floats to 1e-9 relative. Then the grid against the same cases, the memo
(a second call is read from disk, explore_panel asked once) and the existing
memo keys (panels' scoped hashes and explore's, unchanged since BASE_COMMIT).
Works in a throwaway directory, never on Data/.

    python figures_data_processing/test_outbreaks.py [--full DIR] [--dir DIR]

--full DIR: also the page's whole F x H x pick x gate grid, written by
SIMPLICITY-suite `node tools/studio/checks/reference_outputs.js --out DIR`.
"""
import argparse, importlib.util, json, math, os, shutil, subprocess, sys, tempfile, time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path[:0] = [HERE, ROOT]
import panels                                                     # noqa: E402
import explore                                                    # noqa: E402
import outbreaks as ob                                            # noqa: E402
from experiment import Experiment                                 # noqa: E402

PINNED = os.path.join(HERE, "test_reference_page")
BASE_COMMIT = "ab0d256"   # v2.6.34, before outbreaks.py
RE_KEYED_SINCE = {"p2", "episodes"}   # v2.6.36, Figure 3's violin and intensity ratio (test_step5.py); v2.6.45 episodes means
GATES = {"off": (False, "trunc"), "start": (True, "start"), "trunc": (True, "trunc")}
MEASURES = {"breakouts": "outbreaks", "cryptic": "cryptic"}
ok = fail = 0
bad = []


def check(cond, what):
    global ok, fail
    ok, fail = ok + bool(cond), fail + (not cond)
    print(f"  {'ok  ' if cond else 'FAIL'} {what}")


def dec(x):
    if isinstance(x, str) and x in ("NaN", "Infinity", "-Infinity"):
        return float(x.replace("Infinity", "inf"))
    if isinstance(x, list):
        return [dec(v) for v in x]
    if isinstance(x, dict):
        return {k: dec(v) for k, v in x.items()}
    return x


def load(d, name):
    with open(os.path.join(d, f"{name}.json")) as fh:
        return dec(json.load(fh))


def same(a, b):
    """Page value a, ours b. NaN and None both mean "no value"."""
    miss = lambda v: v is None or (isinstance(v, float) and math.isnan(v))
    if miss(a) or miss(b):
        return miss(a) and miss(b)
    if isinstance(a, bool) or isinstance(b, bool):
        return a is b
    if isinstance(a, (int, float)) and isinstance(b, (int, float)):
        return math.isclose(a, b, rel_tol=1e-9, abs_tol=1e-12)
    return a == b


class Case:
    def __init__(self, item, cid):
        self.item, self.cid, self.miss = item, cid, []

    def eq(self, field, page, ours):
        if not same(page, ours):
            self.miss.append(f"{self.item} {self.cid} {field}: page {page!r}, ours {ours!r}")

    def done(self):
        bad.extend(self.miss)
        return not self.miss


def cid(s):
    return "|".join(f"{k}={s[k]}" for k in ("F", "H", "pick", "gate", "cell") if k in s)


def run(inp, s):
    burnin, gate = GATES[s["gate"]]
    return ob.outbreaks_of(inp, s["F"], s["H"], s["pick"], burnin, gate)


# ------------------------------------------------------------------ the items

def a3(d):
    j = load(d, "A3")
    n = sum(ob.group_of(c["inputs"]["nl"], c["inputs"]["nd"]) == c["output"] for c in j["cases"])
    return n, len(j["cases"])


A7_MAP = dict(tem="tem", start="start", clamped="clamped", hidden="hidden", hEnd="h_end", launch="launch",
              peak="peak", pre="pre", peakDay="peak_day", rise="rise", cry="cryptic")


def a7(d):
    j = load(d, "A7")
    eps = {k: [[e["aDay"], e["top"], e["amp"], e["days"], e["pre"], e.get("bDay")] for e in v]
           for k, v in j["inputs"]["eps"].items()}
    n = 0
    for c in j["cases"]:
        s, i, o = c["settings"], c["inputs"], c["output"]
        k = Case("A7", cid(s) + f"|eps={i['eps']}|tem={i['tem']}|gate={i['gate']}|tCross={i['tCross']}")
        e = eps[i["eps"]]
        k.eq("breakoutPick", o["breakoutPick"], ob.pick_episode(e, s["F"], s["pick"]))
        b = ob.outbreak_of(e, i["tem"], s["F"], s["H"], s["pick"], i["gate"], i["tCross"])
        if (o["breakoutOf"] is None) != (b is None):
            k.eq("breakoutOf", o["breakoutOf"], b)
        elif b is not None:
            for pf, f in A7_MAP.items():
                k.eq(pf, o["breakoutOf"].get(pf), b[f])
        n += k.done()
    g = 0
    for c in j["sdGateDay"]:
        i = c["inputs"]
        k = Case("A7.sdGateDay", str(i))
        k.eq("sdGateDay", c["output"], ob.gate_day(i["burnin"], i["sdGate"], i["phi"]))
        g += k.done()
    return n + g, len(j["cases"]) + len(j["sdGateDay"])


A8_EV1 = dict(t="hidden", clamped="clamped", a="start", launch="launch", rise="rise", top="peak", cry="cryptic",
              tCross="t_cross", ih="hidden_intra", bh="hidden_between", pk="peak_day", tp="time_to_peak")
A8_ALL = dict(seed="seed", nl="nlong", nd="ndef", cls="group", tem="tem", name="name", tEm="t_emerge", tTx="t_tx1")


def a8_case(c, inp, sc):
    k = Case("A8", cid(c["settings"]))
    o = c["output"]
    for s, pg in o["p3Breakouts"].items():
        ours = sc[s]
        k.eq(f"{s}.nRuns", pg["nRuns"], ours["n_runs"])
        k.eq(f"{s}.skipped", pg["skipped"], ours["skipped"])
        recs = [(slot, r["seed"], cl) for slot, r in enumerate(ours["runs"]) for cl in r["clades"]]
        k.eq(f"{s}.records", len(pg["cl"]), len(recs))
        rows = {row[4]: row for r in inp[s]["runs"] for row in r["clades"]}
        for p, (slot, seed, cl) in zip(pg["cl"], recs):
            f = f"{s}.{p['name']}"
            k.eq(f + ".slot", p["slot"], slot)
            k.eq(f + ".seed", p["seed"], seed)
            k.eq(f + ".ev", bool(p["ev"]), cl["outbreak"])
            if bool(p["ev"]) != cl["outbreak"]:
                continue
            for pf, of in A8_ALL.items():
                k.eq(f"{f}.{pf}", p[pf], seed if pf == "seed" else cl[of])
            k.eq(f + ".t_cross(input)", rows[p["name"]][7], cl["t_cross"])
            if p["ev"]:
                for pf, of in A8_EV1.items():
                    k.eq(f"{f}.{pf}", p.get(pf), cl[of])
                k.eq(f + ".hEnd", p["hEnd"], cl["tem"] + cl["hidden"])
                k.eq(f + ".h_end", p["hEnd"], cl["h_end"])
                k.eq(f + ".t_censored", None, cl["t_censored"])
                k.eq(f + ".would_be", None, cl["would_be"])
            else:
                k.eq(f + ".t", p["t"], cl["t_censored"])
                k.eq(f + ".episode", None, cl["episode"])
                k.eq(f + ".cryptic", None, cl["cryptic"])
                k.eq(f + ".h_end", None, cl["h_end"])
                eps = rows[p["name"]][3]
                k.eq(f + ".would_be", eps[ob.pick_episode(eps, -math.inf, c["settings"]["pick"])] if eps else None,
                     cl["would_be"])
        picked = {n: rows[n][3][i] for n, i in o["picked"][s]}
        for slot, seed, cl in recs:
            if cl["outbreak"]:
                k.eq(f"{s}.{cl['name']}.episode", picked.get(cl["name"]), cl["episode"])
        names = {cl["name"] for _, _, cl in recs}
        for n in o["dropped"][s]:
            k.eq(f"{s}.{n}.dropped", True, n in rows and n not in names)
        ours_d = [(r["seed"], d["name"]) for r in ours["runs"] for d in r["dropped"]]
        k.eq(f"{s}.dropped(new field)", sorted(o["dropped"][s]), sorted(n for _, n in ours_d))
        for i, r in enumerate(ours["runs"]):
            src = inp[s]["runs"][r["seed_index"]]
            k.eq(f"{s}.{r['seed']}.seed_index", src["seed"], r["seed"])
            k.eq(f"{s}.{r['seed']}.rows", len(src["clades"]), len(r["clades"]) + len(r["dropped"]))
            for d in r["dropped"]:
                row = rows[d["name"]]
                e = row[3][ob.pick_episode(row[3], c["settings"]["F"], c["settings"]["pick"])]
                k.eq(f"{s}.{d['name']}.drop", (True, e[0], max(e[0], row[2]), "start_on_or_before_gate"),
                     (d["start"] <= r["gate_day"], d["a_day"], d["start"], d["reason"]))
    return k.done()


def a9_case(c, sc):
    k = Case("A9", cid(c["settings"]))
    for s, pg in c["output"].items():
        k.eq(f"{s}.brk", pg["brk"], [r["n_outbreaks"] for r in sc[s]["runs"]])
        k.eq(f"{s}.cry", pg["cry"], [r["n_cryptic"] for r in sc[s]["runs"]])
        k.eq(f"{s}.skipped", pg["skipped"], sc[s]["skipped"])
    return k.done()


def a11_case(c, sc, inp, vec=None):
    """vec: per scenario (counts, cryptic, skipped) when checking a grid cell."""
    k = Case("A11" if vec is None else "A11.grid", cid(c["settings"]))
    for s, pg in c["output"].items():
        if vec is None:
            co, cr = [r["n_outbreaks"] for r in sc[s]["runs"]], [r["n_cryptic"] for r in sc[s]["runs"]]
            k.eq(f"{s}.runs", pg["runs"], [r["seed"] for r in inp[s]["runs"]])
            k.eq(f"{s}.nRuns", pg["nRuns"], sc[s]["n_runs"])
            k.eq(f"{s}.skipped", pg["skipped"], sc[s]["skipped"])
            summ = sc[s]["summary"]
        else:
            co, cr, sk, summ = vec[s]["counts"], vec[s]["cryptic"], vec[s]["skipped"], vec[s]["summary"]
            k.eq(f"{s}.skipped", pg["skipped"], sk)
            k.eq(f"{s}.nRuns", pg["nRuns"], len(co))
        k.eq(f"{s}.per_run.breakouts", pg["per_run"]["breakouts"], co)
        k.eq(f"{s}.per_run.cryptic", pg["per_run"]["cryptic"], cr)
        for pm, om in MEASURES.items():
            pmeas = pg["outbreaks" if pm == "breakouts" else "cryptic"]
            for f in ("mean", "sd", "median", "n"):
                k.eq(f"{s}.{om}.{f}", pmeas[f], summ[om][f])
        k.eq(f"{s}.n_outbreaks", pg["n_outbreaks"], summ["outbreaks_total"])
        k.eq(f"{s}.n_cryptic", pg["n_cryptic"], summ["cryptic_total"])
        sh = summ["cryptic_share"]
        k.eq(f"{s}.cryptic_share_pct", pg["cryptic_share_pct"], None if sh is None else 100 * sh)
    return k.done()


def a12_counts_case(c, tests_in):
    k = Case("A12_counts", cid(c["settings"]))
    for pm, om in MEASURES.items():
        k.eq(f"{pm}.scenarios", list(c["metrics"][pm]), list(tests_in[om]))
        k.eq(pm, c["metrics"][pm], tests_in[om])
    return k.done()


def a12_server_case(c, tests, item="A12_server"):
    k = Case(item, cid(c["settings"]))
    for pm, om in MEASURES.items():
        pg, ours = c["output"][pm], tests[om]
        if pg["kruskal"] is None or ours["kruskal"] is None:
            k.eq(f"{pm}.kruskal", pg["kruskal"], ours["kruskal"])
        else:
            for f in ("H", "p", "groups"):
                k.eq(f"{pm}.kruskal.{f}", pg["kruskal"][f], ours["kruskal"][f])
        k.eq(f"{pm}.pairs", len(pg["pairs"]), len(ours["pairs"]))
        for p, q in zip(pg["pairs"], ours["pairs"]):
            for pf, of in (("a", "a"), ("b", "b"), ("U", "U"), ("p", "p"), ("p_holm", "p_holm_all")):
                k.eq(f"{pm}.{p['a']}-{p['b']}.{pf}", p[pf], q[of])
    return k.done()


def verdict_case(c, sc, tests, item="verdict"):
    """diff and verdict on every pair: the summaries' means and the page's swVerdict rule."""
    k = Case(item, cid(c["settings"]))
    for om in MEASURES.values():
        for x in tests[om]["pairs"]:
            ma, mb = sc[x["a"]]["summary"][om]["mean"], sc[x["b"]]["summary"][om]["mean"]
            k.eq(f"{om}.{x['a']}-{x['b']}.diff", ma - mb, x["diff"])
            v = "ns" if x["p_holm_all"] >= 0.05 else "hi" if ma > mb else "lo" if ma < mb else "eq"
            k.eq(f"{om}.{x['a']}-{x['b']}.verdict", v, x["verdict"])
    return k.done()


def by_group_case(c, sc, item="by_group"):
    """Per scenario, the groups' means sum to the scenario's mean; n is the kept runs."""
    k = Case(item, cid(c["settings"]))
    for s, d in sc.items():
        bg, summ = d["summary"]["by_group"], d["summary"]
        k.eq(f"{s}.groups", list(ob.GROUPS), list(bg))
        for om in MEASURES.values():
            if summ[om]["mean"] is None:
                k.eq(f"{s}.{om}.none", True, all(bg[g][om]["mean"] is None for g in bg))
                continue
            k.eq(f"{s}.{om}.sum", summ[om]["mean"], sum(bg[g][om]["mean"] for g in bg))
            k.eq(f"{s}.{om}.n", summ[om]["n"], bg["standard"][om]["n"])
        if "runs" in d:
            for g in ob.GROUPS:
                co = [sum(cl["outbreak"] and cl["group"] == g for cl in r["clades"]) for r in d["runs"]]
                k.eq(f"{s}.{g}.mean", sum(co) / len(co) if co else None, bg[g]["outbreaks"]["mean"])
            for r in d["runs"]:
                for f, m in r["medians"].items():
                    v = sorted(cl[f] for cl in r["clades"] if cl["outbreak"] and ob._num(cl[f]))
                    k.eq(f"{s}.{r['seed']}.medians.{f}", float(np.median(v)) if v else None, m)
    return k.done()


def pooled_case(c, sc, item="pooled_medians"):
    """summary.pooled_medians: np.median over every outbreak record of every kept run, n the values."""
    k = Case(item, cid(c["settings"]))
    for s, d in sc.items():
        pm = d["summary"]["pooled_medians"]
        k.eq(f"{s}.fields", list(ob.MEDIANS), list(pm))
        for f in ob.MEDIANS:
            v = [cl[f] for r in d["runs"] for cl in r["clades"] if cl["outbreak"] and ob._num(cl[f])]
            k.eq(f"{s}.{f}", dict(median=float(np.median(v)) if v else None, n=len(v)), pm[f])
    return k.done()


def pooled_grid_case(key, cell):
    """v2.6.49: grid cells carry no pooled_medians (outbreaks() only)."""
    k = Case("no pooled_medians.grid", key)
    for s, d in cell["scenarios"].items():
        k.eq(s, False, "pooled_medians" in d["summary"])
    return k.done()


def episode_case(c, sc, inp):
    """Every record's episode_list: its row's episodes in time order, reaches_f = top >= F, picked = episode."""
    k = Case("episode_list", cid(c["settings"]))
    F = c["settings"]["F"]
    for s, d in sc.items():
        rows = {row[4]: row for r in inp[s]["runs"] for row in r["clades"]}
        for r in d["runs"]:
            for cl in r["clades"]:
                el, eps, f = cl["episode_list"], rows[cl["name"]][3], f"{s}.{cl['name']}"
                srt = sorted(eps, key=lambda e: e[0])
                k.eq(f + ".start", [e[0] for e in srt], el["start"])
                k.eq(f + ".top", [e[1] for e in srt], el["top"])
                k.eq(f + ".peak_day", [e[5] if len(e) > 5 else None for e in srt], el["peak_day"])
                k.eq(f + ".reaches_f", [e[1] >= F for e in srt], el["reaches_f"])
                if cl["outbreak"]:
                    i = el["picked"]
                    k.eq(f + ".picked", cl["episode"][:2] + cl["episode"][5:6],
                         [el["start"][i], el["top"][i], el["peak_day"][i]])
                    if c["settings"]["pick"] == "first":
                        k.eq(f + ".picked first", el["reaches_f"].index(True), i)
                else:
                    k.eq(f + ".picked", None, el["picked"])
            for dr in r["dropped"]:
                srt = sorted(rows[dr["name"]][3], key=lambda e: e[0])
                k.eq(f"{s}.{dr['name']}.dropped.episode_list",
                     dict(start=[e[0] for e in srt], peak_day=[e[5] if len(e) > 5 else None for e in srt],
                          top=[e[1] for e in srt], reaches_f=[e[1] >= F for e in srt], picked=None),
                     dr["episode_list"])
    return k.done()


def a12_page_case(c, tests, item="A12_page"):
    k = Case(item, cid(c["settings"]))
    for pm, om in MEASURES.items():
        pc = c["output"][pm]["pC"]
        got = {(x["b"] if x["a"] == "control" else x["a"]): x["p_holm_control"]
               for x in tests[om]["pairs"] if x["p_holm_control"] is not None}
        k.eq(f"{pm}.pC.keys", sorted(pc), sorted(got))
        for s in pc:
            k.eq(f"{pm}.pC.{s}", pc[s], got.get(s))
        k.eq(f"{pm}.non-control null", True,
             all((x["a"] == "control") != (x["b"] == "control") or x["p_holm_control"] is None
                 for x in tests[om]["pairs"]))
    return k.done()


def a12_page_made_up(j):
    n = 0
    for c in j["made_up"]:
        k = Case("A12_page.made_up", c["name"])
        h = ob.holm_control(c["inputs"])
        got = {(x["b"] if x["a"] == "control" else x["a"]): v for x, v in zip(c["inputs"], h) if v is not None}
        k.eq("pC", c["output"]["pC"], got)
        n += k.done()
    return n, len(j["made_up"])


def vectors(sc):
    kept = [s for s in sc if sc[s]["n_runs"]]
    return {"outbreaks": {s: [r["n_outbreaks"] for r in sc[s]["runs"]] for s in kept},
            "cryptic": {s: [r["n_cryptic"] for r in sc[s]["runs"]] for s in kept}}


def run_set(d, label):
    """Every item of the folder `d`, through the core and through grid_of."""
    print(f"\n{label}: {d}")
    inp = load(d, "explore_panel_input")["scenarios"]
    t0 = time.time()
    grids = {g: ob.grid_of(inp, *GATES[g]) for g in GATES}
    print(f"  grid_of: 3 gates x {len(grids['off'])} cells in {time.time() - t0:.2f} s")
    if label == "pinned":
        for name, f in (("A3", a3), ("A7", a7)):
            n, t = f(d)
            check(n == t, f"{name}: {n}/{t}")
    J = {n: load(d, n) for n in ("A8", "A9", "A11", "A12_counts", "A12_server", "A12_page")}
    if label == "pinned":
        n, t = a12_page_made_up(J["A12_page"])
        check(n == t, f"A12_page made_up: {n}/{t}")
    per = {}                       # settings -> all items matched
    tally = {n: [0, 0] for n in ("A8", "A9", "A11", "A12_counts", "A12_server", "A12_page", "grid")}
    new = {n: [0, 0] for n in ("by_group", "by_group.grid", "verdict", "verdict.grid", "pooled_medians",
                               "pooled_medians.grid", "episode_list")}

    def nnote(name, good):
        new[name][0] += good
        new[name][1] += 1
    cache = {}

    def res(s):
        key = cid(s)
        if key not in cache:
            cache[key] = run(inp, s)
        return cache[key]

    def note(name, s, good):
        tally[name][0] += good
        tally[name][1] += 1
        per[cid(s)] = per.get(cid(s), True) and good

    for c in J["A8"]["cases"]:
        note("A8", c["settings"], a8_case(c, inp, res(c["settings"])[0]))
    for c in J["A9"]["cases"]:
        note("A9", c["settings"], a9_case(c, res(c["settings"])[0]))
    for c in J["A11"]["cases"]:
        s = c["settings"]
        note("A11", s, a11_case(c, res(s)[0], inp))
        cell = grids[s["gate"]][ob.cell_key(s["F"], s["H"], s["pick"], s["gate"])]
        note("grid", s, a11_case(c, None, inp, cell["scenarios"]))
    for c in J["A12_counts"]["cases"]:
        note("A12_counts", c["settings"], a12_counts_case(c, vectors(res(c["settings"])[0])))
    page = {cid(c["settings"]): c for c in J["A12_page"]["on_server_answer"]}
    for c in J["A12_server"]["cases"]:
        s = c["settings"]
        cell = grids[s["gate"]][ob.cell_key(s["F"], s["H"], s["pick"], s["gate"])]
        note("A12_server", s, a12_server_case(c, res(s)[1]))
        note("grid", s, a12_server_case(c, cell["tests"], "A12_server.grid"))
        note("A12_page", s, a12_page_case(page[cid(s)], res(s)[1]))
        note("grid", s, a12_page_case(page[cid(s)], cell["tests"], "A12_page.grid"))
        nnote("verdict", verdict_case(c, res(s)[0], res(s)[1]))
        nnote("verdict.grid", verdict_case(c, cell["scenarios"], cell["tests"], "verdict.grid"))
        nnote("by_group", by_group_case(c, res(s)[0]))
        nnote("pooled_medians", pooled_case(c, res(s)[0]))
        nnote("episode_list", episode_case(c, res(s)[0], inp))
    for g, cells in grids.items():
        for key, cell in cells.items():
            nnote("by_group.grid", by_group_case(dict(settings=dict(cell=key)), cell["scenarios"], "by_group.grid"))
            nnote("pooled_medians.grid", pooled_grid_case(key, cell))
    for name, (n, t) in tally.items():
        check(n == t, f"{name}: {n}/{t}")
    for name, (n, t) in new.items():
        check(n == t and t, f"{'v2.6.48/49' if name.startswith(('pooled', 'episode')) else 'v2.6.39'} {name}: {n}/{t}")
    full = [k for k in per if k.count("|") == 3]
    m = sum(per[k] for k in full)
    check(m == len(full), f"settings matched on every item: {m}/{len(full)}")
    return m, len(full)


def a10(d):
    j = load(d, "A10")
    shape = all(set(c["output"]) == set(panels._boot(c["inputs"])) for c in j["cases"])
    check(shape, "A10 (bands): page and _boot answers have the same fields {n, mean, lo, hi}")
    s = ob.summarise([1, 2, 3, 4, 5], [0, 0, 1, 1, 2])["outbreaks"]
    check(set(s) == {"mean", "sd", "median", "lo", "hi", "n"} and s["lo"] <= s["mean"] <= s["hi"],
          f"summary carries _boot's band: {s}")
    for c in j["cases"]:
        b = panels._boot(c["inputs"])
        print(f"    n={b['n']:3d}  page [{c['output']['lo']}, {c['output']['hi']}]  _boot [{b['lo']}, {b['hi']}]")


def made_up():
    """v2.6.39's fields on inputs made up by hand."""
    print("\nv2.6.39 made-up cases:")
    E = lambda a, top, b: [a, top, top / 2, 10.0, 0.001, b]
    rows = [[0, 2, 100, [E(150, 0.02, 160), E(200, 0.04, 210)], "test_lowtops", 100, 120, 130],
            [0, 2, 100, [E(150, 0.02, 160), E(300, 0.2, 320)], "test_early", 100, 120, 260],
            [2, 3, 50, [E(80, 0.3, 90)], "test_dropped", 50, 60, 70],
            [1, 3, 400, [E(500, 0.1, 520)], "test_late", 400, None, 430],
            [3, 3, 410, [], "test_noeps", 410, 420, None]]
    sc = {"control": dict(runs=[dict(seed="test_seed_b", phi=None, end=900, clades=rows[:2]),
                                dict(seed="test_seed_a", phi=120, end=900, clades=rows)]),
          "SOT": dict(runs=[dict(seed="test_seed_c", phi=100, end=900, clades=rows[1:4])])}
    out, tests = ob.outbreaks_of(sc, 0.05, 60, "first", True, "start")
    r = out["control"]["runs"][0]
    cl = {c["name"]: c for c in r["clades"]}
    check(out["control"]["skipped"] == 1 and r["seed"] == "test_seed_a" and r["seed_index"] == 1,
          "seed_index is the position in the panel's runs, the skipped run counted")
    check(r["gate_day"] == 120 and [d["name"] for d in r["dropped"]] == ["test_dropped"] and r["dropped"][0] == dict(
        name="test_dropped", nlong=2, ndef=3, group="mostly_long", tem=50, a_day=80, start=80,
        reason="start_on_or_before_gate", episode_list=dict(start=[80], peak_day=[90], top=[0.3], reaches_f=[True],
                                                            picked=None)) and "test_dropped" not in cl, f"dropped: {r['dropped']}")
    check(r["n_outbreaks"] == 2 and r["n_cryptic"] == 1, "dropped clade in no count: 2 outbreaks, 1 cryptic")
    check(cl["test_early"]["h_end"] == 260 and cl["test_late"]["h_end"] == 430 and cl["test_noeps"]["h_end"] is None,
          "h_end = tem + hidden, null without an outbreak")
    check(cl["test_lowtops"]["would_be"] == E(150, 0.02, 160) and cl["test_noeps"]["would_be"] is None
          and cl["test_early"]["would_be"] is None, "would_be: the first episode, F ignored; null without episodes or with an outbreak")
    lg = ob.outbreaks_of(sc, 0.05, 60, "largest", True, "start")[0]["control"]["runs"][0]
    check(next(c for c in lg["clades"] if c["name"] == "test_lowtops")["would_be"] == E(200, 0.04, 210),
          "would_be under pick largest: the tallest episode")
    m = r["medians"]
    check(m == dict(hidden=(160 + 30) / 2, hidden_intra=20, hidden_between=140, time_to_peak=200,
                    rise=10.0, launch=0.1 / 2 / 2 + 0.05), f"medians: {m}")
    check(out["SOT"]["runs"][0]["medians"]["time_to_peak"] == 200 and
          ob.outbreaks_of(sc, 0.9, 60, "first", True, "start")[0]["control"]["runs"][0]["medians"] ==
          dict.fromkeys(ob.MEDIANS), "medians: nulls skipped; all null without outbreaks")
    bg = out["control"]["summary"]["by_group"]
    check(bg["standard"]["outbreaks"] == dict(mean=1, n=1) and bg["mostly_std"]["cryptic"] == dict(mean=0, n=1)
          and bg["mostly_long"]["outbreaks"]["mean"] == 0 and bg["standard"]["cryptic"]["mean"] == 1,
          f"by_group: {bg}")
    x = tests["outbreaks"]["pairs"]
    check(x == [] , "one kept run each: no pairs (count_tests needs 2 runs)")
    check(all(ob.group_of(nl, nd) == g for nl, nd, g in [(5, 0, "founding"), (0, 0, "founding"), (0, 1, "standard"),
          (3, 3, "only_long"), (4, 3, "only_long"), (2, 3, "mostly_long"), (2, 4, "mostly_std"), (1, 3, "mostly_std")])
          and ob.GROUP_RULE == "ndef <= 0 founding; nlong <= 0 standard; nlong >= ndef only_long; "
                               "2*nlong > ndef mostly_long; else mostly_std",
          "group_rule's boundary cases: ndef 0, nlong 0, nlong = ndef, 2*nlong = ndef + 1, 2*nlong = ndef")
    j = load(PINNED, "A13")["cases"]["swVerdict"]
    n = sum(ob.verdict(c["inputs"]["p_holm"], c["inputs"]["mA"], c["inputs"]["mB"]) == c["output"] for c in j)
    check(n == len(j), f"A13 swVerdict: {n}/{len(j)}")
    t = ob.count_tests({"control": [1, 2, 3, 4, 5, 6], "SOT": [10, 11, 12, 13, 14, 15], "HIV_low": [1, 2, 3, 4, 5, 6]})
    v = {(p["a"], p["b"]): (p["diff"], p["verdict"]) for p in t["pairs"]}
    check(v == {("control", "SOT"): (-9.0, "lo"), ("control", "HIV_low"): (0.0, "ns"), ("SOT", "HIV_low"): (9.0, "hi")},
          f"diff and verdict: {v}")
    check(ob.verdict(0.01, None, 1) == "eq" and ob.verdict(None, 1, 2) is None, "verdict: missing mean eq, missing p null")


def made_up_2648():
    """v2.6.48's fields on inputs made up by hand."""
    print("\nv2.6.48 made-up cases:")
    E = lambda a, top, rise, b: [a, top, top / 2, rise, 0.001, b]
    r1 = [[0, 2, 100, [E(150, 0.2, 10, 160)], "test_a", 100, 120, 130],
          [0, 2, 100, [E(150, 0.3, 20, 170)], "test_b", 100, 110, 200],
          [0, 2, 100, [E(150, 0.01, 5, 155)], "test_c", 100, 110, 200]]
    r2 = [[1, 2, 0, [E(10, 0.4, 40, 50)], "test_d", 0, None, None]]
    sc = {"control": dict(runs=[dict(seed="test_s1", phi=None, end=900, clades=r1),
                                dict(seed="test_s2", phi=None, end=900, clades=r2)]),
          "SOT": dict(runs=[dict(seed="test_s3", phi=None, end=900, clades=r1[2:])]),
          "HIV_low": dict(runs=[])}
    out = ob.outbreaks_of(sc, 0.05, 60, "first", False, "trunc")[0]
    pm = out["control"]["summary"]["pooled_medians"]
    want = dict(hidden=(30, 3), hidden_intra=(15, 2), hidden_between=(50, 2), time_to_peak=(50, 2),
                rise=(20, 3), launch=(0.15, 3))
    check(all(math.isclose(pm[f]["median"], m) and pm[f]["n"] == n for f, (m, n) in want.items()),
          f"pooled_medians, hand-computed over 3 outbreaks in 2 runs: {pm}")
    rm = [r["medians"]["hidden"] for r in out["control"]["runs"]]
    check(rm == [65, 10] and pm["hidden"]["median"] == 30, "pooled hidden 30, not the median of run medians 37.5")
    check(all(out[s]["summary"]["pooled_medians"] == {f: dict(median=None, n=0) for f in ob.MEDIANS}
              for s in ("SOT", "HIV_low")), "pooled_medians: null, n 0, without outbreaks and without runs")
    g = ob.grid_of(sc, False, "trunc")
    check(not any("pooled_medians" in d["summary"] for c in g.values() for d in c["scenarios"].values()),
          "grid: no pooled_medians (v2.6.49, outbreaks() only)")
    dr = [[1, 2, 50, [E(40, 0.01, 5, 45), E(80, 0.3, 5, 90), E(120, 0.5, 5, 130)], "test_dropped_eps", 50, 60, 70]]
    d = ob.outbreaks_of({"control": dict(runs=[dict(seed="test_s4", phi=100, end=900, clades=dr)])},
                        0.2, 60, "first", True, "start")[0]["control"]["runs"][0]["dropped"]
    check(len(d) == 1 and d[0]["a_day"] == 80 and d[0]["episode_list"] == dict(
        start=[40, 80, 120], peak_day=[45, 90, 130], top=[0.01, 0.3, 0.5], reaches_f=[False, True, True],
        picked=None), f"dropped clade keeps its episode_list, picked null: {d}")
    eps = [E(100, 0.01, 5, 110), E(200, 0.3, 5, 220), [300, 0.5, 0.25, 5, 0.001]]
    row = [0, 2, 50, eps, "test_eps", 50, 60, 70]
    rec = lambda F, pick, e=eps: ob.clade_record(row[:3] + [e] + row[4:], 900, F, 60, pick, None)
    el = rec(0.2, "first")["episode_list"]
    check(el == dict(start=[100, 200, 300], peak_day=[110, 220, None], top=[0.01, 0.3, 0.5],
                     reaches_f=[False, True, True], picked=1), f"episode_list, pick first: {el}")
    check(rec(0.2, "largest")["episode_list"]["picked"] == 2 and rec(0.3, "first")["episode_list"]["reaches_f"]
          == [False, True, True], "pick largest picks 2; reaches_f at top == F is true (the rule's >=)")
    el = rec(0.6, "first")["episode_list"]
    check(el["picked"] is None and el["reaches_f"] == [False] * 3 and rec(0.6, "first")["outbreak"] is False,
          "no episode reaches F: picked null")
    el = rec(0.2, "first", [eps[2], eps[0], eps[1]])
    check(el["episode_list"]["start"] == [100, 200, 300] and el["episode_list"]["picked"] == 2
          and el["episode"] == eps[2], "episodes listed out of time order: sorted, picked follows the episode")
    check(rec(0.2, "first", [])["episode_list"] == dict(start=[], peak_day=[], top=[], reaches_f=[], picked=None),
          "no episodes: empty arrays")


def panel_order():
    """explore_panel's runs come in explore._seed_names order."""
    real = explore._seed_names, explore.pool
    names = ["test_s2", "test_s0", "test_s1"]
    explore._seed_names = lambda exp, sc: names
    explore.pool = lambda exp, sc, seed, k, mt: dict(phi=None, end=9, t=np.arange(5.0), clades=[])
    try:
        got = explore._panel_build(Experiment("test_name", "test-1", "test_store"), explore.read_params({}), 50)
    finally:
        explore._seed_names, explore.pool = real
    check(all([r["seed"] for r in v["runs"]] == names for v in got.values()),
          "explore_panel's runs are explore._seed_names' order, one per seed: seed_index is that position")


def filtered(inp):
    print("\nscenario / seed filter:")
    n = t = 0
    for F, pick, burnin, gate in ((0.05, "first", True, "start"), (0.2, "largest", False, "trunc"),
                                  (0.1, "first", True, "trunc")):
        full = json.loads(json.dumps(ob.outbreaks_of(inp, F, 60, pick, burnin, gate)[0]))
        for s in inp:
            o, te = ob.outbreaks_of(inp, F, 60, pick, burnin, gate, s)
            t += 1
            n += te is None and list(o) == [s] and json.loads(json.dumps(o[s])) == full[s]
            for i in range(len(inp[s]["runs"])):
                o, te = ob.outbreaks_of(inp, F, 60, pick, burnin, gate, s, i)
                want = [r for r in full[s]["runs"] if r["seed_index"] == i]
                t += 1
                n += (te is None and json.loads(json.dumps(o[s]["runs"])) == want
                      and o[s]["skipped"] == (len(want) == 0))
    check(n == t, f"filtered records equal the unfiltered answer's for the same runs: {n}/{t}")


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


def explore_keys(mod):
    import codehash as ch
    deps = ob._panel_deps()
    return {"panel": ch.names_hash(vars(mod), deps), "meta": ch.names_hash(vars(mod), ("_run_meta_build", "_hosts_of"))}


def memo_and_keys(top, inp):
    print("\nmemo:")
    store = os.path.join(top, "test_outbreaks_store")
    before = {t: panels.scoped_hash(t) for t in panels.MEMO_DEPS}
    calls = []
    real = ob._panel
    ob._panel = lambda s, q: calls.append(q) or inp
    try:
        q = dict(k="7", mt="0.01", burnin="1", gate="start", seeds="50", brkF="0.05", brkH="60", pick="first")
        r1 = ob.outbreaks(store, q)
        r2 = ob.outbreaks(store, q)
        check(len(calls) == 1, f"outbreaks: second call read from disk, explore_panel asked {len(calls)}x")
        check(json.loads(json.dumps(r1)) == r2, "same answer from disk")
        files = sorted(os.listdir(os.path.join(store, "cache", "_explore")))
        check(any(f.startswith("outbreaks_") for f in files), f"memo files {files}")
        sc, tests = ob.outbreaks_of(inp, 0.05, 60, "first", True, "start")
        check(json.loads(json.dumps(dict(scenarios=sc, tests=tests))) ==
              {k: r2[k] for k in ("scenarios", "tests")}, "outbreaks() is the core on explore_panel's answer")
        ob.outbreaks(store, dict(q, brkF="0.3"))
        check(len(calls) == 2, "another F is another key")
        rec = next(c for r in r2["scenarios"]["control"]["runs"] for c in r["clades"] if c["outbreak"])
        print("    a record:", json.dumps(rec))
        print("    a run:", json.dumps({k: v for k, v in r2["scenarios"]["control"]["runs"][0].items() if k != "clades"}))
        print("    a summary:", json.dumps(r2["scenarios"]["control"]["summary"]))
        print("    a pair:", json.dumps(r2["tests"]["cryptic"]["pairs"][0]))

        n0 = len(calls)
        t0 = time.time()
        g1 = ob.outbreak_grid(store, q)
        dt = time.time() - t0
        check(len(calls) == n0 + 1, f"grid: explore_panel asked once for {len(g1['cells'])} cells, built in {dt:.2f} s")
        t0 = time.time()
        g2 = ob.outbreak_grid(store, dict(q, brkF="0.9"))
        check(len(calls) == n0 + 1, f"grid: second call read from disk in {time.time() - t0:.2f} s, F ignored")
        check(len(g2["cells"]) == 19 * 11 * 2 and g2["gate"] == "start" and "0.05|60|first|start" in g2["cells"],
              f"grid: 418 cells, keys like {next(iter(g2['cells']))}")
        print("    a cell:", json.dumps(g2["cells"]["0.05|60|first|start"]["scenarios"]["control"]))
        g3 = ob.outbreak_grid(store, dict(q, burnin="0"))
        check(g3["gate"] == "off" and next(iter(g3["cells"])).endswith("|off"), "burnin 0: gate \"off\"")
        check(r2["rules"]["group_rule"] == ob.GROUP_RULE == g2["rules"]["group_rule"] and
              r2["rules"]["alpha"] == 0.05 == g2["rules"]["alpha"], "rules echo group_rule and alpha")
        check(r2["rules"]["stars"] == g2["rules"]["stars"] == "p_holm_all" and "ALL scenario pairs" in
              r2["rules"]["holm"] and r2["notes"]["holm"] == ob.HOLM and {"pooled_medians", "episode_list"}
              <= set(r2["notes"]), "rules and notes: stars on p_holm_all, the Holm families, the v2.6.48 fields")
        check(r2["tests"] is not None and "tests" not in r2["notes"] and "would_be" in r2["notes"],
              f"unfiltered: tests, notes {sorted(r2['notes'])}")
        n0 = len(calls)
        si = r2["scenarios"]["SOT"]["runs"][-1]["seed_index"]
        f1 = ob.outbreaks(store, dict(q, scenario="SOT", seed=str(si)))
        ob.outbreaks(store, dict(q, scenario="SOT", seed=str(si)))
        f3 = ob.outbreaks(store, dict(q, scenario="SOT"))
        check(len(calls) == n0 + 2, "scenario and seed are in the key: two new keys, the repeat read from disk")
        check(f1["tests"] is None and f1["notes"]["tests"] and list(f1["scenarios"]) == ["SOT"]
              and [r["seed_index"] for r in f1["scenarios"]["SOT"]["runs"]] == [si]
              and f1["scenarios"]["SOT"]["runs"] == [r for r in r2["scenarios"]["SOT"]["runs"] if r["seed_index"] == si]
              and f3["scenarios"]["SOT"]["runs"] == r2["scenarios"]["SOT"]["runs"],
              f"filtered: tests null ({f1['notes']['tests']!r}), records as unfiltered")
        for bad_q in (dict(q, seed="1"), dict(q, scenario="nope"), dict(q, scenario="SOT", seed="50")):
            try:
                ob.outbreaks(store, bad_q)
                check(False, f"{bad_q} should raise")
            except ValueError as e:
                check(True, f"refused: {e}")
        print("    a dropped:", json.dumps(next((d for s in r2["scenarios"].values() for r in s["runs"]
                                                for d in r["dropped"]), None)))
        print("    a would_be:", json.dumps(next(c for r in r2["scenarios"]["control"]["runs"] for c in r["clades"]
                                                 if c["would_be"])))
    finally:
        ob._panel = real
    re = explore.explore_panel
    seen = []
    explore.explore_panel = lambda s, q: seen.append(q) or dict(scenarios={})
    try:
        ob._panel(store, dict(k="7", scenario="SOT", seed="1"))
    finally:
        explore.explore_panel = re
    check(seen == [dict(k="7")], "explore_panel is asked without scenario and seed")

    print("\nkeys:")
    after = {t: panels.scoped_hash(t) for t in panels.MEMO_DEPS}
    check(before == after, "panels' scoped hashes unchanged by using outbreaks")
    bp = base_module(top, "figures_data_processing/panels.py", "test_panels_base")
    be = base_module(top, "figures_data_processing/explore.py", "test_explore_base")
    if bp is None or be is None:
        check(False, f"git show {BASE_COMMIT} failed")
        return
    base = {t: bp.scoped_hash(t) for t in bp.MEMO_DEPS if t not in RE_KEYED_SINCE}
    check(base == {t: after[t] for t in base},
          f"every panels.scoped_hash as at {BASE_COMMIT} but {sorted(RE_KEYED_SINCE)}: {sorted(base.items())}")
    eb, en = explore_keys(be), explore_keys(explore)
    check(eb == en, f"explore's panel and meta deps hashes as at {BASE_COMMIT}: {en}")
    check({"_panel_build", "detect", "_cross"} <= set(ob._panel_deps()),
          f"outbreaks keys on explore_panel's deps, read off its source: {ob._panel_deps()}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--full", default=None, help="the page's full grid folder")
    ap.add_argument("--dir", default=None)
    a = ap.parse_args()
    top = tempfile.mkdtemp(prefix="test_outbreaks_", dir=a.dir)
    try:
        inp = load(PINNED, "explore_panel_input")["scenarios"]
        run_set(PINNED, "pinned")
        a10(PINNED)
        made_up()
        made_up_2648()
        panel_order()
        filtered(inp)
        memo_and_keys(top, inp)
        if a.full:
            m, n = run_set(a.full, "full")
            print(f"\nfull grid: {m}/{n} settings matched")
    finally:
        shutil.rmtree(top)
    for b in bad[:40]:
        print("  MISMATCH", b)
    if len(bad) > 40:
        print(f"  ... {len(bad) - 40} more")
    print(f"\n{ok} ok, {fail} failed")
    sys.exit(1 if fail else 0)


if __name__ == "__main__":
    main()
