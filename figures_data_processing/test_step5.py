"""Step 5 against the page it replaces (test_reference_page/ A14-A17): Figure 3's
violin and intensity ratio (panels.panel2), Figure 1's half50
(fig1_readoff), the m_T tab's size curve and table (panels.across_size). Then
the memo and the keys: only p2 (and episodes, v2.6.45) re-keys; every other panels.scoped_hash and
explore's hashes are as at BASE_COMMIT. Works in a throwaway directory, never
on Data/.

    python figures_data_processing/test_step5.py [--dir DIR]
"""
import argparse, base64, importlib.util, json, math, os, shutil, subprocess, sys, tempfile
from decimal import Decimal, ROUND_HALF_UP

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path[:0] = [HERE, ROOT]
import panels                                                     # noqa: E402
import explore                                                    # noqa: E402
import outbreaks as ob                                            # noqa: E402
import fig1                                                       # noqa: E402
import fig1_readoff                                               # noqa: E402

PINNED = os.path.join(HERE, "test_reference_page")
BASE_COMMIT = "7e9c3bb"   # v2.6.35, before step 5
RE_KEYED = {"p2", "episodes"}   # episodes: v2.6.45 means (test_episodes_means.py)
PREV_COMMIT = "411dec3"   # v2.6.38, before across_size's ref and outbreaks' v2.6.39 fields
ok = fail = 0


def check(cond, what):
    global ok, fail
    ok, fail = ok + bool(cond), fail + (not cond)
    print(f"  {'ok  ' if cond else 'FAIL'} {what}")


def load(name):
    with open(os.path.join(PINNED, f"{name}.json")) as fh:
        return json.load(fh)


def close(a, b, tol=1e-9):
    return a is None and b is None or a is not None and b is not None and math.isclose(a, b, rel_tol=tol, abs_tol=tol)


def kde(hist, y, bw):
    n = sum(hist)
    return sum(c * math.exp(-0.5 * ((y - v) / bw) ** 2) for v, c in enumerate(hist)) / (n * bw * math.sqrt(2 * math.pi))


def a14():
    print("A14 (quartile definition, violin):")
    j = load("A14")
    hists = j["inputs"]["hists"]
    for name, h in hists.items():
        s = panels._jump_summary([np.array(h, np.int64)], [1.0, 2.0, 3.0])
        full = np.repeat(np.arange(len(h)), h)
        check(np.allclose(s["q"], np.percentile(full, [25, 50, 75])), f"{name}: full-sample q {s['q']} = np.percentile")
    nq = nd = nf = 0
    print("  page's 800-event subsample q vs our full-sample q:")
    seen = set()
    for c in j["cases"]:
        o = c["output"]
        if o is None:
            continue
        nd += 1
        q = panels._jump_summary([np.array(o["hist"], np.int64)], [1.0])["q"]
        nq += np.allclose(q, o["q"], rtol=0, atol=1e-12)
        full = panels._jump_summary([np.array(hists[c["inputs"]["hist"]], np.int64)], [1.0])["q"]
        key = (c["inputs"]["hist"], tuple(o["q"]))
        nf += np.allclose(full, o["q"])
        if key not in seen:
            seen.add(key)
            print(f"    {c['inputs']['hist']:<20s} page {o['q']}  full {full}")
    print(f"    the page's subsample q equals the full-sample q in {nf} of {nd} sampled cases")
    check(nq == nd, f"our quartile rule on the page's sampled hist gives the page's q: {nq}/{nd}")

    print("  violin:")
    for name, h in hists.items():
        v = panels._jump_summary([np.array(h, np.int64)], [1.0])["violin"]
        n = sum(h)
        vals = [i for i, x in enumerate(h) if x]
        lo, hi = vals[0], vals[-1]
        m = sum(i * x for i, x in enumerate(h)) / n
        sd = math.sqrt(max(0, sum(i * i * x for i, x in enumerate(h)) / n - m * m))
        bw = sd * n ** -0.2 if sd > 0 else 0.25
        ys = [lo + (hi - lo) * i / 80 for i in range(81)]
        good = (len(v["y"]) == len(v["d"]) == v["points"] == 81 and v["n"] == n and close(v["bw"], bw, 1e-12)
                and all(close(a, b, 1e-12) for a, b in zip(v["y"], ys))
                and all(close(a, kde(h, y, bw), 1e-10) for a, y in zip(v["d"], ys))
                and v["kernel"] == "gauss" and v["bw_rule"].startswith("sd*n^-0.2"))
        g = np.linspace(lo - 10 * bw, hi + 10 * bw, 20001)
        tot = np.trapezoid([kde(h, y, bw) for y in g], g)
        cut = np.trapezoid(v["d"], v["y"]) if hi > lo else float("nan")
        check(good and abs(tot - 1) < 1e-6,
              f"{name}: n {n}, bw {bw:.4f}, = direct formula; uncut integral {tot:.6f}, over [lo, hi] {cut:.4f}")
    one = panels._jump_summary([np.array([0, 0, 5000])], [1.0])["violin"]
    check(set(one["y"]) == {2.0} and np.allclose(one["d"], 1 / (0.25 * math.sqrt(2 * math.pi))),
          f"one value: 81 points at y = 2, d = 1/(0.25 sqrt(2 pi)) = {one['d'][0]:.6f}")
    check(panels._jump_summary([np.zeros(3, np.int64)], [])["violin"] is None, "n = 0: violin null")


def a15():
    print("A15 (intensity ratio):")
    m = 0
    cs = load("A15")["cases"]
    for c in cs:
        r = panels._intensity_ratio((c["inputs"] or {}).get("intensity"))
        o = c["output"]
        m += (r["ratio"] is None) if o is None else (r["ratio"] == o["mean"] and r["n"] == o["n"])
    check(m == len(cs), f"{m}/{len(cs)} cases")


def a16():
    print("A16 (half50):")
    m, diff = 0, []
    cs = load("A16")["cases"]
    for c in cs:
        t, p = c["inputs"]["t"], c["inputs"]["p"]
        h = fig1_readoff.half50(t, p)
        if max(p) < 0.5:
            diff.append(f"{c['inputs']['name']!r}: page {c['output']}, ours {h}")
            m += h is None
        else:
            m += h == c["output"]
    check(m == len(cs), f"{m}/{len(cs)} cases ({len(cs) - len(diff)} equal, {len(diff)} deliberate)")
    for d in diff:
        print("    deliberate:", d)
    real = fig1.load
    fig1.load = lambda s: {"A": {"curves": [dict(cohort="test", t=[0, 1, 2, 3], p=[0.2, 0.9, 0.6, 0.4])]}}
    try:
        out = fig1_readoff.load("test_store")
        check(out["A"]["curves"][0]["half50"] == 3, "load() adds half50 to out['A']['curves'][i]")
    finally:
        fig1.load = real


def tofixed(v, dp):
    return str(Decimal(v).quantize(Decimal(1).scaleb(-dp), rounding=ROUND_HALF_UP))


def a17(top):
    print("A17 (across_size):")
    j = load("A17")
    store = os.path.join(top, "test_step5_store")
    real = panels.across
    ans, calls = {}, []
    for k, (name, a) in enumerate(j["inputs"].items()):
        panels.across = lambda s, q, a=a: calls.append(q) or dict(a, params=panels.clean_params(q))
        ans[name] = panels.across_size(f"{store}_{k}", {"k": "7"})
    panels.across = real
    worst, ms, mt = 0.0, 0, 0
    for c in j["cases"]:
        r, vals = ans[c["settings"]["data"]], j["inputs"][c["settings"]["data"]]["values"]
        mi = min(range(len(vals)), key=lambda i: (abs(vals[i] - c["settings"]["mt"]), i))
        o = c["output"]
        ok_s = mi == o["acrossMi"]
        for sc, pts in o["size_share_pct"].items():
            s = next(e for e in r["scenarios"][sc]["survival"] if e["m"] == vals[mi])
            got = [b["share_pct"] for b in s["bins"]]
            ok_s &= len(got) == len(pts) and [b["bin"] for b in s["bins"]] == list(range(len(pts)))
            worst = max([worst] + [abs(a - b) for a, b in zip(got, pts)])
        ms += ok_s
        rows = []
        for sc in panels.SCEN_ORDER:
            left = r["scenarios"][sc]["left"]
            if not left:
                rows.append([sc.replace("_", " "), ["not built"]])
                continue
            a, b = left[0], left[mi]
            rows.append([sc.replace("_", " "), [tofixed(a["clades"], 0), tofixed(b["clades"], 0), tofixed(b["kept_pct"], 1) + "%",
                                                f"{tofixed(a['singleton_pct'], 1)}% → {tofixed(b['singleton_pct'], 1)}%"]])
        mt += rows == o["what_is_left_rows"]
    n = len(j["cases"])
    check(ms == n and worst < 1e-9, f"survival: {ms}/{n} cases, largest difference {worst:.2e} percentage points")
    check(mt == n, f"what is left table: {mt}/{n} cases, cells as the page prints them")
    r = ans["no m_T = 0 build"]
    check(r["ref_m"] == 0.001 and ans["every value"]["ref_m"] == 0, f"ref_m: {r['ref_m']} without an m_T = 0 build, else 0")
    check(r["scenarios"]["HIV_high"] == dict(survival=[], left=[], ref=None), "unbuilt HIV_high: empty lists, ref null")
    nr = 0
    for name, x in ans.items():
        for sc, d in x["scenarios"].items():
            med = j["inputs"][name]["scenarios"][sc]["median"]
            nr += (d["ref"] is None) if not med else (
                d["ref"] == dict(m=x["ref_m"], clades=med[0]["clades"]) and med[0]["m"] == x["ref_m"]
                and all(close(l["kept_pct"], 100 * l["clades"] / max(d["ref"]["clades"], 1)) for l in d["left"]))
    nt = sum(len(x["scenarios"]) for x in ans.values())
    check(nr == nt, f"ref = {{m: ref_m, clades at ref_m}} and kept_pct = 100*clades/max(ref.clades, 1): {nr}/{nt}")
    print("    example ref:", json.dumps(r["scenarios"]["control"]["ref"]))
    print("    example left row:", json.dumps(r["scenarios"]["control"]["left"][-1]))
    print("    example survival bin:", json.dumps(r["scenarios"]["control"]["survival"][-1]["bins"][1]))
    print("  memo:")
    panels.across = lambda s, q: calls.append(q) or dict(j["inputs"]["every value"], params=panels.clean_params(q))
    try:
        n0 = len(calls)
        r2 = panels.across_size(f"{store}_0", {"k": "7"})
        check(r2["cached"] and len(calls) == n0, "second call served from the memo, across not asked")
        f = panels._panel_cache_path(f"{store}_0", "across_size", [panels.clean_params({"k": "7"}), []])
        check(os.path.exists(f) and os.path.basename(f).startswith("across_size_"), f"memo file {os.path.basename(f)}")
    finally:
        panels.across = real


def b64(a):
    return base64.b64encode(np.asarray(a, np.uint16).tobytes()).decode()


def p2(top):
    print("panel2 end to end (made-up tx table):")
    store = os.path.join(top, "test_step5_p2")
    d = os.path.join(store, "tx")
    os.makedirs(d)
    rng = np.random.default_rng(1)
    runs = []
    for i in range(4):
        nd, D = 5, 4
        jl = rng.integers(0, 20, (nd, D))
        js = rng.integers(0, 20, (nd, D))
        runs.append(dict(n_days=nd, phi=1.0, n_long=3 + i, n_standard=40,
                         **{c: b64(rng.integers(0, 9, nd)) for c in panels.CELLS},
                         jumps={"long_shedder": dict(D=D, h=b64(jl)), "standard": dict(D=D, h=b64(js))}))
    json.dump(dict(scenarios=["SOT"]), open(os.path.join(d, "index.json"), "w"))
    json.dump(dict(runs=runs), open(os.path.join(d, "tx_SOT.json"), "w"))
    s = panels.panel2(store, False)["scenarios"]["SOT"]
    it = s["intensity"]
    check(s["intensity_ratio"] == dict(ratio=it["long"]["mean"] / it["standard"]["mean"], n=4),
          f"intensity_ratio {s['intensity_ratio']}")
    v = s["jump"]["long"]["violin"]
    check(v["n"] == s["jump"]["long"]["n"] and len(v["y"]) == 81, f"jump.long.violin bw {v['bw']:.4f}, n {v['n']}")
    print("    example violin:", json.dumps({k: (x[:3] + ["..."] if isinstance(x, list) else x) for k, x in v.items()}))


def base_module(top, path, name):
    commit = PREV_COMMIT if name.endswith("_prev") else BASE_COMMIT
    src = subprocess.run(["git", "-C", ROOT, "show", f"{commit}:{path}"], capture_output=True, text=True)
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
    import codehash as ch
    now = {t: panels.scoped_hash(t) for t in panels.MEMO_DEPS}
    bp = base_module(top, "figures_data_processing/panels.py", "test_step5_panels_base")
    be = base_module(top, "figures_data_processing/explore.py", "test_step5_explore_base")
    if bp is None or be is None:
        check(False, f"git show {BASE_COMMIT} failed")
        return
    base = {t: bp.scoped_hash(t) for t in bp.MEMO_DEPS}
    same = {t for t in base if base[t] == now[t]}
    check(same == set(base) - RE_KEYED, f"unchanged since {BASE_COMMIT}: {sorted((t, now[t]) for t in same)}")
    check(all(base[t] != now[t] for t in RE_KEYED), f"re-keyed: {[(t, base[t], now[t]) for t in RE_KEYED]}")
    check(set(now) - set(base) == {"across_size"} and panels._deps("across") < panels._deps("across_size"),
          f"new: across_size {now['across_size']}, on across's deps")
    ek = lambda m: {"panel": ch.names_hash(vars(m), ob._panel_deps()),
                    "meta": ch.names_hash(vars(m), ("_run_meta_build", "_hosts_of"))}
    check(ek(be) == ek(explore), f"explore's panel and meta hashes as at {BASE_COMMIT}: {ek(explore)}")
    import clades
    pp = base_module(top, "figures_data_processing/panels.py", "test_step5_panels_prev")
    pe = base_module(top, "figures_data_processing/explore.py", "test_step5_explore_prev")
    po = base_module(top, "figures_data_processing/outbreaks.py", "test_step5_outbreaks_prev")
    pc = base_module(top, "figures_data_processing/clades.py", "test_step5_clades_prev")
    if None in (pp, pe, po, pc):
        check(False, f"git show {PREV_COMMIT} failed")
        return
    prev = {t: pp.scoped_hash(t) for t in pp.MEMO_DEPS}
    check({t for t in prev if prev[t] != now[t]} == {"across_size", "episodes"} and set(prev) == set(now),
          f"since {PREV_COMMIT} only across_size and episodes (v2.6.45) re-key: {prev['across_size']} -> {now['across_size']}")
    check(ek(pe) == ek(explore), f"explore's hashes as at {PREV_COMMIT}")
    check(po.own_hash() != ob.own_hash(), f"outbreaks.own_hash re-keys: {po.own_hash()} -> {ob.own_hash()}")
    check(pc.own_hash() != clades.own_hash(), f"clades.own_hash re-keyed in v2.6.43 (sib_rank, second root, total_tx): {pc.own_hash()} -> {clades.own_hash()}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dir", default=None)
    a = ap.parse_args()
    top = tempfile.mkdtemp(prefix="test_step5_", dir=a.dir)
    try:
        keys(top)
        a14()
        a15()
        a16()
        a17(top)
        p2(top)
    finally:
        shutil.rmtree(top)
    print(f"\n{ok} ok, {fail} failed")
    sys.exit(1 if fail else 0)


if __name__ == "__main__":
    main()
