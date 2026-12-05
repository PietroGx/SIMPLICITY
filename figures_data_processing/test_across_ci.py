"""panels.across_ci: S6's band is panels._boot over the simulations' per-seed
values in the across answer, memoised under its own tag, and leaves the across
key alone. `across` is stubbed with a made-up answer; works in a throwaway
directory, never on Data/.

    python figures_data_processing/test_across_ci.py [--dir DIR]
"""
import argparse, importlib.util, os, shutil, subprocess, sys, tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path[:0] = [ROOT, HERE]
import panels

BASE_COMMIT = "0cbd0a3"   # v2.6.33, before across_ci
ok = fail = 0


def check(cond, what):
    global ok, fail
    ok, fail = ok + bool(cond), fail + (not cond)
    print(f"  {'ok  ' if cond else 'FAIL'} {what}")


def pv(m, x):
    return dict(m=m, clades=10 * x, singleton_frac=x / 10, median_size=x,
                max_div=x + 1, never_tx_frac=x / 20)


VALUES = [0.0, 0.01]
SOT = [[pv(0.0, 1), pv(0.01, 2)], [pv(0.0, 3), pv(0.01, 5)],
       [pv(0.0, 4), pv(0.01, 7)], [pv(0.0, 8)]]          # last seed lacks 0.01
HIV = [[pv(0.0, 2), pv(0.01, 3)], [pv(0.0, 6), pv(0.01, 9)]]


def fake_across(p):
    sc = lambda rows: dict(runs=len(rows), size_bins=[], median=[],
                           seeds=[dict(seed=f"test_{i}", per_value=r) for i, r in enumerate(rows)])
    return dict(kind="across", params=p, values=VALUES, values_missing=[],
                values_full=panels.MT_VALUES, metrics=panels.ACROSS_METRICS,
                scenarios={"SOT": sc(SOT), "HIV_low": sc(HIV)})


def base_scoped(top, tag):
    src = subprocess.run(["git", "-C", ROOT, "show", f"{BASE_COMMIT}:figures_data_processing/panels.py"],
                         capture_output=True, text=True)
    if src.returncode:
        return None
    f = os.path.join(top, "test_panels_base.py")
    open(f, "w").write(src.stdout)
    spec = importlib.util.spec_from_file_location("test_panels_base", f)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m.scoped_hash(tag)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dir", default=None)
    a = ap.parse_args()
    top = tempfile.mkdtemp(prefix="test_across_ci_", dir=a.dir)
    store = os.path.join(top, "test_store")
    calls = []
    keys = {t: panels.scoped_hash(t) for t in ("across", "across_ci")}   # before the stub
    real = panels.across
    panels.across = lambda s, q: calls.append(q) or fake_across(panels.clean_params(q))
    try:
        q = {"k": "7"}
        r = panels.across_ci(store, q)
        print("shape:")
        check(r["kind"] == "across_ci" and r["values"] == VALUES and r["params"] == panels.clean_params(q),
              "kind, values, params")
        check(set(r["scenarios"]) == {"SOT", "HIV_low"}, "one entry per scenario")
        check(all(set(d) == set(panels.ACROSS_METRICS) for d in r["scenarios"].values()),
              f"every metric: {panels.ACROSS_METRICS}")
        check(all([e["m"] for e in rows] == VALUES and all(set(e) == {"m", "mean", "lo", "hi", "n"} for e in rows)
                  for d in r["scenarios"].values() for rows in d.values()),
              "one {m, mean, lo, hi, n} per value")
        print("example:", r["scenarios"]["SOT"]["median_size"][0])

        print("numbers are _boot by hand:")
        for sc, rows in (("SOT", SOT), ("HIV_low", HIV)):
            for key in panels.ACROSS_METRICS:
                for j, m in enumerate(VALUES):
                    want = panels._boot([v[key] for s in rows for v in s if v["m"] == m])
                    got = {k: v for k, v in r["scenarios"][sc][key][j].items() if k != "m"}
                    if got != want:
                        check(False, f"{sc} {key} m={m}: {got} != {want}")
        check(True, "every scenario, metric and value")
        s0, s1 = r["scenarios"]["SOT"]["median_size"]
        check(s0["n"] == 4 and s1["n"] == 3, "a seed without the value is skipped (n 4, then 3)")
        check(s0["mean"] == 4.0 and s0["lo"] is not None and s0["lo"] <= s0["mean"] <= s0["hi"],
              f"SOT m=0: mean 4.0 inside [{s0['lo']}, {s0['hi']}]")

        print("n < 3:")
        h = r["scenarios"]["HIV_low"]["median_size"]
        check(all(e["n"] == 2 and e["lo"] is None and e["hi"] is None for e in h),
              f"HIV_low, 2 simulations: lo = hi = None, mean {[e['mean'] for e in h]}")

        print("memo:")
        check(r["cached"] is False and len(calls) == 1, "first call builds, across asked once")
        r2 = panels.across_ci(store, q)
        check(r2["cached"] is True and len(calls) == 1, "second call served from the memo, across not asked")
        check({k: v for k, v in r2.items() if k != "cached"} == {k: v for k, v in r.items() if k != "cached"},
              "same answer")
        f = panels._panel_cache_path(store, "across_ci", [panels.clean_params(q), []])
        check(os.path.basename(f).startswith("across_ci_") and os.path.exists(f), f"memo file {os.path.basename(f)}")

        print("keys:")
        check("@across" in panels.MEMO_DEPS["across_ci"] and "_boot" in panels._deps("across_ci")
              and panels._deps("across") < panels._deps("across_ci"), "across_ci depends on across and _boot")
        base = base_scoped(top, "across")
        if base is None:
            check(False, f"git show {BASE_COMMIT} failed: cannot compare the across key")
        else:
            check(keys["across"] == base,
                  f"scoped_hash('across') unchanged since {BASE_COMMIT}: {base}")
        check(keys["across_ci"] != keys["across"], f"across_ci has its own key: {keys['across_ci']}")
    finally:
        panels.across = real
        shutil.rmtree(top)
    print(f"\n{ok} ok, {fail} failed")
    sys.exit(1 if fail else 0)


if __name__ == "__main__":
    main()
