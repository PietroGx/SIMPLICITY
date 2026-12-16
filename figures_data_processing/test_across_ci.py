"""panels.across_ci: S6's band is panels._boot over the simulations' per-seed
values in the across answer, saved as its own record kind, keyed on the
across_rows records it reads. The across answer it reads (`panels._across`) is stubbed with
a made-up one; works in a throwaway directory, never on Data/.

    python figures_data_processing/test_across_ci.py [--dir DIR]
"""
import argparse, os, shutil, sys, tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path[:0] = [ROOT, HERE]
import kinds
import panels
import records
import test_kinds as tk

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


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dir", default=None)
    a = ap.parse_args()
    top = tempfile.mkdtemp(prefix="test_across_ci_", dir=a.dir)
    store = os.path.join(top, "test_store")
    calls = []
    real = panels._across, panels._in_across
    panels._across = lambda s, p: calls.append(p) or fake_across(p)
    panels._in_across = lambda s, p: {"across_rows:m0": "test"}      # the made-up across answer has no saved rows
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
        f = records.path(store, "across_ci", records.key_of(store, "across_ci", [panels.clean_params(q)])[0])
        check(os.path.basename(f).startswith("across_ci_") and os.path.exists(f), f"memo file {os.path.basename(f)}")

    finally:
        panels._across, panels._in_across = real
        shutil.rmtree(top)
    print("keys:")
    kinds.code.cache_clear()          # the digests above were taken with the stub in place
    check(kinds.KINDS["across_ci"]["inputs"] == ("across_rows",)
          and any(n.endswith("panels.py:_boot") for n in kinds.names("across_ci"))
          and not any(n.endswith(("panels.py:across_rows", "panels.py:_load_builds")) for n in kinds.names("across_ci")),
          "across_ci reads the across_rows records (their content is in the key) and its code holds _boot, "
          "not across_rows nor _load_builds")
    tk.ledger_check(check, ["across_rows", "across_ci"])
    check(kinds.digest("across_ci") != kinds.digest("across_rows"), f"across_ci has its own digest: {kinds.digest('across_ci')}")
    print(f"\n{ok} ok, {fail} failed")
    sys.exit(1 if fail else 0)


if __name__ == "__main__":
    main()
