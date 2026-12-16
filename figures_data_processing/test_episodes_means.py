"""panels.episode_view without the bootstrap (v2.6.45): episodes_per_clade and
emergence_rise_days are {mean, n} over simulations, a simulation without an
emergence episode is skipped for the rise time, bands is false, and _boot is
never called. _load_builds is stubbed with made-up builds. Then the keys:
_boot is not in episode_view's closure, and every record kind is keyed by the
version of its digest (test_kinds.ledger_check). Works in a throwaway
directory, never on Data/.

    python figures_data_processing/test_episodes_means.py [--dir DIR]
"""
import argparse, json, math, os, shutil, sys, tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path[:0] = [HERE, ROOT]
import panels                                                     # noqa: E402
import explore                                                    # noqa: E402
import outbreaks as ob                                            # noqa: E402
import clades                                                     # noqa: E402
import codehash as ch                                             # noqa: E402

ok = fail = 0


def check(cond, what):
    global ok, fail
    ok, fail = ok + bool(cond), fail + (not cond)
    print(f"  {'ok  ' if cond else 'FAIL'} {what}")


def close(a, b):
    return a is None and b is None or a is not None and b is not None and math.isclose(a, b, abs_tol=1e-12)


def C(c, founding=False, ndef=1):
    return dict(c=c, founding=founding, ndef=ndef)


def E(c, top, emg, days):
    return dict(c=c, top=top, emg=emg, days=days, amp=top)


RUNS_A = [
    dict(clades=[C(0, True, 0), C(1, ndef=2), C(2, ndef=0)],      # clade 2 is not a clade
         episodes=[E(1, .5, True, 10), E(1, .05, True, 100), E(2, .9, True, 1000), E(0, .3, False, 7)]),
    dict(clades=[C(0, True, 0), C(1), C(3, ndef=3)],
         episodes=[E(3, .2, True, 20), E(1, .2, False, 5)]),
    dict(clades=[C(0, True, 0)], episodes=[E(0, .4, False, 3)]),  # no emergence: skipped for rise
    dict(clades=[], episodes=[]),                                 # no clades: no rate
]
RUNS_B = [dict(clades=[C(0, True, 0), C(1)], episodes=[E(1, .5, False, 4)])]
IDX = dict(scenarios=["test_A", "test_B", "test_C"], counts={"test_A": 4}, failed=[])


def fake_load(store, p):
    return IDX, {"test_A": RUNS_A, "test_B": RUNS_B}


def no_boot(*a, **k):
    raise AssertionError("_boot called")


def view():
    print("episode_view:")
    panels._load_builds, panels._boot = fake_load, no_boot
    a0 = panels.episode_view("test_store", {})
    a1 = panels.episode_view("test_store", {"mf": "0.1"})
    check(a0["bands"] is False and a1["bands"] is False and a0["kind"] == "episodes", "bands: false at the top level")
    s = a0["scenarios"]["test_A"]
    print("    example:", json.dumps(s))
    check(s["runs"] == 4, "runs: 4")
    e, r = s["episodes_per_clade"], s["emergence_rise_days"]
    check(set(e) == set(r) == {"mean", "n"}, "{mean, n}: no lo/hi")
    check(close(e["mean"], (3 / 2 + 2 / 3 + 1) / 3) and e["n"] == 3,
          f"m_F 0: episodes_per_clade mean of 3/2, 2/3, 1 over 3 simulations: {e}")
    check(close(r["mean"], (55 + 20) / 2) and r["n"] == 2,
          f"m_F 0: rise mean of the simulations' means 55, 20, not the pooled 43.33: {r}")
    check(s["n_episodes"] == 6 and s["n_rise_clades"] == 3, "m_F 0: n_episodes 6, n_rise_clades 3")
    s = a1["scenarios"]["test_A"]
    check(close(s["episodes_per_clade"]["mean"], (1 + 2 / 3 + 1) / 3) and s["episodes_per_clade"]["n"] == 3,
          "m_F 0.1: the 0.05 episode drops, episodes_per_clade (1 + 2/3 + 1)/3")
    check(close(s["emergence_rise_days"]["mean"], 15) and s["emergence_rise_days"]["n"] == 2
          and s["n_episodes"] == 5 and s["n_rise_clades"] == 2, "m_F 0.1: rise (10 + 20)/2, n 2; 5 episodes, 2 rise clades")
    b = a0["scenarios"]["test_B"]
    check(b["emergence_rise_days"] == dict(mean=None, n=0) and close(b["episodes_per_clade"]["mean"], .5),
          f"no emergence episode anywhere: rise {b['emergence_rise_days']}")
    c = a0["scenarios"]["test_C"]
    check(c["runs"] == 0 and c["episodes_per_clade"] == c["emergence_rise_days"] == dict(mean=None, n=0)
          and c["n_episodes"] == c["n_rise_clades"] == 0, "no runs: means None, n 0")


def keys(top):
    print("keys:")
    import kinds
    import test_kinds as tk
    names = ch.closure_names(panels.episode_view, tuple(kinds.OUTSIDE))
    check(any(n.endswith("panels.py:_mean_n") for n in names) and not any(n.endswith("panels.py:_boot") for n in names),
          "_boot not on the episodes path (episode_view's closure holds _mean_n, not _boot)")
    tk.ledger_check(check)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dir", default=None)
    a = ap.parse_args()
    top = tempfile.mkdtemp(prefix="test_episodes_means_", dir=a.dir)
    try:
        keys(top)
        view()
    finally:
        shutil.rmtree(top)
    print(f"\n{ok} ok, {fail} failed")
    sys.exit(1 if fail else 0)


if __name__ == "__main__":
    main()
