"""panels.episode_view without the bootstrap (v2.6.45): episodes_per_clade and
emergence_rise_days are {mean, n} over simulations, a simulation without an
emergence episode is skipped for the rise time, bands is false, and _boot is
never called. _load_builds is stubbed with made-up builds. Then the keys: only
"episodes" re-keys; every other panels.scoped_hash, explore's hashes,
outbreaks.own_hash and clades.own_hash are as at BASE_COMMIT or at their
deliberate re-keys. Works in a throwaway directory, never on Data/.

    python figures_data_processing/test_episodes_means.py [--dir DIR]
"""
import argparse, importlib.util, json, math, os, shutil, subprocess, sys, tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path[:0] = [HERE, ROOT]
import panels                                                     # noqa: E402
import explore                                                    # noqa: E402
import outbreaks as ob                                            # noqa: E402
import clades                                                     # noqa: E402
import codehash as ch                                             # noqa: E402

BASE_COMMIT = "8aa0077"   # v2.6.41, before the means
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
    check("_boot" not in panels._deps("episodes"), f"_boot not on the episodes path: {sorted(panels._deps('episodes'))}")
    now = {t: panels.scoped_hash(t) for t in panels.MEMO_DEPS}
    mods = [base_module(top, f"figures_data_processing/{m}.py", f"test_episodes_means_{m}_base")
            for m in ("panels", "explore", "outbreaks", "clades")]
    if None in mods:
        check(False, f"git show {BASE_COMMIT} failed")
        return
    bp, be, bo, bc = mods
    base = {t: bp.scoped_hash(t) for t in bp.MEMO_DEPS}
    check(set(base) == set(now) and {t for t in now if now[t] != base[t]} == {"episodes"},
          f"only episodes re-keys since {BASE_COMMIT}: {base['episodes']} -> {now['episodes']}")
    print("    unchanged:", sorted((t, now[t]) for t in now if t != "episodes"))
    ek = lambda m: {"panel": ch.names_hash(vars(m), ob._panel_deps()),
                    "meta": ch.names_hash(vars(m), ("_run_meta_build", "_hosts_of"))}
    check(ek(be) == ek(explore), f"explore's panel and meta hashes as at {BASE_COMMIT}: {ek(explore)}")
    # v2.6.48 (pooled_medians, episode_list, Holm notes) and v2.6.49 (grid without
    # pooled_medians, dropped episode_list) re-keyed outbreaks deliberately
    check(bo.own_hash() == ob.own_hash() or ob.own_hash() == "2adbf5a01de7",
          f"outbreaks.own_hash as at {BASE_COMMIT} or v2.6.49: {ob.own_hash()}")
    # v2.6.43 (sib_rank, second root, total_tx), v2.6.47 (egain/eloss) and v2.6.54 (in_daily) re-keyed clades deliberately
    check(bc.own_hash() == clades.own_hash() or clades.own_hash() == "6134962b8b5c",
          f"clades.own_hash as at {BASE_COMMIT} or v2.6.54: {clades.own_hash()}")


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
