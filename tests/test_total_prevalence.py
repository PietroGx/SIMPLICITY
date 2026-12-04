"""Total prevalence: export_transmissions._one on synthetic individuals data,
with and without a long-shedder onset, then panels.prevalence over the store
those records make. Also onset_meta on settings files, and an old table (no
`onset` in meta). Writes only under a temp directory.

    python -I tests/test_total_prevalence.py
"""
import copy, json, os, shutil, sys, tempfile

import numpy as np
import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path[:0] = [ROOT, os.path.join(ROOT, "figures_data_processing"), os.path.join(ROOT, "figures_data_processing", "prep")]
import export_transmissions as et
import panels

ok = fail = 0
TMP = tempfile.mkdtemp(prefix="test_total_prevalence_")


def check(cond, what):
    global ok, fail
    ok, fail = ok + bool(cond), fail + (not cond)
    print(f"  {'ok  ' if cond else 'FAIL'} {what}")


def synthetic(rng, n, ratio, n_start=10, onset_after=None):
    """n hosts ever infected, in infection order. Before the onset (the first
    `onset_after` infections) every host is standard, as population.py makes
    them; after it each is long with probability `ratio`."""
    t = np.sort(rng.uniform(0, 300, n))
    t[:n_start] = 0.0
    long_ = rng.uniform(size=n) < ratio
    if onset_after is not None:
        long_[:onset_after] = False
    par = ["root"] * n_start + [str(rng.integers(0, j)) for j in range(n_start, n)]
    kids = {j: [] for j in range(n)}
    for j in range(n_start, n):
        kids[int(par[j])].append({"individual_infected": j, "time_infection": t[j],
                                  "transmitted_lineage": "wt"})
    return pd.DataFrame({"type": np.where(long_, "long_shedder", "standard"),
                         "parent": par, "t_infection": t,
                         "new_infections": [kids[j] for j in range(n)],
                         "inherited_lineage": ["wt"] * n},
                        index=range(n)), int(long_.sum())


def run_one(ind):
    et.om.read_individuals_data = lambda _: ind
    et.om.read_phylogenetic_data = lambda _: pd.DataFrame(columns=["Lineage_name", "Genome"])
    et.om.read_final_time = lambda _: 300.0
    et.pre.phi_day = lambda _: None
    return et._one(("sc", "/x/seed_0000"))


def store_with(cases, onset_key=True):
    d = tempfile.mkdtemp(dir=TMP)
    os.makedirs(os.path.join(d, "tx"))
    meta = {}
    for sc, (ratio, onset, runs) in cases.items():
        meta[sc] = {"ratio": ratio, "duration": 109.0}
        if onset_key:
            meta[sc]["onset"] = onset
        json.dump({"scenario": sc, "runs": runs}, open(os.path.join(d, "tx", f"tx_{sc}.json"), "w"))
    json.dump({"scenarios": list(cases), "meta": meta, "code": "test", "counts": {}},
              open(os.path.join(d, "tx", "index.json"), "w"))
    return d


rng = np.random.default_rng(1)
N, SIMS, RATIO, THR = 3000, 40, 0.12, 1500

print("per simulation (export_transmissions._one):")
recs = {"whole": [], "onset": []}
exact = True
for s in range(SIMS):
    for kind, after in (("whole", None), ("onset", THR)):
        ind, nl = synthetic(rng, N, RATIO, onset_after=after)
        _, _, rec, err = run_one(ind)
        exact &= err is None and rec["n_long"] == nl and rec["n_infected"] == N
        recs[kind].append(rec)
check(exact, f"n_long and n_infected exact on all {2 * SIMS} synthetic simulations")

d = store_with({"HIV_high": (RATIO, None, recs["whole"]),
                "HIV_low": (RATIO, {"at_switch": True, "threshold": THR}, recs["onset"])})
pv = panels.prevalence(d)
print("aggregated (panels.prevalence):")
w, o = pv["HIV_high"], pv["HIV_low"]
sh_w = np.array([r["n_long"] / r["n_infected"] for r in recs["whole"]])
sh_o = np.array([r["n_long"] / r["n_infected"] for r in recs["onset"]])
check(w["total"]["n"] == SIMS and np.isclose(w["total"]["mean"], sh_w.mean())
      and np.isclose(w["total"]["lo"], np.percentile(sh_w, 2.5))
      and np.isclose(w["total"]["hi"], np.percentile(sh_w, 97.5)),
      "mean and 2.5-97.5 percentile range of the per-simulation shares")
se = np.sqrt(RATIO * (1 - RATIO) / N / SIMS)
check(abs(w["total"]["mean"] - RATIO) < 4 * se,
      f"no onset: total {w['total']['mean']:.4f} agrees with design {RATIO} (4 SE = {4 * se:.4f})")
check(w["total"]["lo"] <= RATIO <= w["total"]["hi"], "no onset: design inside the range of simulations")
check(w["scope"] == "whole" and w["onset"] is None, "no onset: scope whole")
exp = RATIO * (N - THR) / N
check(abs(o["total"]["mean"] - exp) < 4 * se and o["total"]["hi"] < RATIO,
      f"onset after {THR} of {N}: total {o['total']['mean']:.4f} near {exp:.4f}, range below design")
check(o["scope"] == "after_onset" and o["design"] == RATIO
      and o["onset"] == {"at_switch": True, "threshold": THR}, "onset: scope after_onset, design kept")

out = panels._with_prevalence(d, {"scenarios": {"HIV_low": {"prevalence": RATIO}, "SOT": {}}})
check(out["scenarios"]["HIV_low"]["prevalence_total"] == o["total"]
      and out["scenarios"]["HIV_low"]["prevalence_scope"] == "after_onset"
      and "prevalence_total" not in out["scenarios"]["SOT"], "served answer decorated per scenario")
check(panels.prevalence(d) is pv, "cached while the table is unchanged")

print("old stores:")
d2 = store_with({"HIV_high": (RATIO, None, recs["whole"][:2])}, onset_key=False)
p2 = panels.prevalence(d2)["HIV_high"]
check(p2["scope"] is None and p2["onset"] is None, "no `onset` in meta: scope None")
check(p2["total"]["n"] == 2 and p2["total"]["lo"] is None, "below 3 simulations: mean, no range")
check(panels.prevalence(tempfile.mkdtemp(dir=TMP)) == {}, "no table: {}")

print("onset_meta (export_transmissions):")
base = json.load(open(os.path.join(ROOT, "scripts", "experiments_settings", "Test_R_switch.json")))
sd = tempfile.mkdtemp(dir=TMP)
et.setup_dir = lambda stamp, consensus: sd
for name, edit, want in (
        ("at switch", lambda s: None, {"at_switch": True, "threshold": 9000}),
        ("day 200", lambda s: [x.update(long_shedder_onset_at_switch=False, long_shedder_onset=200.0)
                               for x in s["scenarios"][1:]], {"day": 200.0}),
        ("none", lambda s: [x.update(long_shedder_onset_at_switch=False) for x in s["scenarios"]], None)):
    s = copy.deepcopy(base)
    edit(s)
    json.dump(s, open(os.path.join(sd, et.es.RUN_SETTINGS_FILENAME), "w"))
    m = et.onset_meta("impact_long_shedders", "test")
    check(m["control"] is None and all(m[sc] == want for sc in ("SOT", "HIV_low", "HIV_high", "edge_case")),
          f"{name}: {want}, control None")

shutil.rmtree(TMP)
print(f"\n{ok} ok, {fail} failed")
sys.exit(1 if fail else 0)
