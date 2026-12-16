#!/usr/bin/env python3
"""k_d from the diagnosis rate: simplicity.tuning.diagnosis_rate.get_k_d_from_diagnosis_rate
(rule K_D_RULE) against the target, an independent bisection and the old linear
search, and one real simulation through simplicity.runners.unit_run.run_seeded_simulation.

    python -I tests/test_diagnosis_rate.py [--dir DIR] [--no-sim]

The simulation copies the settings and repeats of the edge_case group (tau_3 7.5,
tau_3_long 350.23, 300 hosts, 365 days) from the refactoring fixture
Data/test_smoke_impact_long_shedders_#test-refactor-fixture-1 into a scratch
Data/ named test_diagnosis_rate_*, runs repeat 0 under
systemd-run --user --scope -p MemoryMax=2G, and removes the scratch at exit.
"""
import argparse, json, os, re, shutil, subprocess, sys, tempfile, time

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
FIXTURE_EXP = "test_smoke_impact_long_shedders_#test-refactor-fixture-1"
EXP = "test_diagnosis_rate_#1"
GROUP = "exp__edge_case"
TAUS = dict(tau_1=2.86, tau_2=3.91, tau_4=8)
TAU_3S = (7.5, 48.23, 94.23, 109.0, 133.5, 350.23)
TARGETS = (0.01, 0.05, 0.1, 0.3)
# tau_3: (linear-search-v0 k_d, the rate it gives, exact root), target 0.1
TABLE = {7.5: (0.0055, 0.10014, 0.005492), 48.23: (0.0017, 0.09685, 0.001759),
         94.23: (0.0010, 0.10036, 0.000996), 350.23: (0.0003, 0.10257, 0.000292)}

ok = fail = 0


def check(cond, what):
    global ok, fail
    ok, fail = ok + bool(cond), fail + (not cond)
    print(f"  {'ok  ' if cond else 'FAIL'} {what}", flush=True)


def child(scratch, group, index):
    os.chdir(scratch)
    sys.path.insert(0, ROOT)
    import simplicity
    assert simplicity.__file__.startswith(os.path.join(ROOT, "simplicity")), simplicity.__file__
    sys.path.insert(0, os.path.join(ROOT, "scripts", "experiments_pipeline"))
    import impact_long_shedders_config as cfg
    import simplicity.runners.unit_run as unit_run
    cfg.set_experiment_output_env()
    unit_run.run_seeded_simulation(EXP, group, int(index))


sys.path.insert(0, ROOT)


def linear_search_v0(dr, target, tau_1, tau_2, tau_3, tau_4):
    """The rule before brentq-v1, verbatim in behaviour (v2.7.20)."""
    step = k_d = 0.0001
    rate = dr.get_diagnosis_rate_in_percent(tau_1, tau_2, tau_3, tau_4, k_d)
    n = 0
    while abs(rate - target) > 0.001 and n < 10000:
        k_d += step if rate < target else -step
        rate = dr.get_diagnosis_rate_in_percent(tau_1, tau_2, tau_3, tau_4, k_d)
        n += 1
    return round(k_d, 4)


def bisection(dr, target, tau_3):
    rate = lambda k: dr.get_diagnosis_rate_in_percent(TAUS["tau_1"], TAUS["tau_2"], tau_3, TAUS["tau_4"], k)
    lo, hi = 0.0, 1.0
    for _ in range(200):
        mid = (lo + hi) / 2
        if mid in (lo, hi):
            break
        lo, hi = (mid, hi) if rate(mid) < target else (lo, mid)
    return (lo + hi) / 2


def k_d(dr, target, tau_3):
    return dr.get_k_d_from_diagnosis_rate(target, TAUS["tau_1"], TAUS["tau_2"], tau_3, TAUS["tau_4"])


def rate(dr, kd, tau_3):
    return dr.get_diagnosis_rate_in_percent(TAUS["tau_1"], TAUS["tau_2"], tau_3, TAUS["tau_4"], kd)


def counted(dr, fn):
    import scipy.linalg
    real, n = scipy.linalg.expm, [0]

    def expm(*a, **k):
        n[0] += 1
        return real(*a, **k)
    scipy.linalg.expm = expm
    try:
        return fn(), n[0]
    finally:
        scipy.linalg.expm = real


def section_function(dr):
    import numpy as np
    print(f"\nA. {dr.K_D_RULE} on tau_3 x target")
    check(dr.K_D_RULE == "brentq-v1", f"K_D_RULE is {dr.K_D_RULE!r}")
    for t3 in TAU_3S:
        grid = np.geomspace(1e-6, 0.1, 60)
        r = np.array([rate(dr, g, t3) for g in grid])
        check(bool(np.all(np.diff(r) > 0)), f"tau_3={t3}: rate strictly increasing on 60 k_d in [1e-6, 0.1] "
                                            f"({r[0]:.2e} .. {r[-1]:.4f})")
        for tg in TARGETS:
            kd, n = counted(dr, lambda: k_d(dr, tg, t3))
            ref = bisection(dr, tg, t3)
            err = abs(rate(dr, kd, t3) - tg)
            check(err < 1e-9 and abs(kd - ref) <= 1e-9 * ref and n < 100 and isinstance(kd, float),
                  f"tau_3={t3:7.2f} target {tg}: k_d={kd:.9g}, |rate-target|={err:.1e}, "
                  f"bisection {ref:.9g} (rel {abs(kd - ref) / ref:.1e}), {n} expm calls")


def section_table(dr):
    print("\nB. the four rows measured on v2.7.20 (target 0.1)")
    times = {}
    for t3, (old_kd, old_rate, root) in TABLE.items():
        t0 = time.perf_counter()
        (old, n_old) = counted(dr, lambda: linear_search_v0(dr, 0.1, TAUS["tau_1"], TAUS["tau_2"], t3, TAUS["tau_4"]))
        t1 = time.perf_counter()
        (new, n_new) = counted(dr, lambda: k_d(dr, 0.1, t3))
        t2 = time.perf_counter()
        times[t3] = (t1 - t0, n_old, t2 - t1, n_new)
        check(old == old_kd and round(float(rate(dr, old, t3)), 5) == old_rate,
              f"tau_3={t3}: linear-search-v0 gives {old} at rate {rate(dr, old, t3):.5f} (table: {old_kd}, {old_rate})")
        check(round(new, 6) == root, f"tau_3={t3}: brentq-v1 gives {new:.9f} -> {round(new, 6)} (table root {root}); "
                                     f"change vs v0 {100 * (new - old) / old:+.2f}%")
    print("\n   wall time of the k_d step, target 0.1")
    print("   tau_3    linear-search-v0         brentq-v1")
    for t3, (a, na, b, nb) in times.items():
        print(f"   {t3:7.2f}  {a * 1e3:9.1f} ms {na:6d} expm  {b * 1e3:7.1f} ms {nb:3d} expm")


def section_raises(dr):
    print("\nC. unreachable targets")
    check(k_d(dr, 0.0, 48.23) == 0.0 and rate(dr, 0.0, 48.23) == 0.0, "target 0 (settings minimum) gives k_d 0, rate 0")
    for tg in (-0.1, 1.0, 1.5, 1 - 1e-16):
        try:
            k_d(dr, tg, 48.23)
            raised = False
        except ValueError as e:
            raised = str(e)
        check(bool(raised), f"target {tg} raises ValueError: {raised}")


def section_simulation(a, dr):
    print(f"\nD. one simulation through unit_run.run_seeded_simulation ({GROUP}, repeat 0)")
    src = os.path.join(ROOT, "Data", FIXTURE_EXP)
    if not os.path.isdir(src):
        check(False, f"no {src}: build it with figures_data_processing/make_test_refactor_fixture.py")
        return
    scratch = tempfile.mkdtemp(prefix="test_diagnosis_rate_", dir=a.dir)
    try:
        data = os.path.join(scratch, "Data")
        exp = os.path.join(data, EXP)
        os.makedirs(os.path.join(exp, "03_Repeats"))
        shutil.copy(os.path.join(ROOT, "Data", "reference.txt"), data)
        shutil.copytree(os.path.join(ROOT, "Data", "00_Reference_parameters"),
                        os.path.join(data, "00_Reference_parameters"))
        for d in ("01_Settings", "02_Simulations"):
            shutil.copytree(os.path.join(src, d), os.path.join(exp, d))
        os.makedirs(os.path.join(exp, "03_Repeats", GROUP))
        shutil.copy(os.path.join(src, "03_Repeats", GROUP, "repeats.json"), os.path.join(exp, "03_Repeats", GROUP))
        with open(os.path.join(exp, "03_Repeats", GROUP, "repeats.json")) as fh:
            rep = json.load(fh)[0]
        with open(os.path.join(exp, "02_Simulations", rep["stem"] + ".json")) as fh:
            p = json.load(fh)
        check(p["population_size"] <= 300 and p["final_time"] <= 365,
              f"{rep['stem'][:8]}: {p['population_size']} hosts, {p['final_time']} days, "
              f"tau_3 {p['tau_3']}, tau_3_long {p['tau_3_long']}")
        cmd = ["systemd-run", "--user", "--scope", "-q", "-p", "MemoryMax=2G", sys.executable, "-I",
               os.path.abspath(__file__), "--child", scratch, GROUP, "0"]
        t0 = time.time()
        r = subprocess.run(cmd, cwd=ROOT, capture_output=True, text=True)
        out = os.path.join(exp, "04_Output", GROUP, rep["stem"], "seed_0000")
        check(r.returncode == 0 and os.path.isfile(os.path.join(out, "final_time.csv")),
              f"exit {r.returncode} in {time.time() - t0:.0f} s, final_time.csv written")
        if r.returncode:
            print(r.stdout[-2000:], r.stderr[-3000:])
        lines = [l for l in r.stdout.splitlines() if l.startswith("[k_d] ")]
        check(len(lines) == 1, f"one [k_d] line in the run's output: {lines}")
        if not lines:
            return
        rec = json.loads(re.sub(r"^\[k_d\] .*?: (\{.*\})$", r"\1", lines[0]))
        want = {"k_d_standard": dr.get_k_d_from_diagnosis_rate(p["diagnosis_rate_standard"], p["tau_1"], p["tau_2"], p["tau_3"], p["tau_4"]),
                "k_d_long": dr.get_k_d_from_diagnosis_rate(p["diagnosis_rate_long"], p["tau_1"], p["tau_2"], p["tau_3_long"], p["tau_4"]),
                "k_d_rule": dr.K_D_RULE}
        check(rec == want, f"recorded {rec} == the function on the run's parameters")
        f = os.path.join(out, "k_d.json")
        if os.path.isfile(f):
            with open(f) as fh:
                check(json.load(fh) == want, f"{os.path.relpath(f, scratch)} == the function on the run's parameters")
        else:
            print(f"  PENDING no {os.path.relpath(f, scratch)}: simplicity/simulation.py does not write it yet")
    finally:
        shutil.rmtree(scratch, ignore_errors=True)
        check(not os.path.exists(scratch), f"scratch {scratch} removed")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dir", default=None)
    ap.add_argument("--no-sim", action="store_true")
    ap.add_argument("--child", nargs=3, help=argparse.SUPPRESS)
    a = ap.parse_args()
    if a.child:
        return child(*a.child)
    import simplicity
    assert simplicity.__file__.startswith(os.path.join(ROOT, "simplicity")), simplicity.__file__
    import simplicity.tuning.diagnosis_rate as dr
    section_function(dr)
    section_table(dr)
    section_raises(dr)
    if not a.no_sim:
        section_simulation(a, dr)
    print(f"\n{ok} ok, {fail} FAIL")
    sys.exit(1 if fail else 0)


if __name__ == "__main__":
    main()
