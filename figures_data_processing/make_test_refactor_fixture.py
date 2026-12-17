#!/usr/bin/env python3
"""The refactoring fixture: 5 scenarios x 2 seeds, 300 hosts, 365 days, and the
figure store made from it by the normal local path. test_fixture_answers.py
pins every answer the studio serves on this store.

    python -I figures_data_processing/make_test_refactor_fixture.py [--clean] [--all-builds]
        [--only sims|store]

Built with the pipeline's own path, under SIMPLICITY_SMOKE=1 so every name it
makes starts test_smoke_:
  settings   the default settings file through experiment_settings.smoke,
             then population 300 (starting infected 30, smoke's N//10), 365 days,
             2 seeds; recorded in setup_data/ by the pipeline's record_settings
  table      impact_long_shedders_cal_2.write_frozen_table with no calibration:
             each rate is the geometric centre of its settings range
  sims       impact_long_shedders_exp.load_calibration_table ->
             build_exp_phase_settings -> simplicity.runme.run_experiment_phase,
             one repeat at a time, each in its own
             systemd-run --user --scope -p MemoryMax=2G
  store      prepare.py --local (check, tx, runs, explore, grid, warm; no
             fig1_model, no pack) under one such scope, --procs 1. With
             --all-builds also sweep.py --mt-values 0 before the warm step:
             the grid left m_T = 0 in v2.7.24, and the fixture stays the store
             of an experiment precomputed before that (pins at m_T = 0, and
             the clade_build reference of versions.py prove, keep their builds)

The model's names cannot carry this fixture's name: the figure code only
reads an experiment called <impact_long_shedders name>_#<stamp>, and a stamp
holds no underscore. So:
  raw        Data/test_smoke_impact_long_shedders_#test-refactor-fixture-1/
  store      Data/test_refactor_fixture_#1/figures/
               test_smoke_impact_long_shedders_test-refactor-fixture-1/exploration
  settings   Data/test_refactor_fixture_#1/test_refactor_fixture_settings.json
--clean deletes exactly these two folders first.
"""
import argparse, json, math, os, shutil, subprocess, sys, time

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
PIPE = os.path.join(ROOT, "scripts", "experiments_pipeline")
os.chdir(ROOT)
sys.path[:0] = [HERE, ROOT, PIPE]
os.environ["SIMPLICITY_SMOKE"] = "1"

STAMP = "test-refactor-fixture-1"
EXP_NAME = "test_smoke_impact_long_shedders"
EXPERIMENT = f"{EXP_NAME}_#{STAMP}"
FIXTURE = os.path.join(ROOT, "Data", "test_refactor_fixture_#1")
BASE_STORE = os.path.join(FIXTURE, "figures")
SETTINGS = os.path.join(FIXTURE, "test_refactor_fixture_settings.json")
RAW = os.path.join(ROOT, "Data", EXPERIMENT)
STORE = os.path.join(BASE_STORE, f"{EXP_NAME}_{STAMP}", "exploration")
POPULATION, FINAL_TIME, SEEDS = 300, 365, 2
SCOPE = ["systemd-run", "--user", "--scope", "-q", "-p", "MemoryMax=2G"]
PY = sys.executable


def env():
    """What every step of the fixture runs under."""
    e = dict(os.environ, SIMPLICITY_SMOKE="1", SIMPLICITY_EXPERIMENT_SETTINGS=SETTINGS,
             CONDA_DEFAULT_ENV="simplicity")
    e["PATH"] = os.path.dirname(PY) + os.pathsep + e.get("PATH", "")
    for k in ("STORE", "STAMP", "EXP_NAME", "SEEDS"):
        e.pop(k, None)
    return e


def write_settings():
    import experiment_settings as es
    s = es.smoke(es.load(es.DEFAULT_SETTINGS))
    p = s["population"]
    p["population_size"] = POPULATION
    p["infected_individuals_at_start"] = min(p["infected_individuals_at_start"], POPULATION // 10)
    p["final_time"] = FINAL_TIME
    s["seeds"]["exp"] = SEEDS
    s["description"] = ("test_refactor_fixture_#1: the default settings through "
                        "experiment_settings.smoke, population 300, 365 days, 2 seeds")
    s = es.check(s, "test_refactor_fixture settings")
    os.makedirs(FIXTURE, exist_ok=True)
    es.write(s, SETTINGS)
    es.activate(SETTINGS)
    return s


class OneScopeEach:
    """A simplicity runner: every repeat in its own process and memory scope, in order."""

    @staticmethod
    def run_seeded_simulations(experiment_name, run_seeded_simulation, groups=None):
        import simplicity.jobs as jobs
        for group, record in jobs.all_repeats(experiment_name, groups):
            t0 = time.time()
            cmd = SCOPE + [PY, "-I", os.path.abspath(__file__), "--repeat", group, str(record["index"])]
            rc = subprocess.run(cmd, cwd=ROOT, env=env()).returncode
            print(f"[fixture] {group} repeat {record['index']}: exit {rc}, {time.time() - t0:.1f} s", flush=True)
            if rc:
                raise SystemExit(f"repeat {group}#{record['index']} failed ({rc})")


def run_repeat(group, index):
    import simplicity.runners.unit_run as unit_run
    unit_run.run_seeded_simulation(EXPERIMENT, group, int(index))


def sims():
    s = write_settings()
    import argparse as ap
    import simplicity.dir_manager as dm
    import simplicity.runme as runme
    import impact_long_shedders_config as cfg
    import impact_long_shedders_cal_2 as cal2
    import impact_long_shedders_exp as expmod
    import run_impact_long_shedders_pipeline as pipe
    assert cfg.exp_name("distribution") == EXP_NAME, cfg.exp_name("distribution")
    assert cfg.USER_FIXED_PARAMS["population_size"] == POPULATION, cfg.USER_FIXED_PARAMS
    pipe.record_settings(s, STAMP, "distribution")
    centre = lambda r: math.sqrt(r["min"] * r["max"])
    std_nsr = centre(cfg.NSR_RANGES["cal_std"])
    long_nsr = centre(cfg.NSR_RANGES["cal_long"])
    sp = cfg.sm.read_standard_parameters_values()
    by_group = {pair: long_nsr for pair in cfg.unique_long_tau_r_long_pairs(sp)}
    args = ap.Namespace(consensus="distribution", R=cfg.USER_FIXED_PARAMS["R"],
                        ih_virus_emergence_rate=cfg.USER_FIXED_PARAMS["IH_virus_emergence_rate"],
                        target_osr_long=cfg.SETTINGS["targets"]["osr_long"], model="exp")
    table = cal2.write_frozen_table(STAMP, std_nsr, by_group, args, "test_none", "test_none")
    df = expmod.load_calibration_table(table)
    cfg.set_experiment_output_env()
    dm.mark_experiment_started(EXPERIMENT)
    rows = [row for _, row in df.iterrows()]
    runme.run_experiment_phase(EXPERIMENT, cfg.build_exp_phase_settings(rows, SEEDS, "distribution"),
                               simplicity_runner=OneScopeEach, append=False)


def store(all_builds):
    ident = ["--stamp", STAMP, "--exp-name", EXP_NAME, "--store", BASE_STORE, "--seeds", str(SEEDS), "--procs", "1"]
    prep = SCOPE + [PY, "-I", os.path.join(HERE, "prepare.py"), "--local"] + ident
    cmds = [prep + ["--skip", "fig1_model"]]
    if all_builds:
        cmds = [prep + ["--skip", "fig1_model,warm", "--all-builds"],
                SCOPE + [PY, "-I", os.path.join(HERE, "sweep.py"), "--mt-values", "0"] + ident,
                prep + ["--only", "warm"]]
    for cmd in cmds:
        print(f"[fixture] {' '.join(cmd)}", flush=True)
        rc = subprocess.run(cmd, cwd=ROOT, env=env()).returncode
        if rc:
            raise SystemExit(f"{os.path.basename(cmd[len(SCOPE) + 2])} exited {rc}")


def main():
    a = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    a.add_argument("--clean", action="store_true")
    a.add_argument("--all-builds", action="store_true", help="the whole grid, 18 (k, m_T) groups, and the 3 at m_T = 0")
    a.add_argument("--only", choices=("sims", "store"))
    a.add_argument("--repeat", nargs=2, help=argparse.SUPPRESS)
    a = a.parse_args()
    if a.repeat:
        return run_repeat(*a.repeat)
    if a.clean:
        for d in (RAW, FIXTURE) if a.only != "store" else (BASE_STORE,):
            if os.path.isdir(d):
                print(f"[fixture] delete {d}", flush=True)
                shutil.rmtree(d)
    t0 = time.time()
    if a.only != "store":
        sims()
        print(f"[fixture] simulations: {time.time() - t0:.0f} s", flush=True)
    if a.only != "sims":
        if a.only == "store":
            os.environ["SIMPLICITY_EXPERIMENT_SETTINGS"] = SETTINGS
        t1 = time.time()
        store(a.all_builds)
        print(f"[fixture] store: {time.time() - t1:.0f} s", flush=True)
    print(f"[fixture] done in {time.time() - t0:.0f} s: raw {RAW}, store {STORE}")


if __name__ == "__main__":
    main()
