#!/usr/bin/env python3
# -*- coding: utf-8 -*-
#
# This file is part of SIMPLICITY
# Copyright (C) 2025 Pietro Gerletti
#
# This program is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# ============================================================================
# impact_long_shedders -- EXPERIMENT SETTINGS FILES
# ----------------------------------------------------------------------------
# One JSON file in scripts/experiments_settings/ holds everything a pipeline
# run is launched with. impact_long_shedders_config reads it once, at import,
# from $SIMPLICITY_EXPERIMENT_SETTINGS or DEFAULT_SETTINGS, and every stage
# builds from those values. The pipeline writes the file it ran with, CLI
# overrides applied, into the run's setup_data/ and points the env var there,
# so every stage subprocess and the sanity job read exactly what was recorded.
#
# Imports nothing from the config: the pipeline must be able to set the env
# var before the config loads.
# ============================================================================

import json
import os
import re

SCHEMA = 2
SETTINGS_ENV = "SIMPLICITY_EXPERIMENT_SETTINGS"
REPO_DIR = os.path.normpath(os.path.join(
    os.path.dirname(os.path.abspath(__file__)), os.pardir, os.pardir))
SETTINGS_DIR = os.path.join(REPO_DIR, "scripts", "experiments_settings")
DEFAULT_SETTINGS = os.path.join(SETTINGS_DIR, "impact_long_shedders_N3000_T1095.json")
RUN_SETTINGS_FILENAME = "experiment_settings.json"
CONSENSUS_MODES = ("distribution", "argmax")

# top-level key -> nested keys, None for a scalar. Unknown keys are refused:
# a misspelt key would otherwise leave the value it meant to set at default.
KEYS = {
    "schema": None,
    "description": None,
    "population": ("population_size", "infected_individuals_at_start", "R",
                   "IH_virus_emergence_rate", "final_time"),
    "scenarios": None,
    "cal_1": ("R", "final_time", "min_cycles", "nsr_long"),
    "cal_2": ("nsr_std",),
    "targets": ("osr_std", "osr_long"),
    "seeds": ("cal", "exp"),
    "consensus": None,
    "slurm": ("mem", "mem_cal2", "time"),
}
SCENARIO_KEYS = ("name", "inf_duration_long", "long_shedders_ratio", "R_long",
                 "susceptibility_long")
RANGE_KEYS = ("min", "max", "steps")
# Keys a file may leave out, with the value an absent key means. Files written
# before they existed load unchanged; with_defaults fills them in.
OPTIONAL = {"population": {"R_after_switch": None, "R_switch_threshold": None},
            "cal_1": {"infected_individuals_at_start": None, "nsr_long_groups": {}},
            "slurm": {"qos": None, "orchestrator_cpus": 4, "orchestrator_mem": "8G",
                      "orchestrator_time": "3-00:00:00"}}
# the orchestrator job's resources: the launcher's sbatch, not the run's identity
ORCHESTRATOR_KEYS = ("orchestrator_cpus", "orchestrator_mem", "orchestrator_time")
# Whole sections a file may leave out; every key in them has a default.
OPTIONAL_SECTIONS = {"auto_calibration": {"enabled": False, "max_loops": 3, "steps": 6,
                                          "seeds": 10, "wide_orders": 3.0}}
# Top-level scalars a file may leave out. keep_calibration_data false: each
# calibration phase's simulation output is deleted once its result is written
# (calibration_data.py).
OPTIONAL_TOP = {"keep_calibration_data": False}
AUTO_MIN_SEEDS = 2   # one seed makes a sweep point's yield 0 or 1 (impact_long_shedders_config, the launcher)
AUTO_MIN_STEPS = 5   # an OSR tuning window plus one spacing each side narrows only from 5
SCENARIO_OPTIONAL = {"long_shedder_onset": 0.0, "R_long_after_switch": None,
                     "R_long_switch_threshold": None, "long_shedder_onset_at_switch": False}
_NAME = re.compile(r"^[A-Za-z0-9]+(_[A-Za-z0-9]+)*$")
_MEM = re.compile(r"^[1-9][0-9]*[KMGT]?$")
_QOS = re.compile(r"\S+")
_TIME = re.compile(r"^([0-9]+-)?[0-9]{1,2}(:[0-9]{2}){0,2}$")


class SettingsError(ValueError):
    pass


def _is_num(v):
    return isinstance(v, (int, float)) and not isinstance(v, bool)


def _is_int(v):
    return isinstance(v, int) and not isinstance(v, bool)


def cal1_groups(scenarios):
    """{frozenset of scenario names: group name} of cal_1's groups: long-shedder
    scenarios sharing inf_duration_long and R_long, names joined by '+' in file
    order. The config groups by (tau_3_long, R_long); tau_3_long is
    inf_duration_long less one constant, so the partition is the same."""
    by_pair = {}
    for x in scenarios if isinstance(scenarios, list) else []:
        try:
            if x["long_shedders_ratio"] > 0:
                pair = (round(float(x["inf_duration_long"]), 3), round(float(x["R_long"]), 3))
                by_pair.setdefault(pair, []).append(x["name"])
        except (KeyError, TypeError, ValueError):
            continue
    return {frozenset(n): "+".join(n) for _, n in sorted(by_pair.items())}


def validate(s):
    """Every problem in one pass, as a list of messages; [] when valid."""
    errs = []

    def obj(d, keys, where, optional=()):
        if not isinstance(d, dict):
            errs.append(f"{where}: expected an object")
            return False
        for k in keys:
            if k not in d:
                errs.append(f"{where}: missing '{k}'")
        for k in d:
            if k not in keys and k not in optional:
                errs.append(f"{where}: unknown key '{k}'")
        return all(k in d for k in keys)

    def num(v, where, lo=None, hi=None, integer=False, strict=True):
        if not (_is_int(v) if integer else _is_num(v)):
            errs.append(f"{where}: expected {'an integer' if integer else 'a number'}, got {v!r}")
            return False
        if lo is not None and (v <= lo if strict else v < lo):
            errs.append(f"{where}: must be {'>' if strict else '>='} {lo}, got {v}")
            return False
        if hi is not None and v > hi:
            errs.append(f"{where}: must be <= {hi}, got {v}")
            return False
        return True

    def switch(d, value_key, threshold_key, where):
        value, threshold = d.get(value_key), d.get(threshold_key)
        if (value is None) != (threshold is None):
            errs.append(f"{where}.{threshold_key}: set together with {value_key}, or both null")
        elif value is not None:
            num(value, f"{where}.{value_key}", 0, strict=False)
            num(threshold, f"{where}.{threshold_key}", 1, integer=True, strict=False)

    def nsr_range(r, where):
        if obj(r, RANGE_KEYS, where):
            ok = num(r["min"], f"{where}.min", 0) & num(r["max"], f"{where}.max", 0)
            num(r["steps"], f"{where}.steps", 2, integer=True, strict=False)
            if ok and r["max"] <= r["min"]:
                errs.append(f"{where}: max ({r['max']}) must exceed min ({r['min']})")

    def cal1_group_ranges(groups, scenarios):
        if not isinstance(groups, dict):
            errs.append("cal_1.nsr_long_groups: expected an object {group: range}")
            return
        known = cal1_groups(scenarios)
        seen = {}
        for key, r in groups.items():
            where = f"cal_1.nsr_long_groups '{key}'"
            names = frozenset(str(key).split("+"))
            if names not in known:
                errs.append(f"{where}: not a cal_1 group; the groups are "
                            f"{', '.join(known.values()) or 'none'} (long-shedder "
                            f"scenarios sharing inf_duration_long and R_long, joined by '+')")
            elif names in seen:
                errs.append(f"{where}: the same group as '{seen[names]}'")
            seen.setdefault(names, key)
            nsr_range(r, where)

    if not obj(s, tuple(KEYS), "settings", {**OPTIONAL_SECTIONS, **OPTIONAL_TOP}):
        if not isinstance(s, dict):
            return errs
    if s.get("schema") != SCHEMA:
        errs.append(f"schema: this code reads schema {SCHEMA}, got {s.get('schema')!r}")
    if "description" in s and not isinstance(s["description"], str):
        errs.append("description: expected a string")

    p = s.get("population")
    if obj(p, KEYS["population"], "population", OPTIONAL["population"]):
        if num(p["population_size"], "population.population_size", 1, integer=True, strict=False) \
                and num(p["infected_individuals_at_start"],
                        "population.infected_individuals_at_start", 1, integer=True,
                        strict=False) \
                and p["infected_individuals_at_start"] >= p["population_size"]:
            errs.append("population.infected_individuals_at_start must be below population_size")
        num(p["R"], "population.R", 0)
        num(p["IH_virus_emergence_rate"], "population.IH_virus_emergence_rate", 0)
        num(p["final_time"], "population.final_time", 0, integer=True)
        switch(p, "R_after_switch", "R_switch_threshold", "population")

    sc = s.get("scenarios")
    if not isinstance(sc, list) or not sc:
        errs.append("scenarios: expected a non-empty list")
    else:
        names = []
        for i, x in enumerate(sc):
            where = f"scenarios[{i}]"
            if not obj(x, SCENARIO_KEYS, where, SCENARIO_OPTIONAL):
                continue
            name = x["name"]
            where = f"scenarios[{i}] '{name}'"
            if not isinstance(name, str) or not _NAME.match(name):
                errs.append(f"{where}: name must be letters/digits joined by single "
                            f"underscores (it becomes a directory and part of a group name)")
            names.append(name)
            if not num(x["long_shedders_ratio"], f"{where}.long_shedders_ratio", 0, 1,
                       strict=False):
                continue
            num(x["susceptibility_long"], f"{where}.susceptibility_long", 0)
            onset = x.get("long_shedder_onset", 0.0)
            at_switch = x.get("long_shedder_onset_at_switch", False)
            if not isinstance(at_switch, bool):
                errs.append(f"{where}.long_shedder_onset_at_switch: true or false, got {at_switch!r}")
                at_switch = False
            if x["long_shedders_ratio"] == 0:
                if at_switch:
                    errs.append(f"{where}: long_shedder_onset_at_switch must be false when "
                                f"long_shedders_ratio is 0")
                for k in ("inf_duration_long", "R_long", "R_long_after_switch",
                          "R_long_switch_threshold"):
                    if x.get(k) is not None:
                        errs.append(f"{where}: {k} must be null when long_shedders_ratio is 0")
                if onset != 0:
                    errs.append(f"{where}: long_shedder_onset must be 0 when long_shedders_ratio is 0")
            else:
                num(x["inf_duration_long"], f"{where}.inf_duration_long", 0)
                num(x["R_long"], f"{where}.R_long", 0)
                num(onset, f"{where}.long_shedder_onset", 0, strict=False)
                switch(x, "R_long_after_switch", "R_long_switch_threshold", where)
                if at_switch and onset != 0:
                    errs.append(f"{where}.long_shedder_onset: must be 0 with "
                                f"long_shedder_onset_at_switch (the day is unused)")
                if at_switch and not (isinstance(p, dict) and p.get("R_switch_threshold") is not None):
                    errs.append(f"{where}.long_shedder_onset_at_switch: needs "
                                f"population.R_switch_threshold set")
        dup = sorted({n for n in names if names.count(n) > 1})
        if dup:
            errs.append(f"scenarios: duplicate names {dup}")

    c1 = s.get("cal_1")
    if obj(c1, KEYS["cal_1"], "cal_1", OPTIONAL["cal_1"]):
        num(c1["R"], "cal_1.R", 0)
        i0 = c1.get("infected_individuals_at_start")
        if i0 is not None and num(i0, "cal_1.infected_individuals_at_start", 1,
                                  integer=True, strict=False) \
                and isinstance(p, dict) and _is_int(p.get("population_size")) \
                and i0 >= p["population_size"]:
            errs.append("cal_1.infected_individuals_at_start must be below population.population_size")
        num(c1["final_time"], "cal_1.final_time", 0, integer=True)
        num(c1["min_cycles"], "cal_1.min_cycles", 1, integer=True, strict=False)
        nsr_range(c1["nsr_long"], "cal_1.nsr_long")
        cal1_group_ranges(c1.get("nsr_long_groups", {}), sc)
    c2 = s.get("cal_2")
    if obj(c2, KEYS["cal_2"], "cal_2"):
        nsr_range(c2["nsr_std"], "cal_2.nsr_std")
    t = s.get("targets")
    if obj(t, KEYS["targets"], "targets"):
        num(t["osr_std"], "targets.osr_std", 0)
        num(t["osr_long"], "targets.osr_long", 0)
    sd = s.get("seeds")
    if obj(sd, KEYS["seeds"], "seeds"):
        num(sd["cal"], "seeds.cal", 1, integer=True, strict=False)
        num(sd["exp"], "seeds.exp", 1, integer=True, strict=False)
    if not isinstance(s.get("keep_calibration_data", False), bool):
        errs.append(f"keep_calibration_data: true or false, got {s['keep_calibration_data']!r}")
    if "consensus" in s and s["consensus"] not in CONSENSUS_MODES:
        errs.append(f"consensus: one of {list(CONSENSUS_MODES)}, got {s['consensus']!r}")
    a = s.get("auto_calibration", {})
    if obj(a, (), "auto_calibration", OPTIONAL_SECTIONS["auto_calibration"]):
        if not isinstance(a.get("enabled", False), bool):
            errs.append(f"auto_calibration.enabled: true or false, got {a['enabled']!r}")
        num(a.get("max_loops", 1), "auto_calibration.max_loops", 1, integer=True, strict=False)
        num(a.get("steps", AUTO_MIN_STEPS), "auto_calibration.steps", AUTO_MIN_STEPS,
            integer=True, strict=False)
        num(a.get("seeds", AUTO_MIN_SEEDS), "auto_calibration.seeds", AUTO_MIN_SEEDS,
            integer=True, strict=False)
        num(a.get("wide_orders", 1.0), "auto_calibration.wide_orders", 0)
    sl = s.get("slurm")
    if obj(sl, KEYS["slurm"], "slurm", OPTIONAL["slurm"]):
        if not (isinstance(sl["mem"], str) and _MEM.match(sl["mem"])):
            errs.append(f"slurm.mem: a Slurm size such as '3G', got {sl['mem']!r}")
        if sl["mem_cal2"] is not None and not (isinstance(sl["mem_cal2"], str)
                                               and _MEM.match(sl["mem_cal2"])):
            errs.append(f"slurm.mem_cal2: a Slurm size or null, got {sl['mem_cal2']!r}")
        if sl["time"] is not None and not (isinstance(sl["time"], str)
                                           and _TIME.match(sl["time"])):
            errs.append(f"slurm.time: D-HH:MM:SS or null, got {sl['time']!r}")
        q = sl.get("qos")
        if q is not None and not (isinstance(q, str) and _QOS.fullmatch(q)):
            errs.append(f"slurm.qos: a Slurm QOS name without whitespace, or null, got {q!r}")
        d = OPTIONAL["slurm"]   # the orchestrator job's resources (the launcher)
        num(sl.get("orchestrator_cpus", 1), "slurm.orchestrator_cpus", 1, integer=True, strict=False)
        om = sl.get("orchestrator_mem", d["orchestrator_mem"])
        if not (isinstance(om, str) and _MEM.match(om)):
            errs.append(f"slurm.orchestrator_mem: a Slurm size such as '8G', got {om!r}")
        ot = sl.get("orchestrator_time", d["orchestrator_time"])
        if not (isinstance(ot, str) and _TIME.match(ot)):
            errs.append(f"slurm.orchestrator_time: D-HH:MM:SS, got {ot!r}")
    return errs


# real-valued fields, stored as floats whatever the JSON spelt: a browser
# writes 1.0 as 1, and an int R would name output directories differently
FLOATS = {"population": ("R", "IH_virus_emergence_rate"),
          "cal_1": ("R",), "targets": ("osr_std", "osr_long")}
SCENARIO_FLOATS = ("inf_duration_long", "long_shedders_ratio", "R_long",
                   "susceptibility_long", "long_shedder_onset", "R_long_after_switch")
NULLABLE_FLOATS = {"population": ("R_after_switch",)}


def with_defaults(s):
    """A deep copy of `s` with every OPTIONAL key it leaves out set to its
    default. Leaves anything that is not the expected shape alone."""
    s = json.loads(json.dumps(s))
    if not isinstance(s, dict):
        return s
    if s.get("schema") == SCHEMA:
        for sec in OPTIONAL_SECTIONS:
            s.setdefault(sec, {})
        for k, v in OPTIONAL_TOP.items():
            s.setdefault(k, v)
    for sec, defaults in {**OPTIONAL, **OPTIONAL_SECTIONS}.items():
        if isinstance(s.get(sec), dict):
            for k, v in defaults.items():
                s[sec].setdefault(k, json.loads(json.dumps(v)))
    scenarios = s.get("scenarios")
    for x in scenarios if isinstance(scenarios, list) else []:
        if isinstance(x, dict):
            for k, v in SCENARIO_OPTIONAL.items():
                x.setdefault(k, v)
    return s


def normalize(s):
    """A deep copy of a VALID settings dict, OPTIONAL keys filled in, with
    every real-valued field a float."""
    s = with_defaults(s)
    for sec, keys in FLOATS.items():
        for k in keys:
            s[sec][k] = float(s[sec][k])
    for sec, keys in NULLABLE_FLOATS.items():
        for k in keys:
            if s[sec][k] is not None:
                s[sec][k] = float(s[sec][k])
    for x in s["scenarios"]:
        for k in SCENARIO_FLOATS:
            if x[k] is not None:
                x[k] = float(x[k])
    for r in (s["cal_1"]["nsr_long"], s["cal_2"]["nsr_std"],
              *s["cal_1"]["nsr_long_groups"].values()):
        r["min"], r["max"] = float(r["min"]), float(r["max"])
    s["auto_calibration"]["wide_orders"] = float(s["auto_calibration"]["wide_orders"])
    return s


def check(s, source="settings"):
    errs = validate(s)
    if errs:
        raise SettingsError(f"{source}: {len(errs)} problem(s)\n  " + "\n  ".join(errs))
    return normalize(s)


def load(path):
    with open(path) as fh:
        try:
            s = json.load(fh)
        except json.JSONDecodeError as exc:
            raise SettingsError(f"{path}: not valid JSON ({exc})") from None
    return check(s, path)


def dumps(s):
    return json.dumps(s, indent=2) + "\n"


def write(s, path):
    s = check(s, path)
    tmp = path + ".tmp"
    with open(tmp, "w") as fh:
        fh.write(dumps(s))
    os.replace(tmp, path)
    return path


def settings_path():
    """The settings file this process runs with."""
    return os.path.abspath(os.environ.get(SETTINGS_ENV) or DEFAULT_SETTINGS)


def activate(path):
    """Point this process and its children at `path`. Must run before
    impact_long_shedders_config is first imported."""
    path = os.path.abspath(path)
    load(path)
    os.environ[SETTINGS_ENV] = path
    return path


def activate_from_argv(argv):
    """`--settings PATH` / `--settings=PATH` from a script's argv, before its
    argparse runs: the config reads the env var when it is imported."""
    for i, a in enumerate(argv):
        if a == "--settings" and i + 1 < len(argv):
            return activate(argv[i + 1])
        if a.startswith("--settings="):
            return activate(a.split("=", 1)[1])
    return None


def reservoir(population_size):
    """Individuals a simulation of this size allocates (simplicity/population.py)."""
    from simplicity.population import RESERVOIR_PER_CAPITA
    return RESERVOIR_PER_CAPITA * population_size


# The smoke test (GLOSSARY.md): the same file, sizes shrunk. Values and their
# reasons in CHANGELOG 2.6.26.
SMOKE = {"population_size": 1000, "final_time": 365, "cal1_final_time": 365,
         "cal1_infected": 50, "steps": 4, "seeds": 2, "auto_steps": AUTO_MIN_STEPS,
         "auto_seeds": AUTO_MIN_SEEDS, "time": "00:30:00", "orchestrator_time": "02:00:00"}


def smoke(s):
    """A valid settings dict shrunk for the smoke test: population, windows,
    sweep points, seeds, one range-finder loop, short walltimes. Scenarios,
    groups, R switch and onset, targets, consensus, qos and memory are kept;
    switch thresholds scale with the population."""
    s = normalize(s)
    p, k = s["population"], SMOKE["population_size"] / s["population"]["population_size"]
    scale = lambda n: None if n is None else max(1, int(round(n * min(k, 1))))
    p["population_size"] = min(p["population_size"], SMOKE["population_size"])
    p["infected_individuals_at_start"] = min(p["infected_individuals_at_start"],
                                             p["population_size"] // 10)
    p["final_time"] = min(p["final_time"], SMOKE["final_time"])
    p["R_switch_threshold"] = scale(p["R_switch_threshold"])
    for x in s["scenarios"]:
        x["R_long_switch_threshold"] = scale(x["R_long_switch_threshold"])
    c1 = s["cal_1"]
    c1.update(final_time=min(c1["final_time"], SMOKE["cal1_final_time"]), min_cycles=1,
              infected_individuals_at_start=min(c1["infected_individuals_at_start"]
                                                or p["infected_individuals_at_start"],
                                                SMOKE["cal1_infected"]))
    for r in (c1["nsr_long"], s["cal_2"]["nsr_std"], *c1["nsr_long_groups"].values()):
        r["steps"] = min(r["steps"], SMOKE["steps"])
    s["seeds"] = {"cal": SMOKE["seeds"], "exp": SMOKE["seeds"]}
    s["auto_calibration"].update(max_loops=1, steps=SMOKE["auto_steps"], seeds=SMOKE["auto_seeds"])
    s["slurm"].update(time=SMOKE["time"], orchestrator_time=SMOKE["orchestrator_time"])
    return check(s, "smoke settings")
