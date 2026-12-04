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
# impact_long_shedders -- PIPELINE CONFIG
# ----------------------------------------------------------------------------
# The single place that knows HOW TO BUILD the parameter settings for every
# stage. impact_long_shedders_cal_1.py / _cal_2.py / _exp.py only RUN things:
# parse CLI args, call a build_*_settings() function below to get a
# ready-to-submit settings callable, dispatch it via run_experiment_script,
# and handle stage-specific I/O. They never construct parameter dicts
# themselves -- if a parameter dict changes, this is the only file to touch.
# The VALUES -- population, scenarios, windows, NSR ranges -- come from the
# run's settings file (experiment_settings.py, scripts/experiments_settings/),
# loaded once at import. The reasoning behind the default file's values stays
# in the comments below.
#
# Each cohort is calibrated ALONE and they are then let loose together.
# NSR_long comes from a 100% long-shedder population, the standard NSR from a
# 0% long-shedder population, and the experiment phase applies both unchanged.
# The population-level clock is an OUTPUT -- free to rise above
# target_osr_std -- rather than a constraint, and the two calibrations are
# independent: stage 2 does not read stage 1.
#
# Until v2.4.90 a second, "bound" pipeline calibrated the standard NSR IN
# CONTEXT instead, per scenario inside the mixed population, so the standard
# rate was pushed down however far it took to hold the population clock at
# target. Run #7 drove HIV_high to 9.3e-7, 150x below its own control and
# below the swept floor. That result is the argument for the design kept
# here; the code that produced it is gone.
#
# Measurement code is deliberately NOT duplicated: stage 1 reuses
# long_nsr_calibration_plot.plot_and_fit_long_nsr_calibration and therefore
# evolutionary_rate.extract_ih_regression_data. Parameter construction lives
# here, in the config.
# ============================================================================

import argparse
import os
import re
import sys
from datetime import datetime

import numpy as np
import pandas as pd

import simplicity.dir_manager as dm
import simplicity.settings_manager as sm

import experiment_settings as es

SETTINGS_PATH = es.settings_path()
SETTINGS = es.load(SETTINGS_PATH)
# slurm.qos reaches every sbatch through SIMPLICITY_SLURM_QOS (dir_manager.slurm_qos_args);
# a value already in the environment wins
if SETTINGS["slurm"]["qos"] and not os.environ.get("SIMPLICITY_SLURM_QOS"):
    os.environ["SIMPLICITY_SLURM_QOS"] = SETTINGS["slurm"]["qos"]

# =============================================================================
# SHARED MATH -- tau_3_long derivation (R_long is a plain SCENARIOS value,
# nothing to derive)
# =============================================================================
def phase_offset(sp):
    """Sum of the non-long-shedding infection phases (tau_1+tau_2+tau_4)."""
    return sp["tau_1"] + sp["tau_2"] + sp["tau_4"]


def derive_tau_3_long(scenario, sp):
    """Corrected long-shedding duration: inf_duration_long - phase_offset(sp)
    for a long-shedder scenario, or sp's own tau_3_long default for control."""
    if scenario["long_shedders_ratio"] == 0.0:
        return float(sp["tau_3_long"])
    return float(scenario["inf_duration_long"]) - phase_offset(sp)


# =============================================================================
# THE CHOSEN CONFIGURATION -- calibrated grid cell #118 (the default file)
# =============================================================================
# Stated once, in the settings file, and read by both CAL1_ISOLATED_FIXED_PARAMS
# and USER_FIXED_PARAMS. Until v2.4.112 each spelled its own population and
# starting infected, which is how the grid came to override all three dicts by name
# (tests/cellconfig/sitecustomize.py:45) instead of changing one number.
#
# Measured over 50 simulations of cell #118 (N=3000, I0=90, R=1.05):
#
#   phi=1 at a median of day 284      window 817 d      48/50 reach 1095 d
#   0 saturated      0 that never reach phi=1      NSR_std 113.1e-6
#
# Why this cell and not its neighbours: it is the only candidate with no
# artefact of either kind. N=3000 I0=150 has 2 runs that exhaust their
# susceptibles; N=5000 I0=250 has 9 truncated by the individual reservoir,
# which was then a fixed pool of 100000 and so bound at phi=18.8 there against
# phi=32.0 here. This cell used about 12 of its 32. The reservoir is now
# RESERVOIR_PER_CAPITA x N (simplicity/population.py), 300000 here.
POPULATION_SIZE = SETTINGS["population"]["population_size"]
INFECTED_AT_START = SETTINGS["population"]["infected_individuals_at_start"]
# cal_1 may set its own number of starting infected; null keeps the population's
CAL1_INFECTED_AT_START = (SETTINGS["cal_1"]["infected_individuals_at_start"]
                          or INFECTED_AT_START)
R_STANDARD = SETTINGS["population"]["R"]


# =============================================================================
# SCENARIOS
# =============================================================================
# edge_case is back. It was dropped in v2.4.24 for raw-Hamming saturation at
# "~0.34 substitutions/site", but that figure dates from before the intra-host
# measurement was corrected, when the calibration was returning NSR_long ~0.116
# -- about 100x too high. At the rate the corrected pipeline actually
# calibrates (~1.1e-3), a 350-day infection accumulates 0.0020 subs/site, some
# 50x below the saturation threshold. Its 0.1% prevalence puts 3 carriers
# in the initial 3000, which is the point: what does a handful of
# super-long shedders do to an outbreak?
SCENARIOS = SETTINGS["scenarios"]

TAU_ROUND = 3  # decimals for tau_3_long dict-key / group matching

# distribution first: it is the default and the mode the paper uses. argmax
# stays available for code-level investigations.
#
# Declared here, above every builder, because ALL THREE stages write it into
# fixed_params. They did not always: until v2.4.93 only the experiment phase
# set it and the two calibration stages inherited whatever
# standard_values.json happened to say. That file is machine-local and
# gitignored, and read_standard_parameters_values merges it OVER the code
# defaults, so flipping the default in simplicity/ does not reach a machine
# that already has the file. Stating it here is what makes a calibration's
# consensus mode a property of the pipeline instead of the host.
CONSENSUS_MODES = es.CONSENSUS_MODES
DEFAULT_CONSENSUS = "distribution"

# ONE experiment per run (stage 8e). Every phase is a set of named GROUPS
# inside impact_long_shedders_#N; there is no longer an experiment per
# calibration stage or per scenario.
# SIMPLICITY_SMOKE=1, the smoke test (GLOSSARY.md): every name carries test.
SMOKE_PREFIX = "test_smoke_"
EXP_NAME = (SMOKE_PREFIX if os.environ.get("SIMPLICITY_SMOKE") == "1" else "") + "impact_long_shedders"
TABLE_FILENAME = "nsr_calibration_table.csv"


# Every path a run writes is derived from EXP_NAME at call time, by the helpers
# at the bottom of this module -- never spelled out. A run used to leave three
# top-level directories in Data/ (the experiment, setup_data, the sanity grid),
# two of them holding a single file, so a 36-cell grid left 108. They are now
# nested under the run's own directory, and because nothing spells a path
# itself, a driver that rebinds EXP_NAME moves all of them together: that is
# how tests/run_calibrated_grid.sh gets its own ils_grid_#N namespace instead
# of borrowing numbers from the runs.

# ---------------------------------------------------------------------------
# GROUP NAMES -- the identity of a phase's slice of the experiment
# ---------------------------------------------------------------------------
# The group name IS the identity, in five places at once: the `groups` list in
# settings.json, the path in repeats.json, the state directory, 04_Output/
# <group>/, and the fit-results filename. So it must be unique across the
# WHOLE experiment now that phases share one, and it must be FLAT -- no "/" --
# because the same string is both a directory component and part of a
# filename.
#
# The prefix is what keeps a calibration cohort and an experiment-phase
# scenario of the same name apart: "SOT" is a cal_1 cohort AND a scenario, and
# before the prefixes they would have collided into one group mixing a sweep
# with a single run.
CAL2_GROUP_NAME = 'standard_only'

CALIB_LONG_PREFIX = "calib_long__"
CALIB_STD_PREFIX = "calib_std__"
EXP_PREFIX = "exp__"


def calib_long_group(cohort):
    """cal_1's group for one (tau_3_long, R_long) cohort."""
    return f"{CALIB_LONG_PREFIX}{cohort}"


def calib_std_group():
    """cal_2's single standard-only group."""
    return f"{CALIB_STD_PREFIX}{CAL2_GROUP_NAME}"


def exp_group(scenario_name):
    """The experiment phase's group for one scenario."""
    return f"{EXP_PREFIX}{scenario_name}"


def scenario_experiment(exp_name, stamp):
    """The ONE experiment a run writes. Since 8e there is no experiment per
    scenario: a scenario is a GROUP inside this."""
    return f"{exp_name}_#{stamp}"


def scenario_output_dirs(exp_name, scenario, stamp):
    """Every simulation output directory of ONE scenario, and nothing else.

    THE call every figure and sanity plot makes. Before 8e each scenario was
    its own experiment, so "<exp_name>_<scenario>_#N" named it and an
    unscoped listing could not reach another scenario. Now all five
    scenarios, both calibration sweeps and every one of their grid points
    live in one experiment, and an unscoped listing returns the lot -- a
    panel would plot a calibration sweep as if it were its scenario. That is
    the exact shape CLAUDE.md records as having bitten the figures twice.

    Returns [] when the scenario has no group here, which is what the callers
    already handle; resolve_scenarios is what warns about it.
    """
    experiment = scenario_experiment(exp_name, stamp)
    group = exp_group(scenario)
    try:
        sods = dm.get_simulation_output_dirs(experiment, group=group)
    except Exception:                                           # noqa: BLE001
        return []                      # no such experiment, or no such group
    # The group is a path component of everything it scopes. If that stops
    # holding, this series is reading another group's rows under this
    # scenario's label -- loudly, rather than as a plausible-looking panel.
    stray = [sod for sod in sods if group not in sod.split(os.sep)]
    if stray:
        raise RuntimeError(
            f"{experiment}: group {group!r} returned directories that are not "
            f"in it: {stray[:3]}. A panel labelled {scenario!r} would be "
            f"plotting another group's simulations.")
    return sods


def scenario_label(exp_name, scenario, stamp):
    """What to call this series in a message: experiment AND group, because
    the experiment name alone no longer identifies the scenario."""
    return f"{scenario_experiment(exp_name, stamp)}/{exp_group(scenario)}"


def phase_of(group):
    """Which phase a group belongs to, or None. The inverse of the three
    helpers above, for readers that are handed a bare group name."""
    for phase, prefix in (("calib_long", CALIB_LONG_PREFIX),
                          ("calib_std", CALIB_STD_PREFIX),
                          ("exp", EXP_PREFIX)):
        if group.startswith(prefix):
            return phase
    return None


def groups_of_phase(groups, phase):
    """Every group of `groups` belonging to `phase`, order preserved."""
    return [g for g in groups if phase_of(g) == phase]


def derive_scenario_params(scenario, sp):
    """Frozen long-side parameters for one production scenario. Mirrors the
    bound pipeline's version -- same tau derivation, same directly-specified
    R_long, same diagnosis-only sequencing (sequence_long_shedders False)."""
    name = scenario["name"]
    ratio = scenario["long_shedders_ratio"]
    tau_3_long = derive_tau_3_long(scenario, sp)
    is_long = ratio > 0.0

    r_long_2 = scenario.get("R_long_after_switch") if is_long else None
    r_long_sw = scenario.get("R_long_switch_threshold") if is_long else None
    return {
        "scenario_name": name,
        "long_shedders_ratio": float(ratio),
        "susceptibility_long": float(scenario["susceptibility_long"]),
        "tau_3_long": tau_3_long,
        "R_long": float(scenario["R_long"]) if is_long else 0.0,
        "R_long_after_switch": None if r_long_2 is None else float(r_long_2),
        "R_long_switch_threshold": None if r_long_sw is None else int(r_long_sw),
        "long_shedder_onset": float(scenario.get("long_shedder_onset") or 0.0) if is_long else 0.0,
        "long_shedder_onset_at_switch": bool(scenario.get("long_shedder_onset_at_switch"))
                                        if is_long else False,
        "sequence_long_shedders": False,
        "is_long": is_long,
    }


def unique_long_tau_r_long_pairs(sp, scenarios=None):
    """Sorted unique (tau_3_long, R_long) pairs across long-shedder scenarios.
    HIV_low/HIV_high share one; SOT and edge_case each add their own, so
    stage 1 fits three groups here against the bound pipeline's two."""
    pairs = {
        (round(derive_tau_3_long(s, sp), TAU_ROUND),
         round(float(s["R_long"]), TAU_ROUND))
        for s in (SCENARIOS if scenarios is None else scenarios)
        if s["long_shedders_ratio"] > 0.0
    }
    return sorted(pairs)


def group_name_for_pair(pair, sp, scenarios=None):
    """The name of the cal_1 group covering one (tau_3_long, R_long) pair,
    over THIS pipeline's SCENARIOS -- which include edge_case.

    Recorded on the group at definition. long_nsr_calibration_plot used to map a
    pair back to a name against the BOUND pipeline's scenario list by default,
    so edge_case fell through to a raw 'tau=350.23,R_long=1.1' fallback in
    unbound run #1 -- and that string landed in the fit-results filename.
    """
    names = [s["name"] for s in (SCENARIOS if scenarios is None else scenarios)
             if s["long_shedders_ratio"] > 0.0
             and (round(derive_tau_3_long(s, sp), TAU_ROUND),
                  round(float(s["R_long"]), TAU_ROUND)) == pair]
    return "+".join(names) if names else f'tau_{pair[0]}_Rl_{pair[1]}'


def lookup_long_nsr(long_nsr_by_group, tau_3_long, r_long):
    """Exact (rounded) match on (tau_3_long, R_long). Raises on miss rather
    than guessing."""
    key = (round(float(tau_3_long), TAU_ROUND), round(float(r_long), TAU_ROUND))
    if key not in long_nsr_by_group:
        raise KeyError(
            f"No calibrated long NSR for (tau_3_long, R_long)={key}. "
            f"Available: {sorted(long_nsr_by_group)}.")
    return long_nsr_by_group[key]


# =============================================================================
# STAGE 1 (cal_1) -- isolated long-shedder NSR calibration
# ----------------------------------------------------------------------------
# A 100% long-shedder population, used ONLY to calibrate the long-shedder NSR
# in isolation -- deliberately different from USER_FIXED_PARAMS (Stage 2/3's
# mixed production population), not a duplicate of it.
# =============================================================================
CAL1_ISOLATED_FIXED_PARAMS = {
    "long_shedders_ratio": 1.0,
    "R": SETTINGS["cal_1"]["R"],
    # The configuration grid (#101-#136) overrode population_size and
    # infected_individuals_at_start in THIS dict as well as in
    # USER_FIXED_PARAMS -- cellconfig/sitecustomize.py:45 names all three. So
    # the rates frozen for cell #118 were calibrated at 3000/90, and the two
    # dicts have to move together or cal_1 fits a different population than
    # the one the grid measured. cal_1.infected_individuals_at_start can now
    # set cal_1's number of starting infected apart; left null it is the
    # population's.
    "population_size": POPULATION_SIZE,
    "infected_individuals_at_start": CAL1_INFECTED_AT_START,
    "sequence_long_shedders": True,
    "final_time": SETTINGS["cal_1"]["final_time"],
    # R_long absent: build_cal1_settings sets it per (tau_3_long, R_long)
    # pair straight from SCENARIOS.
}


# -----------------------------------------------------------------------------
# The simulated window is PER GROUP, not global.
# -----------------------------------------------------------------------------
# The window is PER GROUP, not global. A group needs room for a few complete
# infection cycles, and infection duration ranges from 63 days (SOT) to 365
# (edge_case). SOT and HIV fit several cycles into the standard 365-day window;
# edge_case does not fit even one, and its census only fires on RECOVERED long
# shedders, so a 365-day window would starve the min_seq gate -- HPC test #1 in
# BACKLOG found exactly that and confirmed it clears at 3 years. The rule below
# gives 365 to SOT and HIV and 3x365 to edge_case, without hardcoding a
# scenario name: any new duration gets a window that fits it.
CAL1_FINAL_TIME = SETTINGS["cal_1"]["final_time"]
CAL1_MIN_CYCLES = SETTINGS["cal_1"]["min_cycles"]


def cal1_final_time(tau_3_long, sp, base=None, cycles=None):
    """Simulated window for one cal_1 group: the standard one, unless the
    group's own infection duration needs more to complete
    CAL1_MIN_CYCLES cycles."""
    base = CAL1_FINAL_TIME if base is None else base
    cycles = CAL1_MIN_CYCLES if cycles is None else cycles
    needed = cycles * (tau_3_long + phase_offset(sp))
    return int(max(base, np.ceil(needed / base) * base))


def initial_window(current, orders):
    """`orders` orders of magnitude, geometrically centred on `current`: loop 1
    of auto calibration (nsr_range_finder), from a group's settings range."""
    c = np.sqrt(current[0] * current[1])
    h = 10 ** (orders / 2)
    return (c / h, c * h)


def cal1_group_labels(sp, scenarios=None):
    """{group name: (tau_3_long, R_long)} of cal_1's groups, e.g. 'HIV_low+HIV_high'."""
    return {group_name_for_pair(p, sp, scenarios): p
            for p in unique_long_tau_r_long_pairs(sp, scenarios)}


def cal1_ranges(sp, default=None, groups=None):
    """{(tau_3_long, R_long): NSR_long range}: each group's cal_1.nsr_long_groups
    entry, matched by the scenario names it joins, else cal_1.nsr_long. An entry
    that names no group raises."""
    default = NSR_RANGES["cal_long"] if default is None else default
    groups = CAL1_GROUP_RANGES if groups is None else groups
    by_names = {frozenset(k.split("+")): r for k, r in groups.items()}
    labels = cal1_group_labels(sp)
    stale = set(by_names) - {frozenset(l.split("+")) for l in labels}
    if stale:
        raise ValueError(f"cal_1.nsr_long_groups names no cal_1 group: "
                         f"{sorted('+'.join(sorted(n)) for n in stale)}; the groups are "
                         f"{sorted(labels)}")
    return {p: dict(by_names.get(frozenset(l.split("+")), default))
            for l, p in labels.items()}


def build_cal1_settings(seeds, ranges, R=None, ih_virus_emergence_rate=None,
                        consensus=DEFAULT_CONSENSUS):
    """One group per (tau_3_long, R_long) pair in a 100% long-shedder
    population, each with its own simulated window (see cal1_final_time).
    `ranges` is one NSR_long range for every group, or {pair: range} with one
    per group (cal1_ranges): each group is fitted alone, so each sweeps its
    own. The consensus mode is stated, not inherited: it must match the one
    the experiment phase runs, or the rates calibrated here do not transfer."""
    sp = sm.read_standard_parameters_values()
    fixed_params = CAL1_ISOLATED_FIXED_PARAMS.copy()
    fixed_params["final_time"] = CAL1_FINAL_TIME
    fixed_params["consensus"] = consensus
    if R is not None:
        fixed_params["R"] = R
    fixed_params["IH_virus_emergence_rate"] = (
        USER_FIXED_PARAMS['IH_virus_emergence_rate']
        if ih_virus_emergence_rate is None else ih_virus_emergence_rate)

    def make_settings():
        # read at dispatch, not at construction: --slurm-time reaches the env
        # through set_slurm_resource_env and must reach the guard with it
        fp = dict(fixed_params, max_runtime=dm.graceful_max_runtime())
        per_group = 'min' not in ranges
        pairs = unique_long_tau_r_long_pairs(sp)
        missing = [p for p in pairs if per_group and p not in ranges]
        if missing:
            raise KeyError(f"no NSR_long range for cal_1 group(s) {missing}")
        grid = lambda r: np.geomspace(r['min'], r['max'], r['steps']).tolist()
        scenario_groups = [
            {
                'name': calib_long_group(group_name_for_pair((tau, r_long), sp)),
                'nucleotide_substitution_rate_long':
                    grid(ranges[(tau, r_long)] if per_group else ranges),
                'tau_3_long': tau,
                'R_long': r_long,
                # per-group scalar: generate_experiment_settings applies group
                # overrides after fixed_params, so this wins for this group only
                'final_time': cal1_final_time(tau, sp),
            }
            for tau, r_long in pairs
        ]
        return ({'_scenario_groups': scenario_groups}, fp, seeds)

    return make_settings


# =============================================================================
# STAGE 2 -- standard individuals alone
# =============================================================================
# A 0%-long-shedder population at production settings: the same context every
# scenario runs in, minus the long side. One sweep, one calibrated standard
# NSR, shared by every scenario -- there is nothing scenario-specific left to
# fit once calibration stops compensating for the long side.
#
# Same window as production (CAL2_FINAL_TIME, below). The standard rate still
# defines "the rate at which standard individuals mutate", measured in a clean
# population, and the population clock is still deliberately an OUTPUT -- free
# to rise once long shedders are present. What the matched window removes is
# the part of the discrepancy that was never about long shedders: a global
# root-to-tip slope measured over 0-730 d is not the same quantity as one
# measured over 0-1095 d, so the old mismatch made control differ from target
# for a reason nothing in the model cared about. Control's production clock is
# still worth watching -- it is the reference every elevation is measured
# against.
#
# There is no sequencing_rate to set: a run writes the COMPLETE diagnosed
# record, which is what the old rate 1.0 produced and what both calibration
# stages always asked for (simplicity/sequencing.py). Any lower ratio is a
# post-hoc subsample via reconstruct_sequencing_data. The CAL2_SEQUENCING_RATE
# constant both configs carried was dead by then and is not folded in.
# Fixed experiment overrides shared by cal_2 and exp (mirrors the population
# context of the impact experiment). Single source of truth -- previously
# duplicated verbatim in both scripts.
# The standard R switch holds for cal_2 and every scenario, control included.
# Stated only when set, so a run without it builds exactly what it did before.
R_SWITCH_KEYS = ("R_after_switch", "R_switch_threshold")
USER_FIXED_PARAMS = {
    "population_size": POPULATION_SIZE,
    "infected_individuals_at_start": INFECTED_AT_START,
    "R": R_STANDARD,
    "final_time": SETTINGS["population"]["final_time"],
    "IH_virus_emergence_rate": SETTINGS["population"]["IH_virus_emergence_rate"],
    **{k: SETTINGS["population"][k] for k in R_SWITCH_KEYS
       if SETTINGS["population"][k] is not None},
}

# cal_2 calibrates over the SAME window the experiment phase runs on, by
# construction rather than by a literal that has to be kept in step.
#
# It was 365, then 730. Run #3 measured what the mismatch costs: control --
# long_shedders_ratio 0.0, the composition cal_2 calibrates in -- realizes
# 0.00107 over 1095 d against the 0.0013 it was calibrated to at 730 d, and
# 0.00114 when its own record is cut back to 730. The global root-to-tip clock
# is a property of the window, so the only window that cannot disagree with
# production is production's own (tests/test_global_clock_window.py).
#
# This does NOT close the whole gap -- about 12 of those 18 points are the
# calibration curve reading high where it is inverted, which is a separate
# finding in BACKLOG. It removes the part that is ours to remove.
CAL2_FINAL_TIME = USER_FIXED_PARAMS["final_time"]

# Shared color palette for the calibration-fit plots (long-NSR per tau group,
# standard-NSR per scenario), keyed by scenario name so both plots look
# consistent with each other.
DEFAULT_COLORS = ["#1f77b4", "#ff7f0e", "#2ca02c", "#d62728", "#9467bd", "#8c564b"]


def build_cal2_settings(seeds, ranges, R=None, ih_virus_emergence_rate=None,
                        consensus=DEFAULT_CONSENSUS):
    """Single standard-only sweep: long_shedders_ratio 0, standard NSR swept.
    Same consensus rule as cal_1 -- stated, not inherited."""
    fixed_params = USER_FIXED_PARAMS.copy()
    fixed_params.update({
        "long_shedders_ratio": 0.0,
        "sequence_long_shedders": False,
        "final_time": CAL2_FINAL_TIME,
        "consensus": consensus,
    })
    if R is not None:
        fixed_params["R"] = R
    if ih_virus_emergence_rate is not None:
        fixed_params["IH_virus_emergence_rate"] = ih_virus_emergence_rate

    def make_settings():
        fp = dict(fixed_params, max_runtime=dm.graceful_max_runtime())
        nsr_values = np.geomspace(ranges['min'], ranges['max'], ranges['steps']).tolist()
        # Named, so the group on disk and the 'standard_only' the fit used to
        # hardcode are the same string by construction rather than by habit.
        varying_params = {'_scenario_groups': [
            {'name': calib_std_group(),
             'nucleotide_substitution_rate': nsr_values}]}
        return (varying_params, fp, seeds)

    return make_settings


# =============================================================================
# STAGE 3 -- the experiment phase
# =============================================================================
# The suffix keeps the two modes from colliding in Data/ at the same
# --stamp. The DEFAULT mode owns the bare experiment name, so this flipped
# with the default in v2.4.92: distribution is now "", argmax "_amx". Runs
# made before that carry the old convention -- a bare name is argmax and a
# "_dist" name is distribution -- so a directory's name alone does not say
# which mode produced it across that boundary. Check the run's own
# simulation parameters, which record `consensus` either way.
CONSENSUS_SUFFIX = {"distribution": "", "argmax": "_amx"}


# Outputs a calibration run does not need. cal_1's fit and cal_2's fit both
# read only final_time.csv and sequencing_data_regression.csv, and cal_1's plot
# and the sanity regressions additionally go through
# evolutionary_rate.extract_ih_regression_data, which reads individuals_data.csv
# and phylogenetic_data.csv. Nothing in either path opens the other three.
#
# lineage_frequency.csv alone reached 100.6 GB on the calibrated grid -- a
# single simulation of the top NSR_long sweep point weighed 1.1 GB, and that
# point exists only to bracket the fit from above.
CALIBRATION_SKIPPED_OUTPUTS = ("lineage_frequency", "simulation_trajectory",
                               "sequencing_data")


# The experiment phase writes what the figures read and nothing else:
# lineage_frequency for figure 2's muller plots, simulation_trajectory for
# figure 3's per-simulation phi window. sequencing_data has no reader at all
# -- sequencing_data_regression.csv carries the columns the fits use, and
# since it now also carries individual_index a host-level subsample needs
# nothing else.
EXPERIMENT_SKIPPED_OUTPUTS = ("sequencing_data",)


def set_experiment_output_env():
    """Tell the experiment-phase simulations which outputs to leave unwritten.

    Every stage declares: dir_manager.skipped_outputs() raises when nothing
    has, so a stage that forgets stops at once instead of writing the 100.6 GB
    of lineage_frequency the calibrated grid once produced.
    """
    dm.declare_outputs(EXPERIMENT_SKIPPED_OUTPUTS)


def set_calibration_output_env():
    """Tell the calibration simulations which outputs to leave unwritten.

    An env var rather than a parameter because parameter_specs.json and
    standard_values.json are machine-local and gitignored, so a new parameter
    would not travel with the code. simplicity.runners.slurm forwards the whole
    environment through sbatch, so this reaches every task.
    """
    dm.declare_outputs(CALIBRATION_SKIPPED_OUTPUTS)


def exp_name(consensus):
    """Experiment-phase name prefix for one consensus mode."""
    if consensus not in CONSENSUS_MODES:
        raise ValueError(f"consensus must be one of {CONSENSUS_MODES}, got {consensus!r}")
    return EXP_NAME + CONSENSUS_SUFFIX[consensus]


def consensus_of(name):
    """Inverse of exp_name(). The sanity plot is handed a name rather than a
    mode and still has to write where the rest of the run expects it."""
    for mode in CONSENSUS_MODES:
        if name == exp_name(mode):
            return mode
    raise ValueError(f"not an experiment name for any consensus mode: {name!r}")


# =============================================================================
# STAMPS -- what follows _# in an experiment's name (GLOSSARY.md: stamp)
# =============================================================================
# The minute the launcher started the experiment, so no number is ever picked
# or tracked by hand. Experiments made before carry their number (#2, #3),
# which is still a valid stamp: a stamp is any letters, digits and dashes.
STAMP_FORMAT = "%Y%m%d-%H%M"
LATEST = "latest"
_STAMP = re.compile(r"^[A-Za-z0-9]+(-[A-Za-z0-9]+)*$")


def new_stamp():
    return datetime.now().strftime(STAMP_FORMAT)


def check_stamp(stamp):
    """argparse type for an explicit stamp: it becomes part of directory and
    file names, so nothing that could nest or split one."""
    stamp = str(stamp)
    if stamp == LATEST:
        raise ValueError(f"{LATEST!r} names whichever experiment is newest; a "
                         f"writer needs the stamp itself")
    if not _STAMP.match(stamp):
        raise ValueError(f"not a stamp: {stamp!r} (letters, digits and dashes, "
                         f"e.g. {new_stamp()})")
    return stamp


def stamps_on_disk(name=EXP_NAME):
    """Every stamp with a `<name>_#<stamp>` experiment in Data/, oldest first
    by when it was started (experiment_state.json), else by directory time."""
    prefix = f"{name}_#"
    data = dm.get_data_dir()
    found = []
    for d in os.listdir(data) if os.path.isdir(data) else []:
        stamp = d[len(prefix):]
        if not d.startswith(prefix) or not _STAMP.match(stamp):
            continue
        state = dm.read_experiment_state(d) or {}
        when = state.get("started") or datetime.fromtimestamp(
            os.path.getmtime(os.path.join(data, d))).isoformat(timespec="seconds")
        found.append((when, stamp))
    return [stamp for _, stamp in sorted(found)]


def resolve_stamp(stamp, name=EXP_NAME):
    """A reader's --stamp: an explicit stamp, or 'latest' for the most
    recently started `<name>_#<stamp>` experiment. Says which one it picked: a
    figure read from the wrong experiment looks like any other figure."""
    if str(stamp) != LATEST:
        return check_stamp(stamp)
    on_disk = stamps_on_disk(name)
    if not on_disk:
        raise SystemExit(f"--stamp latest: no {name}_#<stamp> experiment in "
                         f"{dm.get_data_dir()}")
    print(f"[stamp] latest = {name}_#{on_disk[-1]}", file=sys.stderr)
    return on_disk[-1]


def run_exp_name(stamp, consensus=DEFAULT_CONSENSUS):
    """The one experiment a run writes. Everything else nests inside it."""
    return f"{exp_name(consensus)}_#{stamp}"


def run_dir(stamp, consensus=DEFAULT_CONSENSUS):
    # dm.get_data_dir(), not a literal "Data": a test can redirect it, and
    # NOT dm.get_experiment_dir(), which raises on a directory not yet made --
    # the pipeline names this one before creating it.
    return os.path.join(dm.get_data_dir(), run_exp_name(stamp, consensus))


def setup_dir(stamp, consensus=DEFAULT_CONSENSUS):
    """Holds the frozen table: an input to the next phase rather than
    simulation output, which is why it is its own directory and not a group."""
    return os.path.join(run_dir(stamp, consensus), "setup_data")


def table_path(stamp, consensus=DEFAULT_CONSENSUS):
    return os.path.join(setup_dir(stamp, consensus), TABLE_FILENAME)


def sanity_dir_name(stamp, consensus=DEFAULT_CONSENSUS):
    """What dir_manager is given as an experiment name for the sanity grid.
    It joins this onto Data/, so a nested name resolves on its own."""
    return os.path.join(run_exp_name(stamp, consensus), "sanity")


def sanity_plot_stem(stamp, consensus=DEFAULT_CONSENSUS):
    """Filename stem, deliberately NOT the directory name: the directory
    nests, a filename cannot hold a separator. Keeping one string for both is
    what forced the sanity grid to be a top-level directory."""
    return f"{exp_name(consensus)}_sanity_#{stamp}"


def sanity_plot_path(stamp, consensus=DEFAULT_CONSENSUS):
    """The sanity figure, spelled once. It used to be spelled three times --
    here, in plot_sot_sanity_regressions and in the pipeline's artifact list
    -- each free to drift from the others."""
    # dm.get_experiment_plots_dir() would makedirs, turning this query into a
    # write against a sealed experiment.
    return os.path.join(
        dm.get_data_dir(), sanity_dir_name(stamp, consensus), "05_Plots",
        f"{sanity_plot_stem(stamp, consensus)}"
        "_all_scenarios_global_vs_intrahost.png")


def calibration_dir(stamp):
    """Where cal_1 and cal_2 write their groups and fit plots: always the bare
    EXP_NAME experiment, whatever the consensus mode."""
    return os.path.join(dm.get_data_dir(), f"{EXP_NAME}_#{stamp}")


def auto_calibration_name():
    """Experiment-name prefix of a run's range-finder loops (GLOSSARY.md: auto
    calibration): their own experiment, so no reader of the run's groups and
    fits can meet a loop group."""
    return f"{EXP_NAME}_auto_calibration"


def auto_calibration_dir(stamp):
    return os.path.join(dm.get_data_dir(), f"{auto_calibration_name()}_#{stamp}")


def run_export_dirs(stamp, consensus=DEFAULT_CONSENSUS):
    """Every directory one run produces: the calibration experiment and the
    production one, the same directory for the default mode, and the auto
    calibration experiment when the run made one.

    The export used to be a `Data/*_#<stamp>` glob, which also swept in
    anything else whose name happened to end in the same number -- a
    range-finder probe, a scratch experiment. Then it named only the
    production directory, so an argmax run never packed its calibration.
    """
    auto = [auto_calibration_dir(stamp)] if os.path.isdir(auto_calibration_dir(stamp)) else []
    return list(dict.fromkeys([calibration_dir(stamp), run_dir(stamp, consensus), *auto]))


def build_exp_scenario_settings(row, n_seeds, consensus=DEFAULT_CONSENSUS):
    """One simulation point per frozen-table row. Both rates are applied as
    calibrated; nothing here compensates for their interaction.

    `consensus` selects how a lineage's distance from the population consensus
    is measured -- 'distribution' (the default) against the full column
    distribution, 'argmax' against the consensus sequence. Everything else is
    identical, which is what makes the two comparable.
    """
    if consensus not in CONSENSUS_MODES:
        raise ValueError(f"consensus must be one of {CONSENSUS_MODES}, got {consensus!r}")
    is_control = float(row["long_shedders_ratio"]) == 0.0

    fixed = USER_FIXED_PARAMS.copy()
    # Columns a table frozen before they existed does not have: the R switch
    # then falls back to USER_FIXED_PARAMS, the per-scenario ones to off.
    # An empty cell (NaN) means not set.
    for key, cast in OPTIONAL_TABLE_COLUMNS.items():
        if key not in row:
            continue
        fixed.pop(key, None)
        if not pd.isna(row[key]):
            value = cast(row[key])
            if value != TABLE_COLUMN_OFF.get(key):
                fixed[key] = value
    fixed.update({
        "R": float(row["R"]),
        "IH_virus_emergence_rate": float(row["IH_virus_emergence_rate"]),
        "long_shedders_ratio": float(row["long_shedders_ratio"]),
        "susceptibility_long": float(row["susceptibility_long"]),
        "tau_3_long": float(row["tau_3_long"]),
        "R_long": float(row["R_long"]),
        "nucleotide_substitution_rate": float(row["nucleotide_substitution_rate"]),
        "sequence_long_shedders": False,
        "consensus": consensus,
    })

    if not is_control:
        long_nsr = row["nucleotide_substitution_rate_long"]
        if pd.isna(long_nsr):
            raise ValueError(
                f"Scenario '{row['scenario_name']}' has long_shedders_ratio>0 "
                f"but no nucleotide_substitution_rate_long in the table.")
        fixed["nucleotide_substitution_rate_long"] = float(long_nsr)

    def make_settings():
        # One named group, so the output says which scenario it is
        # and the fit-results filename cannot disagree with the output tree.
        # An empty group dict is still one group: generate_experiment_settings
        # expands it to combinations = [()], exactly as empty varying_params did.
        return ({'_scenario_groups': [{'name': exp_group(row['scenario_name'])}]},
                dict(fixed, max_runtime=dm.graceful_max_runtime()), n_seeds)

    return make_settings


def build_exp_phase_settings(rows, n_seeds, consensus=DEFAULT_CONSENSUS):
    """The WHOLE experiment phase as one phase: one named group per scenario.

    Each group carries its own frozen parameters as scalar overrides, which
    generate_experiment_settings applies after fixed_params, so a group's
    values win for that group only. The per-scenario dict is built by
    build_exp_scenario_settings, not rebuilt here -- the two must not be able
    to drift.

    Before 8e each scenario was its own EXPERIMENT, and the stage submitted
    five of them from five threads with the Slurm concurrency cap divided
    between them. One experiment means one submission: the whole phase is a
    single array and the cap applies to it once.
    """
    groups = []
    for row in rows:
        _, fixed, _ = build_exp_scenario_settings(row, n_seeds, consensus)()
        name = exp_group(row["scenario_name"])
        # every value here is a scalar; a list would be read as a sweep axis
        bad = sorted(k for k, v in fixed.items() if isinstance(v, (list, tuple)))
        if bad:
            raise ValueError(
                f"{name}: frozen parameters must be scalars, got lists for "
                f"{bad} -- those would become a sweep axis.")
        groups.append({"name": name, **fixed})

    names = [g["name"] for g in groups]
    if len(set(names)) != len(names):
        raise ValueError(
            f"the frozen table names a scenario twice: {sorted(names)}")

    def make_settings():
        # stated here as well as on each group: the groups carry it because
        # build_exp_scenario_settings states it, but this is the dict the
        # stage banner prints and the one cal_1/cal_2 put it in
        return ({"_scenario_groups": [dict(g) for g in groups]},
                dict(USER_FIXED_PARAMS, max_runtime=dm.graceful_max_runtime()),
                n_seeds)

    return make_settings


# =============================================================================
# NSR SWEEP RANGES
# =============================================================================
# ONE DECADE, centred on the rate the data says. Not a style preference: the
# exp model A*x^B cannot follow this curve over two decades, and the error is
# not noise. Refitting run #3's own grid point by point (fit/data per point):
#
#   cal_std, 2 decades   0.68 0.85 0.94 0.99 1.09 1.11 1.10 1.08 1.01 0.93
#   cal_long, 2 decades  0.33 0.45 0.61 0.78 0.93 1.04 1.09 1.08 1.04 0.97
#   either, 1 decade     0.95 1.02 1.03 0.99
#
# 32% off its own data on the standard side, 67% on the long side, and
# S-shaped -- low at both ends, high through the middle, which is where the
# curve gets inverted. The inversion then returns a rate ~12% too low on the
# standard side, which is most of why run #3's control realized 0.00107
# against the 0.0013 it was calibrated to. One decade brings the worst
# residual to 4-6% with no structure left.
#
# The centres are the midpoints of what the TIGHTENED fits returned on run #3:
# 1.51e-4 standard, and the geometric mean of 7.5e-4 / 1.18e-3 / 1.75e-3 for
# the three long cohorts. Written as centre +/- sqrt(10) rather than as two
# endpoints, so the one-decade rule is structural: widening the sweep takes
# deciding to, not editing a literal.
#
# cal_1's old answers were accidentally right, not correctly right -- its
# crossings happened to sit where the overshooting curve passed back through
# the data, which is why the sanity plot showed the intra-host clocks on
# target while the fit was 67% off at its ends.
# The default file's ranges are hand-calibrated for 3000 / 90 / R 1.05 from
# run #3's own grid, refitted one decade at a time. Not a formula and not
# general: a different population or R needs them re-chosen the same way.
NSR_RANGES = {
    "cal_long": dict(SETTINGS["cal_1"]["nsr_long"]),
    "cal_std": dict(SETTINGS["cal_2"]["nsr_std"]),
}
# Per-group cal_1 ranges, {group name: range}; a group not named sweeps
# cal_long. Kept out of NSR_RANGES, whose entries tests/cellconfig patches.
CAL1_GROUP_RANGES = SETTINGS["cal_1"]["nsr_long_groups"]
AUTO_CALIBRATION = SETTINGS["auto_calibration"]
# One seed makes a sweep point's yield 0 or 1: one lost simulation drops it
# as a low-sims OSR point, and its mean OSR is a single draw.
AUTO_MIN_SEEDS = es.AUTO_MIN_SEEDS


def auto_seeds_arg(v):
    """argparse type for --auto-seeds: an integer >= AUTO_MIN_SEEDS."""
    try:
        n = int(v)
    except ValueError:
        n = None
    if n is None or n < AUTO_MIN_SEEDS:
        raise argparse.ArgumentTypeError(f"an integer >= {AUTO_MIN_SEEDS}, got {v!r}")
    return n


def auto_settings(seeds=None):
    """auto_calibration, with --auto-seeds applied when given."""
    return AUTO_CALIBRATION if seeds is None else dict(AUTO_CALIBRATION, seeds=seeds)

def table_flag(value):
    """A boolean frozen-table cell: pandas reads it as bool, or as text."""
    return str(value).strip().lower() in ("true", "1", "1.0")


# Not required of a frozen table: those written before them still load.
OPTIONAL_TABLE_COLUMNS = {
    "R_after_switch": float, "R_switch_threshold": int,
    "R_long_after_switch": float, "R_long_switch_threshold": int,
    "long_shedder_onset": float,
    "long_shedder_onset_at_switch": table_flag,
}
# a column's value that means "off": the key is then left out, as when unset
TABLE_COLUMN_OFF = {"long_shedder_onset": 0.0, "long_shedder_onset_at_switch": False}

TABLE_COLUMNS = [
    "scenario_name", "tau_3_long", "long_shedders_ratio", "susceptibility_long",
    "R", "IH_virus_emergence_rate", "R_long",
    "nucleotide_substitution_rate_long", "nucleotide_substitution_rate",
    "target_osr_long", "model_type", "long_calib_source", "std_calib_source",
    *OPTIONAL_TABLE_COLUMNS,
]


def print_fixed_params(fixed_params, label="Fixed parameters"):
    """Single shared format for echoing a stage's fixed_params dict to the
    console/log before it's submitted."""
    print(f"{label}:")
    for k, v in fixed_params.items():
        print(f"  {k}: {v}")


# =============================================================================
# SLURM per-task resource request -- shared by every stage + the orchestrator
# ----------------------------------------------------------------------------
# Read by simplicity.runners.slurm.submit_simulations from the
# SIMPLICITY_SLURM_MEM/SIMPLICITY_SLURM_TIME env vars (same pattern as
# SIMPLICITY_MAX_PARALLEL_SEEDED_SIMULATIONS_SLURM) rather than a function
# argument, so it never has to touch the run_seeded_simulations(...) interface
# shared uniformly by the serial/multiprocessing/slurm runner modules.
#
# The baseline default is set exactly once, in simplicity.dir_manager,
# alongside every other simplicity-wide env var -- not redefined here, so
# there's a single literal source for it. Originally 2G, based on real sacct
# data on the isolated long-NSR calibration grid (population_size=1000,
# final_time=1200): MaxRSS ranged 0.29-0.45G across all 36 grid points --
# real headroom over that, well below the old blanket 8G every job used to
# request regardless of actual need. Raised to 4G after real run #1's much
# wider NSR sweep (see BACKLOG) produced 284 OOM-killed tasks (~18% of the
# run) at 3G -- higher NSR means more cumulative mutation events, which
# means more memory (see the get_lineage_genome/phylogenetic_data growth
# analysis, same BACKLOG entry) -- 2G was tuned for a much narrower range
# and stopped being enough once the range widened. Time limit was bumped
# from 1 day to 2: some high-duration tau groups run well past 1 day of
# wall-clock time to reach final_time and were getting killed by the
# walltime mid-simulation -- see simplicity.runners.slurm.
# reconcile_terminated_tasks, which now detects and signals that case
# regardless, but giving cheap extra headroom avoids the kill (and the
# wasted compute) in the first place.
#
# v2.4.100/101: cut to 1G/5h, the first time either number came from a profile
# rather than from a failure. tests/profile_simulation_cost.py puts peak RSS
# at ~293 MB of interpreter and imports plus ~4.2 KB per intra-host lineage,
# and the heaviest configuration this pipeline submits -- cal_1's edge_case
# cohort, 100% long shedders over 1095 days with NSR_long at the top of the
# sweep -- is 25,115 lineages and 401 MB. The 0.29-0.45G sacct range above
# says the same thing from the cluster.
# The 284 OOM kills do NOT describe these ranges: run #1 swept NSR_long up to
# 0.5 and calibrated to 0.06-0.12, where NSR_RANGES now stops at 0.01 and
# calibrates to 0.00057-0.0017 -- 50-100x less mutation, so 50-100x less of
# the thing memory actually tracks.
# =============================================================================
def add_slurm_resource_args(parser):
    """Add --slurm-mem/--slurm-time to an argparse parser (shared wiring so
    every stage script exposes the same two flags identically). Defaults come
    from the env vars dir_manager already set on import, not a second
    hardcoded copy of the same values."""
    parser.add_argument('--slurm-mem', type=str, default=os.environ["SIMPLICITY_SLURM_MEM"],
                        help="Per-task SLURM memory request "
                            f"(default: {os.environ['SIMPLICITY_SLURM_MEM']}).")
    parser.add_argument('--slurm-time', type=str, default=os.environ["SIMPLICITY_SLURM_TIME"],
                        help="Per-task SLURM time limit "
                            f"(default: {os.environ['SIMPLICITY_SLURM_TIME']}).")


def set_slurm_resource_env(mem, time):
    """Set the env vars simplicity.runners.slurm reads. Harmless no-op for
    the serial/multiprocessing runners, which never read them."""
    os.environ["SIMPLICITY_SLURM_MEM"] = mem
    os.environ["SIMPLICITY_SLURM_TIME"] = time


# A line starting with PROGRESS is a milestone: the orchestrator's run_stage
# shows it on the console; every other stage line goes to the pipeline log only.
PROGRESS = "[progress]"


def progress(msg):
    print(f"{PROGRESS} {msg}", flush=True)
