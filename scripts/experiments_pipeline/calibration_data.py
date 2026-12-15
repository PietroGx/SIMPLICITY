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
# impact_long_shedders -- CALIBRATION DATA AFTER ITS PHASE (CHANGELOG 2.7.7)
# ----------------------------------------------------------------------------
# Once a calibration phase's result is on disk, its simulation output (the seed
# directories under 04_Output/<group>/<simulation>/) is deleted, in the run's
# calibration experiment and in its auto calibration experiment, unless the
# settings say keep_calibration_data. Everything else stays. What was deleted
# is recorded in setup_data/RECORD_FILENAME, which a resume reads to skip the
# phase.
# ============================================================================

import json
import math
import os
import re
import shutil
from datetime import datetime

import simplicity.dir_manager as dm
import simplicity.settings_manager as sm

import impact_long_shedders_config as cfg

RECORD_FILENAME = "calibration_data_deleted.json"
PHASES = {"cal_1": "calib_long", "cal_2": "calib_std"}
_LOOP = re.compile(r"^loop\d+__")


def record_path(stamp, consensus):
    return os.path.join(cfg.setup_dir(stamp, consensus), RECORD_FILENAME)


def read_record(stamp, consensus):
    """{phase: entry} of the phases whose data was (being) deleted, {} if none."""
    try:
        with open(record_path(stamp, consensus)) as fh:
            return json.load(fh)
    except FileNotFoundError:
        return {}


def _write_record(rec, stamp, consensus):
    path = record_path(stamp, consensus)
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path + ".tmp", "w") as fh:
        json.dump(rec, fh, indent=2)
    os.replace(path + ".tmp", path)


def product_path(phase, stamp, consensus):
    """The file the next stage reads instead of the phase's simulation output:
    cal_1's calibrated long NSR (cal_2), cal_2's frozen table (the experiment)."""
    if phase == "cal_1":
        from long_nsr_calibration_plot import _calibrated_long_nsr_path
        return _calibrated_long_nsr_path(os.path.basename(cfg.calibration_dir(stamp)))
    return cfg.table_path(stamp, consensus)


def _usable(v):
    try:
        return math.isfinite(float(v)) and float(v) > 0
    except (TypeError, ValueError):
        return False


def product_gaps(phase, stamp, consensus, target_osr_long=None):
    """What the next stage would look up in `phase`'s product and not find
    usable (finite, positive): [] when the product is complete."""
    if phase == "cal_1":
        from long_nsr_calibration_plot import read_calibrated_long_nsr
        sp = sm.read_standard_parameters_values()
        target = cfg.SETTINGS["targets"]["osr_long"] if target_osr_long is None else target_osr_long
        try:
            by_group = read_calibrated_long_nsr(os.path.basename(cfg.calibration_dir(stamp)), target)
        except (OSError, ValueError, KeyError) as e:
            return [f"unreadable ({e})"]
        gaps = []
        for s in cfg.SCENARIOS:
            f = cfg.derive_scenario_params(s, sp)
            if not f["is_long"]:
                continue
            try:
                v = cfg.lookup_long_nsr(by_group, f["tau_3_long"], f["R_long"])
            except KeyError:
                v = None
            if not _usable(v):
                gaps.append(f"{s['name']} (tau_3_long {f['tau_3_long']}, R_long {f['R_long']}): {v}")
        return gaps
    from impact_long_shedders_exp import load_calibration_table
    try:
        df = load_calibration_table(cfg.table_path(stamp, consensus))
    except (OSError, ValueError) as e:
        return [f"unreadable ({e})"]
    rows = {r["scenario_name"]: r for _, r in df.iterrows()}
    gaps = []
    for s in cfg.SCENARIOS:
        r = rows.get(s["name"])
        if r is None:
            gaps.append(f"{s['name']}: no row")
            continue
        cols = ["nucleotide_substitution_rate"] + (
            ["nucleotide_substitution_rate_long"] if s["long_shedders_ratio"] > 0.0 else [])
        gaps += [f"{s['name']}: {c} {r[c]}" for c in cols if not _usable(r[c])]
    return gaps


def phase_groups(phase, experiment):
    """`phase`'s groups in `experiment`, range-finder loop groups included."""
    try:
        groups = dm.get_groups(experiment)
    except (OSError, ValueError, KeyError):
        return []
    return [g for g in groups if cfg.phase_of(_LOOP.sub("", g)) == PHASES[phase]]


def _size(path):
    n = 0
    for d, _, fs in os.walk(path):
        for f in fs:
            try:
                n += os.lstat(os.path.join(d, f)).st_size
            except OSError:
                pass
    return n


def targets(phase, stamp):
    """[(experiment, group, [seed directories])] of `phase` on disk."""
    data = os.path.realpath(dm.get_data_dir())
    out = []
    for d in (cfg.calibration_dir(stamp), cfg.auto_calibration_dir(stamp)):
        if not os.path.isdir(d):
            continue
        name = os.path.basename(d)
        for g in phase_groups(phase, name):
            gd = os.path.join(d, dm.OUTPUT_DIRNAME, g)
            if not os.path.isdir(gd) or os.path.islink(gd) \
                    or not os.path.realpath(gd).startswith(data + os.sep):
                continue
            seeds = [os.path.join(gd, s, x) for s in sorted(os.listdir(gd))
                     if os.path.isdir(os.path.join(gd, s)) and not os.path.islink(os.path.join(gd, s))
                     for x in sorted(os.listdir(os.path.join(gd, s)))
                     if os.path.isdir(os.path.join(gd, s, x))]
            out.append((name, g, seeds))
    return out


def delete_phase(phase, stamp, consensus, say=print, target_osr_long=None):
    """Delete `phase`'s seed directories once its product is complete, recording
    the phase before the first deletion and the bytes freed after the last.
    Refuses a sealed experiment. Returns the record entry, None when the phase
    left nothing to delete."""
    found = targets(phase, stamp)
    rec = read_record(stamp, consensus)
    if not found and phase not in rec:
        say(f"[calibration data] {phase}: no simulation output to delete")
        return None
    product = product_path(phase, stamp, consensus)
    if not os.path.isfile(product):
        raise RuntimeError(f"[calibration data] {phase}: its result {product} is missing, "
                           f"so its simulation output is kept")
    gaps = product_gaps(phase, stamp, consensus, target_osr_long)
    if gaps:
        raise RuntimeError(f"[calibration data] {phase}: its result {product} is incomplete "
                           f"({'; '.join(gaps)}), so its simulation output is kept")
    for name in dict.fromkeys(n for n, _, _ in found):
        dm.assert_experiment_writable(name)
    now = lambda: datetime.now().isoformat(timespec="seconds")
    entry = rec.setdefault(phase, {"started": now(), "groups": {}, "seed_dirs": 0, "bytes": 0})
    for name, g, _ in found:
        entry["groups"].setdefault(name, [])
        if g not in entry["groups"][name]:
            entry["groups"][name].append(g)
    entry.update(status="deleting", product=os.path.relpath(product, dm.get_data_dir()))
    _write_record(rec, stamp, consensus)
    freed = 0
    for name, g, seeds in found:
        n = sum(_size(s) for s in seeds)
        for s in seeds:
            shutil.rmtree(s)
        freed += n
        entry["seed_dirs"] += len(seeds)
        say(f"[calibration data] deleted {len(seeds)} seed directories of {name}/{g}: {n / 1e9:.2f} GB")
    entry.update(status="deleted", deleted=now(), bytes=entry["bytes"] + freed)
    _write_record(rec, stamp, consensus)
    say(f"[calibration data] {phase}: {freed / 1e9:.2f} GB freed; recorded in "
        f"{os.path.relpath(record_path(stamp, consensus), dm.get_data_dir())}")
    return entry
