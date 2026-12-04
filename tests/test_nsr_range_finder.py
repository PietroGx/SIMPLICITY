# This file is part of SIMPLICITY
# Copyright (C) 2025 Pietro Gerletti
#
# This program is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# This program is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
# GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License
# along with this program. If not, see <https://www.gnu.org/licenses/>.

#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# ============================================================================
# HPC test: find the NSR sweep ranges for cal_1 and cal_2, i.e. what
# cal_1.nsr_long and cal_2.nsr_std in the settings file should be set to
# before a production run. --settings picks the file, as the pipeline does.
#
# Runs the two stages under one test number, the way the pipeline does:
# INDEPENDENTLY. Stage 1 probes NSR_long in a 100% long-shedder population,
# stage 2 probes the standard NSR in a 0% long-shedder population, and
# neither reads the other. --stage 1 or --stage 2 runs just one.
#
# Both stages go through impact_long_shedders_config's own builders
# (build_cal1_settings / build_cal2_settings) with the stage's own consensus,
# R, k_v, declared outputs and Slurm memory, so the population context is
# cal_1's and cal_2's by construction. Only seeds and sweep-point count are cut;
# population flags exist but are off by default.
#
#   stage 1  sweeps nucleotide_substitution_rate_long, measures each seed's
#            INTRA-HOST clock (er.extract_ih_regression_data), groups by
#            (tau_3_long, R_long);
#   stage 2  sweeps nucleotide_substitution_rate in a 0% long-shedder
#            population, measures the GLOBAL clock over STANDARD individuals.
#
# Per sweep point: mean OSR (must straddle the target), yield (share of seeds passing
# min_seq/min_len; below --min-yield = a low-sims OSR point) and d = mean OSR
# x window / 365.25 (raw Hamming saturates past SATURATION_D). Low-sims OSR
# points and saturated OSR points are kept out of every recommendation.
#
# Manual calibration (default): probe --nsr-min..--nsr-max once, print the OSR
# tuning window; the user picks the next range.
# Auto calibration (--auto): range-finder loops. Loop 1 spans
# --wide-orders orders of magnitude around the settings file's range; each
# later loop re-centres on the previous OSR tuning window, widened by one
# sweep-point spacing each side. A group stops when a loop's OSR tuning window is within
# one order of magnitude and overlaps the previous loop's, or at --max-loops.
# The recommendation is one order of magnitude centred (geometrically) on the
# final OSR tuning window, clipped to the sweep points known usable.
#
# Writes Data/tests/test_nsr_range_out_#{test_n}.txt (and, with --auto, a
# per-loop CSV), zipped with the plots into Data/{EXP_NAME}_#{test_n}_artifacts.zip.
# --auto plots: per stage, one merged plot (every loop, one line per group) and,
# per group, one figure with a panel per loop -- every seed's OSR, the window
# probed, the OSR tuning window, and cal_1/cal_2's own fit (probe_fit) over
# the usable sweep points.
# ============================================================================

import os
import re
import sys
import json
import zipfile
import argparse
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")  # headless / cluster-safe
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                '..', 'scripts', 'experiments_pipeline'))
import experiment_settings as es
# The config reads the settings file when imported: activate it first.
es.activate_from_argv(sys.argv[1:])

from simplicity.runme import run_experiment
import simplicity.runners.serial
import simplicity.runners.multiprocessing
import simplicity.runners.slurm
import simplicity.settings_manager as sm
import simplicity.dir_manager as dm
import simplicity.output_manager as om
import simplicity.tuning.evolutionary_rate as er

from impact_long_shedders_config import (
    SETTINGS, SETTINGS_PATH, NSR_RANGES,
    SCENARIOS, TAU_ROUND, USER_FIXED_PARAMS, CAL1_ISOLATED_FIXED_PARAMS,
    CAL2_FINAL_TIME, CAL2_GROUP_NAME, phase_offset, derive_scenario_params,
    unique_long_tau_r_long_pairs, group_name_for_pair,
    build_cal1_settings, build_cal2_settings, set_calibration_output_env,
    add_slurm_resource_args, set_slurm_resource_env,
)

EXP_NAME = "nsr_range_finder_test"

DEFAULT_SCENARIO = "SOT"
DEFAULT_NSR_MIN = 1e-04
DEFAULT_NSR_MAX = 1e-03
DEFAULT_STEPS = 3
DEFAULT_SEEDS = 30
SATURATION_D = 0.1        # subs/site past which raw Hamming saturates
DEFAULT_MAX_LOOPS = 3
DEFAULT_WIDE_ORDERS = 3.0
FINAL_ORDERS = 1.0        # the recommended range spans one order of magnitude

RUNNERS = {
    'serial': simplicity.runners.serial,
    'multiprocessing': simplicity.runners.multiprocessing,
    'slurm': simplicity.runners.slurm,
}


# =============================================================================
# SETTINGS -- both stages via the config's own builders
# =============================================================================
def scenario_pair(scenario_name, sp):
    """(tau_3_long, R_long) of one scenario -- cal_1's grouping key."""
    scenario = next(s for s in SCENARIOS if s["name"] == scenario_name)
    frozen = derive_scenario_params(scenario, sp)
    return (round(frozen["tau_3_long"], TAU_ROUND),
            round(frozen["R_long"], TAU_ROUND))


def _geom(window, steps):
    return np.geomspace(window[0], window[1], steps).tolist()


def build_stage1(windows, steps, n_seeds, overrides, k_v, consensus):
    """cal_1's own builder, subset to the cohorts in `windows` ({(tau_3_long,
    R_long): (min, max)}), each sweeping its own window. Group final_time is
    the builder's per-cohort one unless --final-time is given."""
    varying, fixed, seeds = build_cal1_settings(
        n_seeds, {'min': 1.0, 'max': 2.0, 'steps': steps},
        R=CAL1_ISOLATED_FIXED_PARAMS['R'], ih_virus_emergence_rate=k_v,
        consensus=consensus)()
    kept = []
    for g in varying['_scenario_groups']:
        key = (round(g['tau_3_long'], TAU_ROUND), round(g['R_long'], TAU_ROUND))
        if key in windows:
            g = dict(g, nucleotide_substitution_rate_long=_geom(windows[key], steps))
            if 'final_time' in overrides:
                g['final_time'] = overrides['final_time']
            kept.append(g)
    missing = set(windows) - {(round(g['tau_3_long'], TAU_ROUND),
                               round(g['R_long'], TAU_ROUND)) for g in kept}
    if missing:
        raise SystemExit(f"no cal_1 group matches {sorted(missing)}")
    fixed = dict(fixed, **overrides)
    return lambda: ({'_scenario_groups': kept}, fixed, seeds)


def build_stage2(window, steps, n_seeds, overrides, k_v, consensus):
    """cal_2's own builder: one standard-only group."""
    varying, fixed, seeds = build_cal2_settings(
        n_seeds, {'min': window[0], 'max': window[1], 'steps': steps},
        USER_FIXED_PARAMS['R'], k_v, consensus=consensus)()
    fixed = dict(fixed, **overrides)
    return lambda: (varying, fixed, seeds)


# =============================================================================
# MEASUREMENT -- each stage measures its own clock
# =============================================================================
def measure_stage1(ssod, min_seq, min_len):
    """Intra-host clock, as cal_1 fits it. Returns (osr, reason)."""
    try:
        final_time = om.read_final_time(ssod)
    except Exception:
        return None, 'no output'
    try:
        seq_data = om.read_sequencing_data_regression(ssod)
    except Exception:
        return None, 'no sequences'
    if final_time < min_len:
        return None, 'short run'
    if len(seq_data) < min_seq:
        return None, 'too few sequences'
    ih_points = er.extract_ih_regression_data(ssod)
    if ih_points.empty:
        return None, 'no intra-host points'
    return float(er.tempest_regression(ih_points).coef_[0]), 'ok'


def measure_stage2(ssod, min_seq, min_len):
    """Global clock over standard individuals only, as cal_2 fits it."""
    try:
        final_time = om.read_final_time(ssod)
    except Exception:
        return None, 'no output'
    try:
        seq_data = om.read_sequencing_data_regression(ssod)
    except Exception:
        return None, 'no sequences'
    seq_data = seq_data[seq_data['individual_type'] == 'standard']
    if final_time < min_len:
        return None, 'short run'
    if len(seq_data) < min_seq:
        return None, 'too few standard sequences'
    return float(er.tempest_regression(seq_data).coef_[0]), 'ok'


GATED_REASONS = ('short run', 'too few sequences', 'too few standard sequences')


def ungated_osr(stage, ssod):
    """OSR of a seed the min_seq/min_len gate dropped, for the per-loop plots
    only: never in a mean, a yield or a fit. None when not measurable."""
    try:
        if stage == 1:
            pts = er.extract_ih_regression_data(ssod)
        else:
            pts = om.read_sequencing_data_regression(ssod)
            pts = pts[pts['individual_type'] == 'standard']
        if len(pts) < 2:
            return None
        osr = float(er.tempest_regression(pts).coef_[0])
        return osr if np.isfinite(osr) else None
    except Exception:
        return None


def collect_points(numbered, stage, nsr_param, group_keys, min_seq, min_len):
    """Per-surviving-seed OSR rows, plus seeds attempted per node (with the
    ungated OSR of each seed the min_seq/min_len gate dropped)."""
    measure = measure_stage1 if stage == 1 else measure_stage2
    points, attempts = [], []

    for sod in dm.get_simulation_output_dirs(numbered):
        nsr_val = float(sm.get_parameter_value_from_simulation_output_dir(
            sod, nsr_param))
        key = tuple(round(float(sm.get_parameter_value_from_simulation_output_dir(
            sod, k)), TAU_ROUND) for k in group_keys)

        seeded_dirs = dm.get_seeded_simulation_output_dirs(sod)
        reasons, gated = {}, []
        for ssod in seeded_dirs:
            try:
                osr, reason = measure(ssod, min_seq, min_len)
            except Exception as exc:
                osr, reason = None, f'error: {type(exc).__name__}'
            # a non-positive slope is a measurement (no clock yet), kept as
            # cal_1/cal_2 keep it; only a missing or non-finite one is dropped
            if osr is not None and not np.isfinite(osr):
                osr, reason = None, 'non-finite OSR'
            if osr is not None:
                points.append({'group_key': key, 'nsr': nsr_val,
                               'observed_substitution_rate': osr})
            else:
                reasons[reason] = reasons.get(reason, 0) + 1
                if reason in GATED_REASONS:
                    g = ungated_osr(stage, ssod)
                    if g is not None:
                        gated.append(g)
        attempts.append({'group_key': key, 'nsr': nsr_val,
                         'n_seeds': len(seeded_dirs),
                         'reasons': reasons, 'gated_osr': gated})

    return pd.DataFrame(points), pd.DataFrame(attempts)


def node_table(points_df, attempts_df, group_key):
    """Mean OSR / surviving seeds / seeds attempted, per NSR node."""
    if attempts_df.empty:
        return pd.DataFrame()
    att = attempts_df[attempts_df['group_key'].apply(lambda k: k == group_key)]
    if att.empty:
        return pd.DataFrame()

    pts = (points_df[points_df['group_key'].apply(lambda k: k == group_key)]
           if not points_df.empty else points_df)

    rows = []
    for _, a in att.iterrows():
        sub = (pts[np.isclose(pts['nsr'], a['nsr'])]
               if not pts.empty else pts)
        rows.append({
            'nsr': a['nsr'],
            'mean_osr': float(sub['observed_substitution_rate'].mean())
                        if len(sub) else np.nan,
            'n_ok': len(sub),
            'n_seeds': int(a['n_seeds']),
            'reasons': a.get('reasons') or {},
        })
    return pd.DataFrame(rows)


# =============================================================================
# NODE CLASSIFICATION, OSR TUNING WINDOW, AUTO CALIBRATION -- pure, unit-tested
# without simulations (tests/test_nsr_range_zoom_logic.py)
# =============================================================================
def annotate(nodes, window_days, min_yield):
    """Node table sorted by NSR, with yield, d and the low_sims / saturated /
    usable flags. d comes from the MEASURED rate, not NSR x days: the two
    disagree by ~100x, so the input rate would misplace saturation."""
    df = nodes.sort_values('nsr').reset_index(drop=True)
    df['yield'] = df['n_ok'] / df['n_seeds'].replace(0, np.nan)
    df['d'] = df['mean_osr'] * window_days / 365.25
    df['saturated'] = (df['d'] > SATURATION_D).fillna(False).astype(bool)
    df['low_sims'] = (~(df['yield'] >= min_yield)
                      | df['mean_osr'].isna()).astype(bool)
    df['usable'] = ~df['saturated'] & ~df['low_sims']
    return df


def find_tuning_window(df, target):
    """OSR tuning window for `target` over the usable nodes of an annotated
    table: the first to last crossing between NSR-adjacent usable nodes, so
    noise that crosses twice widens the window instead of picking one side.
    Returns (OSR tuning window or None, side): side is 'none' with no usable
    node, 'above' / 'below' when every usable node is above / below the
    target."""
    u = df[df['usable']].sort_values('nsr').reset_index(drop=True)
    if u.empty:
        return None, 'none'
    s = np.sign(u['mean_osr'].to_numpy() - target)
    cross = [i for i in range(len(u) - 1) if s[i] * s[i + 1] <= 0]
    if not cross:
        if len(u) == 1 and s[0] == 0:
            n = float(u['nsr'].iloc[0])
            return {'lo': n, 'hi': n, 'osr_lo': target, 'osr_hi': target}, 'ok'
        return None, 'above' if s[0] > 0 else 'below'
    i, j = cross[0], cross[-1] + 1
    return {'lo': float(u['nsr'].iloc[i]), 'hi': float(u['nsr'].iloc[j]),
            'osr_lo': float(u['mean_osr'].iloc[i]),
            'osr_hi': float(u['mean_osr'].iloc[j])}, 'ok'


def recommend_range(nodes, target, window_days, min_yield):
    """OSR tuning window for `target`, clipped to usable nodes."""
    df = annotate(nodes, window_days, min_yield)
    b, side = find_tuning_window(df, target)
    if b is None:
        u = df[df['usable']]
        reason = {
            'none': 'no sweep point had both usable yield and an unsaturated, '
                    'measurable OSR',
            'above': (f"every usable sweep point is ABOVE target {target:g} "
                      f"(lowest mean OSR {u['mean_osr'].min():.6f} at "
                      f"NSR={u['nsr'].min():g}) -- extend the sweep down"),
            'below': (f"every usable sweep point is BELOW target {target:g} "
                      f"(highest mean OSR {u['mean_osr'].max():.6f} at "
                      f"NSR={u['nsr'].max():g}) -- extend the sweep up"),
        }[side]
        return {'ok': False, 'side': side, 'table': df, 'reason': reason}
    return dict(b, ok=True, side='ok', table=df,
                ceiling=float(df.loc[df['usable'], 'nsr'].max()))


def initial_window(current, orders):
    """`orders` orders of magnitude, geometrically centred on `current`."""
    c = np.sqrt(current[0] * current[1])
    h = 10 ** (orders / 2)
    return (c / h, c * h)


def next_window(df, target, window, steps, window_days):
    """What the next loop probes, from this loop's annotated table.
    Returns {'action': 'zoom'|'shift_up'|'shift_down'|'stop', 'window',
    'tuning_window', 'reason'}."""
    lo_w, hi_w = window
    width = hi_w / lo_w
    spacing = width ** (1 / (steps - 1)) if steps > 1 else width
    if target * window_days / 365.25 > SATURATION_D:
        return {'action': 'stop', 'window': None, 'tuning_window': None,
                'reason': f"target {target:g} itself saturates over a "
                          f"{window_days:.0f} d window (d > {SATURATION_D})"}
    b, side = find_tuning_window(df, target)
    sat = df.loc[df['saturated'], 'nsr']

    if side == 'none':
        return {'action': 'stop', 'window': None, 'tuning_window': None,
                'reason': 'every sweep point is a low-sims or saturated OSR point'}
    if b is not None:
        new = (b['lo'] / spacing, b['hi'] * spacing)
        if new[1] / new[0] > width:            # never wider than this loop
            new = initial_window(new, np.log10(width))
        above = sat[sat > b['hi']]
        if len(above):
            new = (new[0], min(new[1], np.sqrt(b['hi'] * above.min())))
        return {'action': 'zoom', 'window': new, 'tuning_window': b,
                'reason': f"OSR tuning window [{b['lo']:.4g}, {b['hi']:.4g}]"}

    u = df[df['usable']]
    if side == 'below':
        top = u['nsr'].max()
        above = sat[sat > top]
        if len(above):
            # unsaturated at the target (checked above), so the crossing sits
            # in the gap: probe its interior
            g = (above.min() / top) ** (1 / (steps + 1))
            return {'action': 'zoom', 'window': (top * g, above.min() / g),
                    'tuning_window': None,
                    'reason': f"target between highest usable sweep point "
                              f"{top:.4g} and lowest saturated OSR point "
                              f"{above.min():.4g}"}
        # anchored on the extreme usable node, so low-sims OSR points past it are
        # probed again rather than skipped
        return {'action': 'shift_up', 'window': (top, top * width),
                'tuning_window': None,
                'reason': 'every usable sweep point below target'}
    bottom = u['nsr'].min()
    return {'action': 'shift_down', 'window': (bottom / width, bottom),
            'tuning_window': None,
            'reason': 'every usable sweep point above target'}


def confirmed(tuning_window, previous):
    """An OSR tuning window within one order of magnitude that overlaps the
    previous loop's -- the loop it was zooming into."""
    t = tuning_window
    return (t is not None and previous is not None
            and t['hi'] / t['lo'] <= 10 ** FINAL_ORDERS * (1 + 1e-9)
            and t['lo'] <= previous['hi'] and previous['lo'] <= t['hi'])


def final_range(tuning_window, history, orders=FINAL_ORDERS):
    """`orders` orders of magnitude, centred on the OSR tuning window, clipped
    to the usable nodes nearest any low-sims or saturated OSR point of
    `history` (every loop's annotated rows). Returns {'min', 'max', 'span',
    'notes'}."""
    lo, hi = tuning_window['lo'], tuning_window['hi']
    notes = []
    if hi / lo > 10 ** orders:
        rmin, rmax = lo, hi
        notes.append(f"OSR tuning window itself spans "
                     f"{np.log10(hi / lo):.2f} orders")
    else:
        rmin = np.sqrt(lo * hi) / 10 ** (orders / 2)
        rmax = rmin * 10 ** orders
    usable = history.loc[history['usable'], 'nsr']
    bad = history.loc[~history['usable'], 'nsr']
    bad_above = bad[bad > hi]
    if len(bad_above) and bad_above.min() <= rmax:
        cap = float(usable[(usable >= hi) & (usable < bad_above.min())].max())
        notes.append(f"max clipped to {cap:.4g}: sweep point "
                     f"{bad_above.min():.4g} is a low-sims or saturated OSR "
                     f"point")
        rmax = cap
    bad_below = bad[bad < lo]
    if len(bad_below) and bad_below.max() >= rmin:
        floor = float(usable[(usable <= lo) & (usable > bad_below.max())].min())
        notes.append(f"min clipped to {floor:.4g}: sweep point "
                     f"{bad_below.max():.4g} is a low-sims or saturated OSR "
                     f"point")
        rmin = floor
    inside = bad[(bad > lo) & (bad < hi)]
    if len(inside):
        notes.append(f"{len(inside)} unusable sweep point(s) inside the OSR "
                     "tuning window")
    return {'min': rmin, 'max': rmax, 'span': float(np.log10(rmax / rmin)),
            'notes': notes}


def zoom_state(start):
    return {'active': True, 'window': tuple(start), 'prev': None,
            'tuning_window': None, 'status': None, 'history': []}


def zoom_advance(st, df, target, steps, window_days, loop_n):
    """One loop of one group: record `df` (annotated, or empty for no
    output), decide, move the window. Returns the per-loop row."""
    probed = st['window']
    if df.empty:
        dec = {'action': 'stop', 'window': None, 'tuning_window': None,
               'reason': 'no simulation output'}
    else:
        st['history'].append(df.assign(loop_n=loop_n))
        dec = next_window(df, target, probed, steps, window_days)
    b = dec['tuning_window']
    done = confirmed(b, st['prev'])
    if b is not None:
        st['tuning_window'] = b
    if done:
        st['active'], st['status'] = False, 'converged'
    elif dec['action'] == 'stop':
        st['active'], st['status'] = False, f"stopped: {dec['reason']}"
    else:
        st['prev'], st['window'] = b, dec['window']
    return {'loop': loop_n, 'window': probed, 'table': df, 'tuning_window': b,
            'action': 'converged' if done else dec['action'],
            'reason': dec['reason']}


def zoom_finish(st):
    """Final range for one group, or None; sets the status of a group that
    ran out of loops."""
    if st['active']:
        st['active'] = False
        st['status'] = 'max loops reached, OSR tuning window NOT confirmed'
    if st['tuning_window'] is None:
        return None
    return final_range(st['tuning_window'],
                       pd.concat(st['history'], ignore_index=True))


def combine_ranges(finals, histories):
    """One range covering every group's (pipeline: one NSR_long range for all
    cohorts). Warns past one order of magnitude, and for any group whose
    known low-sims or saturated OSR points fall inside the combined range."""
    lo = min(f['min'] for f in finals.values())
    hi = max(f['max'] for f in finals.values())
    warnings = []
    if np.log10(hi / lo) > FINAL_ORDERS + 1e-9:
        warnings.append(f"combined range spans {np.log10(hi / lo):.2f} orders "
                        f"of magnitude (> {FINAL_ORDERS:g}): the cohorts "
                        "disagree")
    for label, h in histories.items():
        bad = h.loc[~h['usable'] & (h['nsr'] >= lo) & (h['nsr'] <= hi), 'nsr']
        if len(bad):
            warnings.append(f"{label}: unusable sweep point(s) inside the combined "
                            f"range at NSR {', '.join(f'{x:.3g}' for x in sorted(bad))}")
    return {'min': lo, 'max': hi, 'warnings': warnings}


def probe_fit(points, nsr_param, target, model_type):
    """cal_1/cal_2's fit+invert over one probe's per-seed rows: hard-floor
    outliers dropped per node (om.detect_sod_outliers), then
    er.fit_observed_substitution_rate_regressor and
    er.compute_calibrated_parameter, as both stages call them. Returns
    {'fit', 'nsr', 'ok', 'how', 'rows'}; ok is False, with the reason in
    'how', when the fit is unusable."""
    rows = (pd.concat([om.detect_sod_outliers(g.copy())
                       for _, g in points.groupby('nsr')], ignore_index=True)
            if not points.empty else points)
    rows = rows[rows['is_outlier'] == 0] if not rows.empty else rows
    out = {'fit': None, 'nsr': None, 'ok': False, 'rows': rows}
    if rows.empty or rows['nsr'].nunique() < 2:
        return dict(out, how="fit unusable: fewer than 2 sweep points with seeds")
    lo_bound, hi_bound = rows['nsr'].min(), rows['nsr'].max()
    # the regressor looks the x column up by parameter name and silently
    # falls back to column 0 (group_key) when it is missing
    try:
        fit = er.fit_observed_substitution_rate_regressor(
            rows.rename(columns={'nsr': nsr_param}), model_type=model_type,
            parameter_name=nsr_param)
        nsr = float(er.compute_calibrated_parameter(model_type, fit, target))
    except Exception as e:
        return dict(out, how=f"fit unusable: {type(e).__name__}: {e}")
    r2 = getattr(fit, 'rsquared', float('nan'))
    exps = ", ".join(f"{k}={v:.4g}" for k, v in fit.params.valuesdict().items())
    how = f"fit+invert ({model_type}), R2={r2:.4f}, {exps}"
    if not (np.isfinite(nsr) and nsr > 0):
        return dict(out, fit=fit, how=f"fit unusable: inverts to {nsr:g}; {how}")
    if not lo_bound <= nsr <= hi_bound:
        how += f", EXTRAPOLATED outside [{lo_bound:g}, {hi_bound:g}]"
    return dict(out, fit=fit, nsr=nsr, ok=True, how=how)


def calibrated_nsr_from_probe(group_points, nsr_param, target, rec,
                              model_type):
    """Fit+invert as cal_1 does, sanity-checked: a probe has few nodes, so
    an extrapolated answer is labelled and an unusable fit falls back to the
    OSR tuning window. Returns (value, how)."""
    pf = probe_fit(group_points, nsr_param, target, model_type)
    if pf['ok']:
        return pf['nsr'], pf['how']
    print(f"  [probe {pf['how']}]")
    if rec['ok']:
        return float(np.sqrt(rec['lo'] * rec['hi'])), \
            "geometric mean of the OSR tuning window (fit unusable)"
    closest = group_points.groupby('nsr')['observed_substitution_rate'].mean()
    return (float((closest - target).abs().idxmin()),
            "sweep point with mean OSR closest to target (no OSR tuning "
            "window, fit unusable)")


def format_node_table(df):
    lines = [f"    {'NSR':>12s} {'mean OSR':>12s} {'yield':>7s} {'n':>7s} "
             f"{'subs/site':>10s}"]
    for _, r in df.iterrows():
        osr = "-" if pd.isna(r['mean_osr']) else f"{r['mean_osr']:.6f}"
        d = "-" if pd.isna(r['d']) else f"{r['d']:.3g}"
        flag = ("  SATURATED" if r['saturated'] else "") + \
               ("  LOW-SIMS" if r['low_sims'] else "")
        y = "-" if pd.isna(r['yield']) else f"{r['yield']:.2f}"
        lines.append(f"    {r['nsr']:12.6g} {osr:>12s} "
                     f"{y:>7s} {int(r['n_ok']):3d}/{int(r['n_seeds']):<3d} "
                     f"{d:>10s}{flag}")
        dropped = r.get('reasons') or {}
        if dropped:
            why = ", ".join(f"{n} {k}" for k, n in sorted(dropped.items()))
            lines.append(f"                 dropped: {why}")
    return lines


# =============================================================================
# GROUPS -- match key and the window each stage's saturation uses
# =============================================================================
def stage1_cohorts(scenario_arg, sp):
    """{label: (tau_3_long, R_long)} for the cohorts to probe. 'all' is every
    cal_1 cohort; otherwise a comma-separated list of scenario names."""
    if scenario_arg == 'all':
        pairs = unique_long_tau_r_long_pairs(sp)
    else:
        names = [n.strip() for n in scenario_arg.split(',') if n.strip()]
        known = {s['name']: s for s in SCENARIOS}
        for n in names:
            if n not in known or known[n]['long_shedders_ratio'] <= 0:
                raise SystemExit(f"--scenario {n}: not a long-shedder scenario "
                                 f"of {SETTINGS_PATH}")
        pairs = sorted({scenario_pair(n, sp) for n in names})
    return {group_name_for_pair(p, sp): p for p in pairs}


def stage_groups(stage, sp, scenario_arg):
    """({label: match key}, {label: window in days}) for one stage."""
    if stage == 1:
        cohorts = stage1_cohorts(scenario_arg, sp)
        # Intra-host divergence accumulates over one infection, not the run.
        return cohorts, {l: k[0] + phase_offset(sp) for l, k in cohorts.items()}
    # One group, every individual standard: ratio 0 identifies it.
    key = (round(float(sp["tau_3_long"]), TAU_ROUND), 0.0)
    return {CAL2_GROUP_NAME: key}, {CAL2_GROUP_NAME: float(CAL2_FINAL_TIME)}


def stage_spec(stage, args):
    nsr_param = ('nucleotide_substitution_rate_long' if stage == 1
                 else 'nucleotide_substitution_rate')
    group_keys = (('tau_3_long', 'R_long') if stage == 1
                  else ('tau_3_long', 'long_shedders_ratio'))
    target = args.target_osr_long if stage == 1 else args.target_osr_std
    return nsr_param, group_keys, target


def stage_overrides(args):
    """Only what the user asked for: the stage's own values otherwise."""
    o = {}
    if args.final_time is not None:
        o['final_time'] = args.final_time
    if args.population_size is not None:
        o['population_size'] = args.population_size
    if args.infected_at_start is not None:
        o['infected_individuals_at_start'] = args.infected_at_start
    return o


def stage_settings(stage, windows, groups, args):
    """settings_func for one probe: stage 1 takes {label: window}, stage 2
    its single window."""
    if stage == 1:
        return build_stage1({groups[l]: w for l, w in windows.items()},
                            args.steps, args.n_seeds, stage_overrides(args),
                            args.ih_virus_emergence_rate, args.consensus)
    return build_stage2(windows[CAL2_GROUP_NAME], args.steps, args.n_seeds,
                        stage_overrides(args), args.ih_virus_emergence_rate,
                        args.consensus)


def run_probe(stage, numbered, settings_func, args):
    set_slurm_resource_env(args.slurm_mem if stage == 1 else args.slurm_mem_stage2,
                           args.slurm_time)
    run_experiment(numbered, settings_func,
                   simplicity_runner=RUNNERS[args.runner],
                   archive_experiment=False)


POP_KEYS = ('population_size', 'infected_individuals_at_start', 'R', 'R_long')
SWITCH_KEYS = ('R_after_switch', 'R_switch_threshold',
               'R_long_after_switch', 'R_long_switch_threshold')


def population_lines(stage, settings_func, groups):
    """{label: the population each group ran with}, from the built settings."""
    varying, fixed, _ = settings_func()
    by_key = {v: l for l, v in groups.items()}
    out = {}
    for g in varying['_scenario_groups']:
        label = (by_key.get((round(g['tau_3_long'], TAU_ROUND),
                             round(g['R_long'], TAU_ROUND)))
                 if stage == 1 else next(iter(groups)))
        if label is None:
            continue
        v = dict(fixed, **g)
        parts = [f"{k} {v[k]}" for k in POP_KEYS if v.get(k) is not None]
        sw = [f"{k} {v[k]}" for k in SWITCH_KEYS if v.get(k) is not None]
        out[label] = ", ".join(parts + (sw or ['no R switch']))
    return out


def context_lines(stage, settings_func, args):
    """The population a probe actually ran with, from the built settings."""
    varying, fixed, _ = settings_func()
    o = stage_overrides(args)
    lines = [f"settings file: {SETTINGS_PATH}",
             "population overrides: " + (", ".join(f"{k}={v}" for k, v in o.items())
                                         if o else "none (the stage's own values)")]
    lines += [f"  {k}: {v}" for k, v in fixed.items()]
    for g in varying['_scenario_groups']:
        if 'final_time' in g:
            lines.append(f"  {g['name']}: final_time {g['final_time']}")
    return lines


# =============================================================================
# MANUAL CALIBRATION
# =============================================================================
def run_stage(stage, args, sp):
    """Submit, measure, recommend and plot one stage over one range."""
    nsr_param, group_keys, target = stage_spec(stage, args)
    groups, windows_d = stage_groups(stage, sp, args.scenario)
    settings_func = stage_settings(
        stage, {l: (args.nsr_min, args.nsr_max) for l in groups}, groups, args)
    numbered = f"{EXP_NAME}_s{stage}_#{args.test_n}"
    ctx = context_lines(stage, settings_func, args)

    print("\n=========================================================")
    print(f" STAGE {stage} MANUAL CALIBRATION -- {'cal_1, intra-host clock' if stage == 1 else 'cal_2, global clock (standard only)'}")
    print(f" experiment: {numbered}   groups: {', '.join(groups)}")
    print(f" sweep {nsr_param}: {args.nsr_min:g} .. {args.nsr_max:g} "
          f"({args.steps} sweep points), {args.n_seeds} seeds/sweep point")
    print("\n".join(ctx))
    print("=========================================================\n")

    run_probe(stage, numbered, settings_func, args)
    points_df, attempts_df = collect_points(
        numbered, stage, nsr_param, group_keys, args.min_seq, args.min_len)

    recap = [
        f"=== STAGE {stage} MANUAL CALIBRATION: {numbered} ===",
        f"swept: {nsr_param}",
        f"measured: {'intra-host clock' if stage == 1 else 'global clock, standard individuals only'}",
        f"target OSR = {target}",
        f"sweep: {args.nsr_min:g} .. {args.nsr_max:g} ({args.steps} sweep "
        f"points), {args.n_seeds} seeds/sweep point",
        f"gates: min_seq={args.min_seq}, min_len={args.min_len}, "
        f"min_yield={args.min_yield}, saturation at d>{SATURATION_D}",
        *ctx, "",
    ]

    fig, ax = plt.subplots(figsize=(9, 5.5))
    result = {'recap': recap, 'plot_path': None, 'recommendations': {},
              'range_key': 'cal_1.nsr_long' if stage == 1 else 'cal_2.nsr_std'}

    for label, key in groups.items():
        window = windows_d[label]
        recap.append(f"--- {label} (window {window:.1f} d) ---")
        nodes = node_table(points_df, attempts_df, key)
        if nodes.empty:
            recap.extend(["  no simulation output for this group", ""])
            print(f"{label:20s}: no simulation output")
            continue

        rec = recommend_range(nodes, target, window, args.min_yield)
        recap.extend(format_node_table(rec['table']))
        if rec['ok']:
            recap.append(f"  OSR tuning window: OSR {rec['osr_lo']:.6f} @ NSR "
                         f"{rec['lo']:g}  ->  {rec['osr_hi']:.6f} @ NSR {rec['hi']:g}")
            recap.append(f"  highest usable sweep point (yield+saturation): "
                         f"{rec['ceiling']:g}")
            result['recommendations'][label] = (rec['lo'], rec['hi'])
            print(f"{label:20s}: manual calibration: OSR tuning window [{rec['lo']:g}, {rec['hi']:g}]"
                  f"  (usable ceiling {rec['ceiling']:g})")
        else:
            recap.append(f"  NO RECOMMENDATION: {rec['reason']}")
            print(f"{label:20s}: {rec['reason']}")
        group_points = (points_df[points_df['group_key'].apply(lambda k: k == key)]
                        if not points_df.empty else points_df)
        if stage == 1 and not group_points.empty:
            nsr_long, how = calibrated_nsr_from_probe(
                group_points, nsr_param, target, rec, args.model)
            recap.append(f"  inverts to NSR_long {nsr_long:.8f}  [{how}]")
            print(f"{label:20s}: inverts to NSR_long {nsr_long:.8f} ({how})")
        recap.append("")
        _plot_nodes(ax, rec['table'], label, None, args.min_yield)

    result['plot_path'] = _finish_plot(ax, target, nsr_param, numbered,
                                       f"NSR range finder, manual calibration -- stage {stage}")
    return result


# =============================================================================
# AUTO CALIBRATION -- loops until each group's OSR tuning window is confirmed
# =============================================================================
def zoom_start(stage, args):
    if args.start_min is not None:
        return (args.start_min, args.start_max)
    current = NSR_RANGES['cal_long' if stage == 1 else 'cal_std']
    return initial_window((current['min'], current['max']), args.wide_orders)


def dry_run(stage, args, sp):
    """Print what the first probe of a stage would submit; run nothing."""
    groups, windows_d = stage_groups(stage, sp, args.scenario)
    w = zoom_start(stage, args) if args.auto else (args.nsr_min, args.nsr_max)
    settings_func = stage_settings(stage, {l: w for l in groups}, groups, args)
    varying, _, seeds = settings_func()
    n = sum(args.steps for _ in varying['_scenario_groups']) * seeds
    print(f"\n--- stage {stage} {'auto calibration, loop 1' if args.auto else 'manual calibration'}: "
          f"{n} simulations ({len(groups)} group(s) x {args.steps} sweep points x "
          f"{seeds} seeds){' per loop, at most' if args.auto else ''} ---")
    print("\n".join(context_lines(stage, settings_func, args)))
    nsr_param = stage_spec(stage, args)[0]
    for g in varying['_scenario_groups']:
        print(f"  {g['name']}: {nsr_param} "
              + ", ".join(f"{x:.3g}" for x in g[nsr_param]))
    for l in groups:
        print(f"  {l}: saturation window {windows_d[l]:.1f} d")


def _of_group(df, key):
    return df[df['group_key'].apply(lambda k: k == key)] if not df.empty else df


def loop_fit(row, nsr_param, target, model_type):
    """probe_fit over one loop's seeds at its usable nodes."""
    t, pts = row['table'], row['points']
    usable = t.loc[t['usable'], 'nsr'].to_numpy() if not t.empty else []
    if len(usable) < 2 or pts.empty:
        return {'fit': None, 'nsr': None, 'ok': False, 'rows': pd.DataFrame(),
                'how': f"fit unusable: {len(usable)} usable sweep point(s), "
                       "needs 2"}
    keep = pts['nsr'].apply(lambda n: bool(np.isclose(n, usable).any()))
    return probe_fit(pts[keep], nsr_param, target, model_type)


def run_zoom_stage(stage, args, sp):
    nsr_param, group_keys, target = stage_spec(stage, args)
    groups, windows_d = stage_groups(stage, sp, args.scenario)
    current = NSR_RANGES['cal_long' if stage == 1 else 'cal_std']
    start = zoom_start(stage, args)
    state = {l: zoom_state(start) for l in groups}
    rows, ctx, pop = [], None, None

    print("\n=========================================================")
    print(f" STAGE {stage} AUTO CALIBRATION -- {', '.join(groups)}; start "
          f"{start[0]:.3g} .. {start[1]:.3g}, up to {args.max_loops} loops")
    print("=========================================================")

    for p in range(1, args.max_loops + 1):
        active = [l for l in groups if state[l]['active']]
        if not active:
            break
        numbered = f"{EXP_NAME}_s{stage}_loop{p}_#{args.test_n}"
        settings_func = stage_settings(stage, {l: state[l]['window'] for l in active},
                                       groups, args)
        if ctx is None:
            ctx = context_lines(stage, settings_func, args)
            pop = population_lines(stage, settings_func, groups)
            print("\n".join(ctx))
        print(f"\n--- stage {stage} loop {p}: {numbered} ---")
        for l in active:
            w = state[l]['window']
            print(f"  {l:20s} {w[0]:.4g} .. {w[1]:.4g}")
        run_probe(stage, numbered, settings_func, args)
        points_df, attempts_df = collect_points(
            numbered, stage, nsr_param, group_keys, args.min_seq, args.min_len)

        for l in active:
            nodes = node_table(points_df, attempts_df, groups[l])
            df = (annotate(nodes, windows_d[l], args.min_yield)
                  if not nodes.empty else pd.DataFrame())
            row = zoom_advance(state[l], df, target, args.steps, windows_d[l], p)
            row = dict(row, group=l, experiment=numbered,
                       points=_of_group(points_df, groups[l]),
                       attempts=_of_group(attempts_df, groups[l]))
            row['fit'] = loop_fit(row, nsr_param, target, args.model)
            rows.append(row)
            print(f"  {l:20s} {row['action']}: {row['reason']}")

    finals = {l: f for l in groups
              if (f := zoom_finish(state[l])) is not None}
    histories = {l: pd.concat(state[l]['history'], ignore_index=True)
                 for l in groups if state[l]['history']}
    combined = combine_ranges(finals, histories) if finals else None
    plots_dir = dm.get_experiment_plots_dir(f"{EXP_NAME}_s{stage}_loop1_#{args.test_n}")
    loop_plots = {}
    for l in groups:
        if not any(r['group'] == l for r in rows):
            continue
        try:   # a drawing bug must not cost the run its recap
            loop_plots[l] = _plot_loops(
                stage, l, [r for r in rows if r['group'] == l], finals.get(l),
                state[l]['status'], target, nsr_param, (pop or {}).get(l, ''),
                args, plots_dir)
        except Exception as e:
            plt.close('all')
            print(f"  [per-loop plot for {l} failed: {type(e).__name__}: {e}]")

    recap = [f"=== STAGE {stage} AUTO CALIBRATION ({'cal_1, intra-host clock' if stage == 1 else 'cal_2, global clock, standard individuals only'}) ===",
             f"swept: {nsr_param}   target OSR = {target}",
             f"start: {start[0]:.4g} .. {start[1]:.4g} "
             + ("(--start-min/--start-max)" if args.start_min is not None else
                f"({args.wide_orders:g} orders around the settings file's "
                f"{current['min']:g} .. {current['max']:g})"),
             f"{args.steps} sweep points/loop, {args.n_seeds} seeds/sweep point, "
             f"max {args.max_loops} loops",
             f"gates: min_seq={args.min_seq}, min_len={args.min_len}, "
             f"min_yield={args.min_yield}, saturation at d>{SATURATION_D}",
             *(ctx or []), ""]
    for l in groups:
        recap.append(f"--- {l} (saturation window {windows_d[l]:.1f} d) ---")
        for r in (r for r in rows if r['group'] == l):
            w = r['window']
            recap.append(f"  loop {r['loop']}  {r['experiment']}  range "
                         f"{w[0]:.4g} .. {w[1]:.4g}  -> {r['action']}: {r['reason']}")
            if not r['table'].empty:
                recap.extend(format_node_table(r['table']))
            recap.append(f"    fit over usable sweep points: {r['fit']['how']}"
                         + (f" -> NSR {r['fit']['nsr']:.4g}" if r['fit']['ok'] else ""))
        recap.append(f"  status: {state[l]['status']}")
        if l in loop_plots:
            recap.append(f"  per-loop plot: {loop_plots[l]}")
        if l in finals:
            f = finals[l]
            recap.append(f'  RECOMMENDED: {{"min": {f["min"]:.3g}, "max": '
                         f'{f["max"]:.3g}, "steps": {current["steps"]}}}  '
                         f'({f["span"]:.2f} orders)')
            recap.extend(f"    note: {n}" for n in f['notes'])
        else:
            recap.append("  NO RECOMMENDATION")
        recap.append("")

    fig, ax = plt.subplots(figsize=(9, 5.5))
    for l in groups:
        if l in histories:
            _plot_nodes(ax, histories[l], l, finals.get(l), args.min_yield)
    plot_path = _finish_plot(ax, target, nsr_param,
                             f"{EXP_NAME}_s{stage}_zoom_#{args.test_n}",
                             f"NSR range finder, auto calibration -- stage {stage}",
                             plots_dir)
    recap += [f"merged plot (every loop, one line per group): {plot_path}", ""]

    return {'recap': recap, 'plot_path': plot_path, 'rows': rows,
            'plot_paths': list(loop_plots.values()),
            'finals': finals, 'combined': combined, 'steps': current['steps'],
            'range_key': 'cal_1.nsr_long' if stage == 1 else 'cal_2.nsr_std',
            'recommendations': {l: (f['min'], f['max']) for l, f in finals.items()},
            'stage': stage}


# =============================================================================
# PLOTS AND ARTIFACTS
# =============================================================================
def _plot_nodes(ax, table, label, final, min_yield):
    df = table.dropna(subset=['mean_osr']).sort_values('nsr')
    if df.empty:
        return
    line, = ax.plot(df['nsr'], df['mean_osr'], marker='o', linewidth=1.2,
                    label=label)
    c = line.get_color()
    ax.scatter(df.loc[df['low_sims'], 'nsr'], df.loc[df['low_sims'], 'mean_osr'],
               marker='x', s=90, color=c, zorder=3)
    ax.scatter(df.loc[df['saturated'], 'nsr'], df.loc[df['saturated'], 'mean_osr'],
               facecolors='none', edgecolors=c, s=140, zorder=3)
    if final is not None:
        ax.axvspan(final['min'], final['max'], color=c, alpha=0.12)


def _jitter(n, rng):
    return 10 ** rng.uniform(-0.015, 0.015, n)


def _plot_loops(stage, label, rows, final, status, target, nsr_param, pop,
                 args, plots_dir):
    """One figure per group, one panel per loop, shared log axes: every seed's
    OSR, sweep-point means, low-sims and saturated OSR points, the window
    probed, the OSR tuning window, the pipeline's fit over the usable sweep
    points, and the final range."""
    from matplotlib.lines import Line2D
    from matplotlib.patches import Patch
    import textwrap
    rng = np.random.default_rng(0)
    n = len(rows)
    fig, axes = plt.subplots(1, n, figsize=(max(4.8 * n + 0.6, 10), 6.6), sharex=True,
                             sharey=True, squeeze=False, layout='constrained')
    xs, ys = [], [target]
    for ax, r in zip(axes[0], rows):
        t, pts, att, pf = r['table'], r['points'], r['attempts'], r['fit']
        xs += list(r['window'])
        hidden = 0
        if r['tuning_window']:
            ax.axvspan(r['tuning_window']['lo'], r['tuning_window']['hi'],
                       color='tab:green', alpha=0.18, lw=0, zorder=0)
        for x in r['window']:
            ax.axvline(x, color='0.35', ls=':', lw=1.3, zorder=1)
        ax.axhline(target, color='black', ls='--', lw=1.3, zorder=1)
        if not pts.empty:
            x = pts['nsr'].to_numpy()
            o = pts['observed_substitution_rate'].to_numpy()
            ok = o > 0
            hidden += int((~ok).sum())
            ax.scatter(x[ok] * _jitter(ok.sum(), rng), o[ok], s=12,
                       color='tab:blue', alpha=0.5, lw=0, zorder=2)
            ys += list(o[ok])
        if not att.empty:
            gx = np.array([nn for nn, g in zip(att['nsr'], att['gated_osr'])
                           for _ in g])
            gy = np.array([v for g in att['gated_osr'] for v in g])
            if len(gy):
                ok = gy > 0
                hidden += int((~ok).sum())
                ax.scatter(gx[ok] * _jitter(ok.sum(), rng), gy[ok], s=18,
                           marker='v', facecolors='none', edgecolors='0.45',
                           lw=0.8, zorder=2)
                ys += list(gy[ok])
        if not t.empty:
            m = t[t['mean_osr'] > 0]
            ax.plot(m['nsr'], m['mean_osr'], color='navy', marker='D', ms=5,
                    lw=1.2, zorder=4)
            ys += list(m['mean_osr'])
            low = t['mean_osr'] <= 0          # off a log axis: drawn at the bottom
            if low.any():
                ax.scatter(t.loc[low, 'nsr'], [0.04] * int(low.sum()),
                           transform=ax.get_xaxis_transform(), marker='D', s=30,
                           facecolors='none', edgecolors='navy', lw=1.2,
                           zorder=4, clip_on=False)
            st = t['low_sims']
            on = st & (t['mean_osr'] > 0)
            ax.scatter(t.loc[on, 'nsr'], t.loc[on, 'mean_osr'], marker='x',
                       s=120, color='crimson', lw=2, zorder=5)
            if (st & ~on).any():
                ax.scatter(t.loc[st & ~on, 'nsr'], [0.04] * int((st & ~on).sum()),
                           transform=ax.get_xaxis_transform(), marker='x',
                           s=120, color='crimson', lw=2, zorder=5, clip_on=False)
            sat = t['saturated']
            ax.scatter(t.loc[sat, 'nsr'], t.loc[sat, 'mean_osr'], s=200,
                       facecolors='none', edgecolors='darkorange', lw=1.8,
                       zorder=5)
        if pf['fit'] is not None:
            xr = pf['rows']['nsr']
            xv = np.geomspace(xr.min(), xr.max(), 200)
            yv = np.asarray(pf['fit'].eval(x=xv), float)
            ok = np.isfinite(yv) & (yv > 0)
            ax.plot(xv[ok], yv[ok], color='tab:orange', lw=2, zorder=3)
        if pf['ok']:
            ax.plot(pf['nsr'], target, marker='*', ms=16, color='tab:orange',
                    mec='black', zorder=6)
            xs.append(pf['nsr'])
        if final is not None and r is rows[-1]:
            ax.axvspan(final['min'], final['max'], facecolor='none',
                       edgecolor='purple', hatch='//', lw=1.2, zorder=1)
            xs += [final['min'], final['max']]
        n_nodes = len(t) if not t.empty else 0
        n_seeds = int(t['n_seeds'].max()) if not t.empty else args.n_seeds
        ax.set_title(f"loop {r['loop']}: {n_nodes} sweep points x {n_seeds} seeds\n"
                     f"next: {r['action']}", fontsize=10)
        note = "fit: " + pf['how'] + (
            f"; crosses target at NSR {pf['nsr']:.3g}" if pf['ok'] else "")
        if hidden:
            note += f"; {hidden} seed(s) with OSR <= 0 not shown"
        ax.set_xlabel(nsr_param + "\n" + textwrap.fill(note, 52), fontsize=8)
        ax.grid(True, alpha=0.3, which='both')
    ax0 = axes[0][0]
    ax0.set_xscale('log')
    ax0.set_yscale('log')
    ys = [y for y in ys if y > 0 and np.isfinite(y)]
    ax0.set_ylim(min(ys) / 2, max(ys) * 2)
    ax0.set_xlim(min(xs) / 1.5, max(xs) * 1.5)
    ax0.set_ylabel("OSR, " + ("intra-host clock" if stage == 1 else
                              "global clock (standard)"), fontsize=10)
    rng_txt = (f"final range {final['min']:.3g} .. {final['max']:.3g} "
               f"({final['span']:.2f} orders)" if final else "no final range")
    fig.suptitle(
        f"NSR range finder, auto calibration -- stage {stage} "
        f"({'cal_1' if stage == 1 else 'cal_2'}), group {label}\n"
        + textwrap.fill(pop, 130) + f"\nstatus: {status}; {rng_txt}",
        fontsize=10)
    handles = [
        Line2D([], [], ls='', marker='o', ms=4, color='tab:blue', alpha=0.6,
               label='seed OSR (passed min_seq/min_len)'),
        Line2D([], [], ls='', marker='v', ms=5, mfc='none', mec='0.45',
               label='seed dropped by min_seq/min_len (not in mean/fit)'),
        Line2D([], [], color='navy', marker='D', ms=5, label='sweep point mean OSR'),
        Line2D([], [], ls='', marker='D', ms=5, mfc='none', mec='navy',
               label='sweep point mean OSR <= 0 (at the bottom)'),
        Line2D([], [], ls='', marker='x', ms=9, mew=2, color='crimson',
               label=f'low-sims OSR point (yield < {args.min_yield:g}; at the '
                     'bottom if no mean)'),
        Line2D([], [], ls='', marker='o', ms=11, mfc='none', mec='darkorange',
               mew=1.8, label=f'saturated OSR point (d > {SATURATION_D:g})'),
        Line2D([], [], color='0.35', ls=':', label='window probed this loop'),
        Patch(color='tab:green', alpha=0.18,
              label='OSR tuning window found this loop'),
        Line2D([], [], color='black', ls='--', label=f'target OSR {target:g}'),
        Line2D([], [], color='tab:orange', lw=2, marker='*', ms=12, mec='black',
               label=f'pipeline fit ({args.model}), usable sweep points; '
                     '* = target crossing'),
        Patch(facecolor='none', edgecolor='purple', hatch='//',
              label='final recommended range (last loop)'),
    ]
    fig.legend(handles=handles, loc='outside lower center', ncol=2 if n <= 2 else 3,
               fontsize=8)
    safe = "".join(c if c.isalnum() or c in '_.+-' else '_' for c in label)
    os.makedirs(plots_dir, exist_ok=True)
    path = os.path.join(plots_dir, f"{EXP_NAME}_s{stage}_zoom_#{args.test_n}_"
                                   f"{safe}_loops.png")
    fig.savefig(path, dpi=150)
    plt.close(fig)
    print(f"Per-loop plot saved to: {path}")
    return path


def _finish_plot(ax, target, nsr_param, stem, title, plots_dir=None):
    ax.axhline(target, color='black', linestyle='--', linewidth=1.5,
               label=f'target {target:g}')
    if len(ax.lines) > 1:
        ax.set_xscale('log')
        ax.set_yscale('log')
    else:
        ax.text(0.5, 0.5, 'no measurable OSR at any sweep point',
                ha='center', va='center', transform=ax.transAxes)
    ax.set_xlabel(nsr_param)
    ax.set_ylabel("mean observed substitution rate")
    ax.set_title(f"{title} ({stem})\nx = low-sims, o = saturated, "
                 "band = recommended range")
    ax.legend(fontsize=8)
    ax.grid(True, alpha=0.3, which='both')
    plt.tight_layout()
    plots_dir = plots_dir or dm.get_experiment_plots_dir(stem)
    os.makedirs(plots_dir, exist_ok=True)
    path = os.path.join(plots_dir, f"{stem}_nsr_range_finder.png")
    plt.savefig(path, dpi=200)
    plt.close()
    print(f"Plot saved to: {path}")
    return path


def paste_lines(stage_results):
    """The recommended ranges, in the settings file's format."""
    out = []
    for r in stage_results:
        values = list(r['recommendations'].values())
        if not values:
            out.append(f"  {r['range_key']}: no recommendation")
            continue
        lo, hi = min(v[0] for v in values), max(v[1] for v in values)
        steps = r.get('steps') or NSR_RANGES['cal_long' if r['range_key'].startswith('cal_1')
                                             else 'cal_std']['steps']
        cover = (f"   # covers {', '.join(sorted(r['recommendations']))}"
                 if len(values) > 1 else '')
        out.append(f'  {r["range_key"]}: {json.dumps({"min": float(f"{lo:.3g}"), "max": float(f"{hi:.3g}"), "steps": steps})}{cover}')
        for w in (r.get('combined') or {}).get('warnings', []):
            out.append(f"    WARNING: {w}")
    return out


def loop_csv_rows(stage_results):
    rows = []
    for r in stage_results:
        for p in r.get('rows', []):
            tw = p['tuning_window']
            base = {'stage': r['stage'], 'loop': p['loop'], 'group': p['group'],
                    'experiment': p['experiment'], 'range_min': p['window'][0],
                    'range_max': p['window'][1],
                    'tuning_window_lo': tw['lo'] if tw else np.nan,
                    'tuning_window_hi': tw['hi'] if tw else np.nan,
                    'action': p['action'], 'reason': p['reason']}
            if p['table'].empty:
                rows.append(base)
            for _, n in p['table'].iterrows():
                rows.append(dict(base, nsr=n['nsr'], mean_osr=n['mean_osr'],
                                 n_ok=n['n_ok'], n_seeds=n['n_seeds'],
                                 yield_=n['yield'], d=n['d'],
                                 low_sims=n['low_sims'], saturated=n['saturated']))
    return pd.DataFrame(rows).rename(columns={'yield_': 'yield'})


def test_tag(s):
    """A test number or a launch stamp; it ends up in experiment names after `#`."""
    if not re.fullmatch(r"\d+|\d{8}-\d{4}(-\d+)?", s):
        raise argparse.ArgumentTypeError(f"not a test number or stamp: {s!r}")
    return s


def write_artifacts(test_n, stage_results):
    """One recap covering every stage run, zipped with each stage's plot."""
    recap = []
    for r in stage_results:
        recap.extend(r['recap'])
    recap.append(f"--- paste into the settings file ({SETTINGS_PATH}) ---")
    recap.extend(paste_lines(stage_results))
    recap.append("")

    recap_dir = os.path.join(dm.get_data_dir(), "tests")
    os.makedirs(recap_dir, exist_ok=True)
    recap_path = os.path.join(recap_dir, f"test_nsr_range_out_#{test_n}.txt")
    with open(recap_path, "w") as f:
        f.write("\n".join(recap))
    print("\n" + "\n".join(recap[-(len(stage_results) + 6):]))
    print(f"\nRecap written to: {recap_path}")

    csv_path = None
    if any(r.get('rows') for r in stage_results):
        csv_path = os.path.join(recap_dir, f"test_nsr_range_loops_#{test_n}.csv")
        loop_csv_rows(stage_results).to_csv(csv_path, index=False)
        print(f"Per-loop table written to: {csv_path}")

    zip_path = os.path.join(dm.get_data_dir(),
                            f"{EXP_NAME}_#{test_n}_artifacts.zip")
    with zipfile.ZipFile(zip_path, "w", zipfile.ZIP_DEFLATED) as zf:
        for p in (recap_path, csv_path):
            if p:
                zf.write(p, arcname=os.path.basename(p))
        for r in stage_results:
            for pp in [r['plot_path'], *r.get('plot_paths', [])]:
                if pp and os.path.isfile(pp):
                    zf.write(pp, arcname=os.path.basename(pp))
    print(f"Artifacts zipped to: {zip_path}")
    return recap_path, zip_path


def main():
    sl = SETTINGS["slurm"]
    parser = argparse.ArgumentParser(
        description="HPC test: find the NSR sweep ranges for cal_1 and "
                    "cal_2. Runs both stages by default; they are independent.")
    parser.add_argument('test_n', type=test_tag,
                        help="test number, or a stamp YYYYMMDD-HHMM[-k] (run_nsr_range_finder.sh's default)")
    parser.add_argument('--settings', type=str, default=None,
                        help="Experiment settings file (default: "
                             f"${es.SETTINGS_ENV} or {os.path.basename(es.DEFAULT_SETTINGS)}).")
    parser.add_argument('--stage', type=str, default='both',
                        choices=['both', '1', '2'])
    parser.add_argument('--runner', type=str, default='slurm',
                        choices=['serial', 'multiprocessing', 'slurm'])
    parser.add_argument('--scenario', type=str, default=None,
                        help="Stage 1 cohorts: 'all', or comma-separated "
                             f"scenario names. Default {DEFAULT_SCENARIO}; "
                             "'all' with --auto.")
    parser.add_argument('--n-seeds', type=int, default=DEFAULT_SEEDS)
    parser.add_argument('--nsr-min', type=float, default=DEFAULT_NSR_MIN)
    parser.add_argument('--nsr-max', type=float, default=DEFAULT_NSR_MAX)
    parser.add_argument('--steps', type=int, default=DEFAULT_STEPS,
                        help="Sweep points per probe (per loop with --auto).")
    parser.add_argument('--auto', action='store_true',
                        help="Auto calibration: range-finder loops, each "
                             "re-centred on the last OSR tuning window.")
    parser.add_argument('--max-loops', type=int, default=DEFAULT_MAX_LOOPS)
    parser.add_argument('--wide-orders', type=float, default=DEFAULT_WIDE_ORDERS,
                        help="Loop 1 width in orders of magnitude, centred on "
                             "the settings file's range.")
    parser.add_argument('--start-min', type=float, default=None,
                        help="Loop 1 window instead (needs --stage 1 or 2).")
    parser.add_argument('--start-max', type=float, default=None)
    parser.add_argument('--dry-run', action='store_true',
                        help="Print each stage's first probe; run nothing.")
    parser.add_argument('--population-size', type=int, default=None,
                        help="Override; default is the stage's own value.")
    parser.add_argument('--infected-at-start', type=int, default=None,
                        help="Override; default is the stage's own value.")
    parser.add_argument('--final-time', type=int, default=None,
                        help="Override every group's window; default is each "
                             "stage's (and each cal_1 cohort's) own.")
    parser.add_argument('--target-osr-std', type=float,
                        default=SETTINGS['targets']['osr_std'])
    parser.add_argument('--target-osr-long', type=float,
                        default=SETTINGS['targets']['osr_long'])
    parser.add_argument('--model', type=str, default='exp',
                        choices=['lin', 'log', 'exp', 'tan'],
                        help="Fit model (cal_1/cal_2's default: exp). Manual "
                             "calibration: inverts stage 1's probe into an "
                             "NSR_long; auto calibration: "
                             "the fit drawn on every per-loop plot.")
    parser.add_argument('--consensus', type=str, default=SETTINGS['consensus'],
                        choices=list(es.CONSENSUS_MODES))
    parser.add_argument('--ih-virus-emergence-rate', type=float,
                        default=USER_FIXED_PARAMS['IH_virus_emergence_rate'])
    parser.add_argument('--min-seq', type=int, default=30)
    parser.add_argument('--min-len', type=int, default=100)
    parser.add_argument('--min-yield', type=float, default=0.25,
                        help="Min share of seeds a sweep point must keep to be usable.")
    add_slurm_resource_args(parser)
    parser.set_defaults(slurm_mem=sl["mem"],
                        slurm_time=sl["time"] or os.environ["SIMPLICITY_SLURM_TIME"])
    parser.add_argument('--slurm-mem-stage2', type=str,
                        default=sl["mem_cal2"] or sl["mem"],
                        help="Per-task SLURM memory for stage 2 (default: the "
                             "settings file's slurm.mem_cal2, else slurm.mem).")
    args = parser.parse_args()

    if args.settings and os.path.abspath(args.settings) != SETTINGS_PATH:
        raise SystemExit(f"--settings {args.settings} was not loaded "
                         f"(the config read {SETTINGS_PATH})")
    if args.scenario is None:
        args.scenario = 'all' if args.auto else DEFAULT_SCENARIO
    stages = [1, 2] if args.stage == 'both' else [int(args.stage)]
    if (args.start_min is None) != (args.start_max is None):
        raise SystemExit("--start-min and --start-max go together")
    if args.start_min is not None and len(stages) > 1:
        raise SystemExit("--start-min/--start-max need --stage 1 or --stage 2")
    if args.auto and args.steps < 5:
        # OSR tuning window + one spacing each side is 3 spacings: narrower
        # only at 5+
        raise SystemExit("--auto needs --steps >= 5")

    sp = sm.read_standard_parameters_values()
    # before any builder runs: make_settings reads the walltime for max_runtime
    set_slurm_resource_env(args.slurm_mem, args.slurm_time)
    # calibration reads four outputs; dm.skipped_outputs() raises if undeclared
    set_calibration_output_env()

    print("\n#########################################################")
    print(f" NSR range finder, test #{args.test_n} -- "
          + (f"auto calibration, up to {args.max_loops} loops" if args.auto
             else "manual calibration") + f", stages {stages}")
    print(f" settings: {SETTINGS_PATH}")
    print(f" {args.n_seeds} seeds/sweep point, {args.steps} sweep points"
          + ("" if args.auto else f" over {args.nsr_min:g}..{args.nsr_max:g}"))
    print(" population: the stage's own" if not stage_overrides(args) else
          f" population OVERRIDES: {stage_overrides(args)}")
    print("#########################################################")

    if args.dry_run:
        for stage in stages:
            dry_run(stage, args, sp)
        return
    run = run_zoom_stage if args.auto else run_stage
    write_artifacts(args.test_n, [run(stage, args, sp) for stage in stages])


if __name__ == "__main__":
    main()
