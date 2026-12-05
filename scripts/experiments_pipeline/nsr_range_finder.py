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
# NSR range finder (GLOSSARY.md: auto calibration, range-finder loop, OSR
# tuning window, low-sims OSR point, saturated OSR point).
# ----------------------------------------------------------------------------
# One module for the pipeline's auto calibration (impact_long_shedders_cal_1 /
# _cal_2 --auto) and tests/test_nsr_range_finder.py, so both run the same
# window finding, zoom, convergence and gates. Every group loops on its own
# range and stops on its own; nothing here merges two groups' ranges.
# Loop settings come from the config's builders; stage 1 measures through
# evolutionary_rate.extract_ih_regression_data, as cal_1's fit does.
# ============================================================================

import json
import os
import sys
import textwrap
import time

import matplotlib
matplotlib.use("Agg")  # headless / cluster-safe
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

import simplicity.dir_manager as dm
import simplicity.output_manager as om
import simplicity.settings_manager as sm
import simplicity.tuning.evolutionary_rate as er
import simplicity.tuning.ih_clock_store as ics

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import experiment_settings as es                                     # noqa: E402
import impact_long_shedders_config as cfg                            # noqa: E402
from experiment_script_runner import run_experiment_phase_script     # noqa: E402

SATURATION_D = 0.1        # subs/site past which raw Hamming saturates
FINAL_ORDERS = 1.0        # the recommended range spans one order of magnitude
DEFAULT_MIN_YIELD = 0.25
MIN_LOOP_STEPS = es.AUTO_MIN_STEPS
initial_window = cfg.initial_window

STAGES = {
    1: dict(cal='cal_1', nsr_param='nucleotide_substitution_rate_long',
            clock='intra-host clock', range_key='cal_1.nsr_long_groups'),
    2: dict(cal='cal_2', nsr_param='nucleotide_substitution_rate',
            clock='global clock, standard individuals only', range_key='cal_2.nsr_std'),
}


# =============================================================================
# GROUPS -- labels, ranges, saturation windows, settings
# =============================================================================
def stage_ranges(stage, sp):
    """{label: NSR range} as the settings give them: cal_1 per group
    (cfg.cal1_ranges), cal_2 its single standard_only range."""
    if stage == 2:
        return {cfg.CAL2_GROUP_NAME: dict(cfg.NSR_RANGES['cal_std'])}
    by_pair = cfg.cal1_ranges(sp)
    return {l: by_pair[p] for l, p in cfg.cal1_group_labels(sp).items()}


def saturation_windows(stage, sp, labels):
    """{label: days}: one infection for cal_1 (intra-host divergence
    accumulates over one infection), the simulated window for cal_2."""
    if stage == 2:
        return {l: float(cfg.CAL2_FINAL_TIME) for l in labels}
    pairs = cfg.cal1_group_labels(sp)
    return {l: pairs[l][0] + cfg.phase_offset(sp) for l in labels}


def base_group(stage, label):
    """The stage's own group name for one label."""
    return cfg.calib_long_group(label) if stage == 1 else cfg.calib_std_group()


def loop_group(loop_n, group):
    return f"loop{loop_n}__{group}"


def loop_settings(stage, windows, steps, seeds, overrides=None, rename=None, **build):
    """settings_func for one range-finder loop, from the stage's own builder:
    one group per label in `windows` ({label: (lo, hi)}), each over its own
    range. `overrides` replace fixed parameters (final_time every group's);
    `rename` maps the builder's group name to this loop's. `build` goes to
    build_cal1_settings / build_cal2_settings (R, ih_virus_emergence_rate,
    consensus)."""
    overrides = overrides or {}
    rng = lambda w: {'min': w[0], 'max': w[1], 'steps': steps}

    def make():
        if stage == 1:
            sp = sm.read_standard_parameters_values()
            pairs = cfg.cal1_group_labels(sp)
            unknown = sorted(set(windows) - set(pairs))
            if unknown:
                raise SystemExit(f"no cal_1 group {unknown}; the groups are {sorted(pairs)}")
            any_w = next(iter(windows.values()))
            varying, fixed, n = cfg.build_cal1_settings(
                seeds, {p: rng(windows.get(l, any_w)) for l, p in pairs.items()}, **build)()
            keep = {base_group(1, l) for l in windows}
            groups = [g for g in varying['_scenario_groups'] if g['name'] in keep]
        else:
            varying, fixed, n = cfg.build_cal2_settings(
                seeds, rng(windows[cfg.CAL2_GROUP_NAME]), **build)()
            groups = varying['_scenario_groups']
        ft = {'final_time': overrides['final_time']} if 'final_time' in overrides else {}
        groups = [dict(g, **ft, name=rename(g['name']) if rename else g['name'])
                  for g in groups]
        return {'_scenario_groups': groups}, dict(fixed, **overrides), n

    return make


POP_KEYS = ('population_size', 'infected_individuals_at_start', 'R', 'R_long')
SWITCH_KEYS = ('R_after_switch', 'R_switch_threshold',
               'R_long_after_switch', 'R_long_switch_threshold')


def population_lines(settings_func, names):
    """{label: the population each group ran with}; `names` is {label: group
    name in settings_func}."""
    varying, fixed, _ = settings_func()
    by_name = {v: l for l, v in names.items()}
    out = {}
    for g in varying['_scenario_groups']:
        label = by_name.get(g['name'])
        if label is None:
            continue
        v = dict(fixed, **g)
        parts = [f"{k} {v[k]}" for k in POP_KEYS if v.get(k) is not None]
        sw = [f"{k} {v[k]}" for k in SWITCH_KEYS if v.get(k) is not None]
        out[label] = ", ".join(parts + (sw or ['no R switch']))
    return out


def context_lines(settings_func, overrides=None):
    """The population a loop ran with, from the built settings."""
    varying, fixed, _ = settings_func()
    o = overrides or {}
    lines = [f"settings file: {cfg.SETTINGS_PATH}",
             "population overrides: " + (", ".join(f"{k}={v}" for k, v in o.items())
                                         if o else "none (the stage's own values)")]
    lines += [f"  {k}: {v}" for k, v in fixed.items()]
    lines += [f"  {g['name']}: final_time {g['final_time']}"
              for g in varying['_scenario_groups'] if 'final_time' in g]
    return lines


# =============================================================================
# MEASUREMENT -- each stage measures its own clock
# =============================================================================
IH_TALLY = {}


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
    x, y, n = ics.ih_clock_runs(ssod, IH_TALLY)
    if not n.sum():
        return None, 'no intra-host points'
    return ics.slope(x, y, n), 'ok'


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
            x, y, n = ics.ih_clock_runs(ssod, IH_TALLY)
            if n.sum() < 2 or not (x > 0).any():
                return None
            osr = ics.slope(x, y, n)
            return osr if np.isfinite(osr) else None
        pts = om.read_sequencing_data_regression(ssod)
        pts = pts[pts['individual_type'] == 'standard']
        if len(pts) < 2:
            return None
        osr = float(er.tempest_regression(pts).coef_[0])
        return osr if np.isfinite(osr) else None
    except Exception:
        return None


def collect_points(experiment, stage, groups, min_seq, min_len):
    """Per-surviving-seed OSR rows and seeds attempted per sweep point (with
    the ungated OSR of each seed the gate dropped), for the groups in
    `groups` ({label: group name in `experiment`}) only."""
    measure = measure_stage1 if stage == 1 else measure_stage2
    nsr_param = STAGES[stage]['nsr_param']
    points, attempts = [], []
    sods = [(label, sod, dm.get_seeded_simulation_output_dirs(sod))
            for label, group in groups.items()
            for sod in dm.get_simulation_output_dirs(experiment, group=group)]
    n_sims, t0 = sum(len(x[2]) for x in sods), time.time()
    IH_TALLY.clear()
    cfg.progress(f"reading {n_sims} simulations' {STAGES[stage]['clock']} ...")
    for label, sod, seeded_dirs in sods:
        nsr_val = float(sm.get_parameter_value_from_simulation_output_dir(sod, nsr_param))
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
                points.append({'group': label, 'nsr': nsr_val,
                               'observed_substitution_rate': osr})
            else:
                reasons[reason] = reasons.get(reason, 0) + 1
                if reason in GATED_REASONS:
                    g = ungated_osr(stage, ssod)
                    if g is not None:
                        gated.append(g)
        attempts.append({'group': label, 'nsr': nsr_val, 'n_seeds': len(seeded_dirs),
                         'reasons': reasons, 'gated_osr': gated})
    src = (f" ({IH_TALLY.get('stored', 0)} from {ics.FILENAME}, "
           f"{IH_TALLY.get('computed', 0)} recomputed)" if IH_TALLY else "")
    cfg.progress(f"read {n_sims} simulations in {time.time() - t0:.0f} s{src}")
    return pd.DataFrame(points), pd.DataFrame(attempts)


def of_group(df, label):
    return df[df['group'] == label] if not df.empty else df


def node_table(points_df, attempts_df, label):
    """Mean OSR / surviving seeds / seeds attempted, per sweep point."""
    att = of_group(attempts_df, label)
    if att.empty:
        return pd.DataFrame()
    pts = of_group(points_df, label)
    rows = []
    for _, a in att.iterrows():
        sub = pts[np.isclose(pts['nsr'], a['nsr'])] if not pts.empty else pts
        rows.append({'nsr': a['nsr'],
                     'mean_osr': float(sub['observed_substitution_rate'].mean())
                                 if len(sub) else np.nan,
                     'n_ok': len(sub), 'n_seeds': int(a['n_seeds']),
                     'reasons': a.get('reasons') or {}})
    return pd.DataFrame(rows)


# =============================================================================
# SWEEP-POINT CLASSIFICATION, OSR TUNING WINDOW, LOOPS -- pure, unit-tested
# without simulations (tests/test_nsr_range_zoom_logic.py)
# =============================================================================
def annotate(nodes, window_days, min_yield):
    """Sweep-point table sorted by NSR, with yield, d and the low_sims /
    saturated / usable flags. d comes from the MEASURED rate, not NSR x days:
    the two disagree by ~100x, so the input rate would misplace saturation."""
    df = nodes.sort_values('nsr').reset_index(drop=True)
    df['yield'] = df['n_ok'] / df['n_seeds'].replace(0, np.nan)
    df['d'] = df['mean_osr'] * window_days / 365.25
    df['saturated'] = (df['d'] > SATURATION_D).fillna(False).astype(bool)
    df['low_sims'] = (~(df['yield'] >= min_yield) | df['mean_osr'].isna()).astype(bool)
    df['usable'] = ~df['saturated'] & ~df['low_sims']
    return df


def find_tuning_window(df, target):
    """OSR tuning window for `target` over the usable sweep points of an
    annotated table: the first to last crossing between NSR-adjacent usable
    points, so noise that crosses twice widens the window instead of picking
    one side. Returns (OSR tuning window or None, side): side is 'none' with
    no usable point, 'above' / 'below' when every usable point is above /
    below the target."""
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
    """OSR tuning window for `target`, clipped to usable sweep points."""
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
        if df['low_sims'].all():
            return {'action': 'stop', 'window': None, 'tuning_window': None,
                    'no_data': True, 'reason': 'every sweep point is a low-sims OSR point'}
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
        # anchored on the extreme usable point, so low-sims OSR points past it
        # are probed again rather than skipped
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
    to the usable sweep points nearest any low-sims or saturated OSR point of
    `history` (every loop's annotated rows). Returns {'min', 'max', 'span',
    'notes'}."""
    lo, hi = tuning_window['lo'], tuning_window['hi']
    notes = []
    if hi / lo > 10 ** orders:
        rmin, rmax = lo, hi
        notes.append(f"OSR tuning window itself spans {np.log10(hi / lo):.2f} orders")
    else:
        rmin = np.sqrt(lo * hi) / 10 ** (orders / 2)
        rmax = rmin * 10 ** orders
    usable = history.loc[history['usable'], 'nsr']
    bad = history.loc[~history['usable'], 'nsr']
    bad_above = bad[bad > hi]
    if len(bad_above) and bad_above.min() <= rmax:
        cap = float(usable[(usable >= hi) & (usable < bad_above.min())].max())
        notes.append(f"max clipped to {cap:.4g}: sweep point {bad_above.min():.4g} "
                     f"is a low-sims or saturated OSR point")
        rmax = cap
    bad_below = bad[bad < lo]
    if len(bad_below) and bad_below.max() >= rmin:
        floor = float(usable[(usable <= lo) & (usable > bad_below.max())].min())
        notes.append(f"min clipped to {floor:.4g}: sweep point {bad_below.max():.4g} "
                     f"is a low-sims or saturated OSR point")
        rmin = floor
    inside = bad[(bad > lo) & (bad < hi)]
    if len(inside):
        notes.append(f"{len(inside)} unusable sweep point(s) inside the OSR tuning window")
    return {'min': rmin, 'max': rmax, 'span': float(np.log10(rmax / rmin)), 'notes': notes}


def zoom_state(start):
    return {'active': True, 'window': tuple(start), 'prev': None,
            'tuning_window': None, 'status': None, 'history': []}


def zoom_advance(st, df, target, steps, window_days, loop_n):
    """One loop of one group: record `df` (annotated, or empty for no
    output), decide, move the window. Returns the per-loop row."""
    probed = st['window']
    if df.empty:
        dec = {'action': 'stop', 'window': None, 'tuning_window': None,
               'no_data': True, 'reason': 'no simulation output'}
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
        st['no_data'] = dec.get('no_data', False)
    else:
        st['prev'], st['window'] = b, dec['window']
    return {'loop': loop_n, 'window': probed, 'table': df, 'tuning_window': b,
            'action': 'converged' if done else dec['action'], 'reason': dec['reason']}


def zoom_finish(st):
    """Final range for one group, or None; sets the status of a group that
    ran out of loops."""
    if st['active']:
        st['active'] = False
        st['status'] = 'max loops reached, OSR tuning window NOT confirmed'
    if st['tuning_window'] is None:
        return None
    return final_range(st['tuning_window'], pd.concat(st['history'], ignore_index=True))


def probe_fit(points, nsr_param, target, model_type):
    """cal_1/cal_2's fit+invert over one probe's per-seed rows: hard-floor
    outliers dropped per sweep point (om.detect_sod_outliers), then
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
    # falls back to column 0 when it is missing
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


def calibrated_nsr_from_probe(group_points, nsr_param, target, rec, model_type):
    """Fit+invert as cal_1 does, sanity-checked: a probe has few sweep points,
    so an extrapolated answer is labelled and an unusable fit falls back to
    the OSR tuning window. Returns (value, how)."""
    pf = probe_fit(group_points, nsr_param, target, model_type)
    if pf['ok']:
        return pf['nsr'], pf['how']
    print(f"  [probe {pf['how']}]")
    if rec['ok']:
        return float(np.sqrt(rec['lo'] * rec['hi'])), \
            "geometric mean of the OSR tuning window (fit unusable)"
    closest = group_points.groupby('nsr')['observed_substitution_rate'].mean()
    return (float((closest - target).abs().idxmin()),
            "sweep point with mean OSR closest to target (no OSR tuning window, fit unusable)")


def loop_fit(row, nsr_param, target, model_type):
    """probe_fit over one loop's seeds at its usable sweep points."""
    t, pts = row['table'], row['points']
    usable = t.loc[t['usable'], 'nsr'].to_numpy() if not t.empty else []
    if len(usable) < 2 or pts.empty:
        return {'fit': None, 'nsr': None, 'ok': False, 'rows': pd.DataFrame(),
                'how': f"fit unusable: {len(usable)} usable sweep point(s), needs 2"}
    keep = pts['nsr'].apply(lambda n: bool(np.isclose(n, usable).any()))
    return probe_fit(pts[keep], nsr_param, target, model_type)


def run_loops(stage, starts, windows_d, target, dispatch, steps, max_loops,
              min_seq, min_len, min_yield=DEFAULT_MIN_YIELD, model='exp'):
    """Range-finder loops, every group on its own range. `starts` is
    {label: (lo, hi)} for loop 1, `windows_d` {label: saturation window in
    days}. dispatch(loop_n, {label: (lo, hi)}) runs that loop's simulations
    for the groups still looping and returns (experiment, {label: group}).
    A group that converges or stops is left out of every later loop.
    Returns {'rows', 'state', 'finals'}."""
    if steps < MIN_LOOP_STEPS:
        raise ValueError(f"range-finder loops need >= {MIN_LOOP_STEPS} sweep points, got {steps}")
    nsr_param = STAGES[stage]['nsr_param']
    state = {l: zoom_state(starts[l]) for l in starts}
    rows = []
    for p in range(1, max_loops + 1):
        active = [l for l in starts if state[l]['active']]
        if not active:
            break
        cfg.progress(f"{STAGES[stage]['cal']} range-finder loop {p}/{max_loops}: {', '.join(active)}")
        print(f"\n--- stage {stage} range-finder loop {p} ---")
        for l in active:
            w = state[l]['window']
            print(f"  {l:20s} {w[0]:.4g} .. {w[1]:.4g}")
        experiment, groups = dispatch(p, {l: state[l]['window'] for l in active})
        points, attempts = collect_points(experiment, stage, groups, min_seq, min_len)
        for l in active:
            nodes = node_table(points, attempts, l)
            df = annotate(nodes, windows_d[l], min_yield) if not nodes.empty else pd.DataFrame()
            row = zoom_advance(state[l], df, target, steps, windows_d[l], p)
            row.update(group=l, experiment=experiment, points=of_group(points, l),
                       attempts=of_group(attempts, l))
            row['fit'] = loop_fit(row, nsr_param, target, model)
            rows.append(row)
            print(f"  {l:20s} {row['action']}: {row['reason']}")
        cfg.progress(f"{STAGES[stage]['cal']} loop {p} done: "
                     + ", ".join(f"{r['group']} {r['action']}" for r in rows if r['loop'] == p))
    finals = {l: f for l in starts if (f := zoom_finish(state[l])) is not None}
    return {'rows': rows, 'state': state, 'finals': finals}


def recommended(finals, steps):
    """{label: {'min', 'max', 'steps'}} at 3 significant figures, the range
    swept and the one recorded being the same numbers. `steps` is {label: n}."""
    r3 = lambda x: float(f"{x:.3g}")
    return {l: {'min': r3(f['min']), 'max': r3(f['max']), 'steps': int(steps[l])}
            for l, f in finals.items()}


# =============================================================================
# RECAP, CSV, PLOTS
# =============================================================================
def format_node_table(df):
    lines = [f"    {'NSR':>12s} {'mean OSR':>12s} {'yield':>7s} {'n':>7s} {'subs/site':>10s}"]
    for _, r in df.iterrows():
        osr = "-" if pd.isna(r['mean_osr']) else f"{r['mean_osr']:.6f}"
        d = "-" if pd.isna(r['d']) else f"{r['d']:.3g}"
        flag = ("  SATURATED" if r['saturated'] else "") + ("  LOW-SIMS" if r['low_sims'] else "")
        y = "-" if pd.isna(r['yield']) else f"{r['yield']:.2f}"
        lines.append(f"    {r['nsr']:12.6g} {osr:>12s} {y:>7s} "
                     f"{int(r['n_ok']):3d}/{int(r['n_seeds']):<3d} {d:>10s}{flag}")
        dropped = r.get('reasons') or {}
        if dropped:
            why = ", ".join(f"{n} {k}" for k, n in sorted(dropped.items()))
            lines.append(f"                 dropped: {why}")
    return lines


def loop_recap(result, windows_d, steps, loop_plots):
    """Per group: every loop, its sweep points and fit, the status and the
    recommended range. `steps` is {label: sweep points of that range}."""
    recs = recommended(result['finals'], steps)
    lines = []
    for l in windows_d:
        lines.append(f"--- {l} (saturation window {windows_d[l]:.1f} d) ---")
        for r in (r for r in result['rows'] if r['group'] == l):
            w = r['window']
            lines.append(f"  loop {r['loop']}  {r['experiment']}  range "
                         f"{w[0]:.4g} .. {w[1]:.4g}  -> {r['action']}: {r['reason']}")
            if not r['table'].empty:
                lines.extend(format_node_table(r['table']))
            lines.append(f"    fit over usable sweep points: {r['fit']['how']}"
                         + (f" -> NSR {r['fit']['nsr']:.4g}" if r['fit']['ok'] else ""))
        lines.append(f"  status: {result['state'][l]['status']}")
        if l in loop_plots:
            lines.append(f"  per-loop plot: {loop_plots[l]}")
        if l in recs:
            f = result['finals'][l]
            lines.append(f"  RECOMMENDED: {json.dumps(recs[l])}  ({f['span']:.2f} orders)")
            lines.extend(f"    note: {n}" for n in f['notes'])
        else:
            lines.append("  NO RECOMMENDATION")
        lines.append("")
    return lines


def paste_lines(stage, ranges):
    """`ranges` ({label: range}) in the settings file's shape."""
    if not ranges:
        return [f"  {STAGES[stage]['range_key']}: no recommendation"]
    if stage == 2:
        return [f"  cal_2.nsr_std: {json.dumps(ranges[cfg.CAL2_GROUP_NAME])}"]
    return ['  cal_1.nsr_long_groups: {'] + [
        f'    {json.dumps(l)}: {json.dumps(r)}{"," if i < len(ranges) - 1 else ""}'
        for i, (l, r) in enumerate(ranges.items())] + ['  }']


def loop_csv(stage, rows):
    out = []
    for p in rows:
        tw = p['tuning_window']
        base = {'stage': stage, 'loop': p['loop'], 'group': p['group'],
                'experiment': p['experiment'], 'range_min': p['window'][0],
                'range_max': p['window'][1],
                'tuning_window_lo': tw['lo'] if tw else np.nan,
                'tuning_window_hi': tw['hi'] if tw else np.nan,
                'action': p['action'], 'reason': p['reason']}
        if p['table'].empty:
            out.append(base)
        for _, n in p['table'].iterrows():
            out.append(dict(base, nsr=n['nsr'], mean_osr=n['mean_osr'], n_ok=n['n_ok'],
                            n_seeds=n['n_seeds'], yield_=n['yield'], d=n['d'],
                            low_sims=n['low_sims'], saturated=n['saturated']))
    return pd.DataFrame(out).rename(columns={'yield_': 'yield'})


def plot_nodes(ax, table, label, final, min_yield):
    df = table.dropna(subset=['mean_osr']).sort_values('nsr')
    if df.empty:
        return
    line, = ax.plot(df['nsr'], df['mean_osr'], marker='o', linewidth=1.2, label=label)
    c = line.get_color()
    ax.scatter(df.loc[df['low_sims'], 'nsr'], df.loc[df['low_sims'], 'mean_osr'],
               marker='x', s=90, color=c, zorder=3)
    ax.scatter(df.loc[df['saturated'], 'nsr'], df.loc[df['saturated'], 'mean_osr'],
               facecolors='none', edgecolors=c, s=140, zorder=3)
    if final is not None:
        ax.axvspan(final['min'], final['max'], color=c, alpha=0.12)


def finish_plot(ax, target, nsr_param, stem, title, plots_dir=None):
    ax.axhline(target, color='black', linestyle='--', linewidth=1.5, label=f'target {target:g}')
    if len(ax.lines) > 1:
        ax.set_xscale('log')
        ax.set_yscale('log')
    else:
        ax.text(0.5, 0.5, 'no measurable OSR at any sweep point',
                ha='center', va='center', transform=ax.transAxes)
    ax.set_xlabel(nsr_param)
    ax.set_ylabel("mean observed substitution rate")
    ax.set_title(f"{title} ({stem})\nx = low-sims, o = saturated, band = recommended range")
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


def _jitter(n, rng):
    return 10 ** rng.uniform(-0.015, 0.015, n)


def plot_loops(stage, label, rows, final, status, target, pop, plots_dir, stem,
               n_seeds, min_yield, model):
    """One figure per group, one panel per loop, shared log axes: every seed's
    OSR, sweep-point means, low-sims and saturated OSR points, the window
    probed, the OSR tuning window, the pipeline's fit over the usable sweep
    points, and the final range. Saved as <stem>_<label>_loops.png."""
    from matplotlib.lines import Line2D
    from matplotlib.patches import Patch
    nsr_param = STAGES[stage]['nsr_param']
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
            gx = np.array([nn for nn, g in zip(att['nsr'], att['gated_osr']) for _ in g])
            gy = np.array([v for g in att['gated_osr'] for v in g])
            if len(gy):
                ok = gy > 0
                hidden += int((~ok).sum())
                ax.scatter(gx[ok] * _jitter(ok.sum(), rng), gy[ok], s=18, marker='v',
                           facecolors='none', edgecolors='0.45', lw=0.8, zorder=2)
                ys += list(gy[ok])
        if not t.empty:
            m = t[t['mean_osr'] > 0]
            ax.plot(m['nsr'], m['mean_osr'], color='navy', marker='D', ms=5, lw=1.2, zorder=4)
            ys += list(m['mean_osr'])
            low = t['mean_osr'] <= 0          # off a log axis: drawn at the bottom
            if low.any():
                ax.scatter(t.loc[low, 'nsr'], [0.04] * int(low.sum()),
                           transform=ax.get_xaxis_transform(), marker='D', s=30,
                           facecolors='none', edgecolors='navy', lw=1.2, zorder=4,
                           clip_on=False)
            st = t['low_sims']
            on = st & (t['mean_osr'] > 0)
            ax.scatter(t.loc[on, 'nsr'], t.loc[on, 'mean_osr'], marker='x', s=120,
                       color='crimson', lw=2, zorder=5)
            if (st & ~on).any():
                ax.scatter(t.loc[st & ~on, 'nsr'], [0.04] * int((st & ~on).sum()),
                           transform=ax.get_xaxis_transform(), marker='x', s=120,
                           color='crimson', lw=2, zorder=5, clip_on=False)
            sat = t['saturated']
            ax.scatter(t.loc[sat, 'nsr'], t.loc[sat, 'mean_osr'], s=200, facecolors='none',
                       edgecolors='darkorange', lw=1.8, zorder=5)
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
            ax.axvspan(final['min'], final['max'], facecolor='none', edgecolor='purple',
                       hatch='//', lw=1.2, zorder=1)
            xs += [final['min'], final['max']]
        n_nodes = len(t) if not t.empty else 0
        seeds = int(t['n_seeds'].max()) if not t.empty else n_seeds
        ax.set_title(f"loop {r['loop']}: {n_nodes} sweep points x {seeds} seeds\n"
                     f"next: {r['action']}", fontsize=10)
        note = "fit: " + pf['how'] + (f"; crosses target at NSR {pf['nsr']:.3g}"
                                      if pf['ok'] else "")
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
    ax0.set_ylabel("OSR, " + ("intra-host clock" if stage == 1 else "global clock (standard)"),
                   fontsize=10)
    rng_txt = (f"final range {final['min']:.3g} .. {final['max']:.3g} "
               f"({final['span']:.2f} orders)" if final else "no final range")
    fig.suptitle(f"NSR range finder, auto calibration -- stage {stage} "
                 f"({STAGES[stage]['cal']}), group {label}\n"
                 + textwrap.fill(pop, 130) + f"\nstatus: {status}; {rng_txt}", fontsize=10)
    handles = [
        Line2D([], [], ls='', marker='o', ms=4, color='tab:blue', alpha=0.6,
               label='seed OSR (passed min_seq/min_len)'),
        Line2D([], [], ls='', marker='v', ms=5, mfc='none', mec='0.45',
               label='seed dropped by min_seq/min_len (not in mean/fit)'),
        Line2D([], [], color='navy', marker='D', ms=5, label='sweep point mean OSR'),
        Line2D([], [], ls='', marker='D', ms=5, mfc='none', mec='navy',
               label='sweep point mean OSR <= 0 (at the bottom)'),
        Line2D([], [], ls='', marker='x', ms=9, mew=2, color='crimson',
               label=f'low-sims OSR point (yield < {min_yield:g}; at the bottom if no mean)'),
        Line2D([], [], ls='', marker='o', ms=11, mfc='none', mec='darkorange', mew=1.8,
               label=f'saturated OSR point (d > {SATURATION_D:g})'),
        Line2D([], [], color='0.35', ls=':', label='window probed this loop'),
        Patch(color='tab:green', alpha=0.18, label='OSR tuning window found this loop'),
        Line2D([], [], color='black', ls='--', label=f'target OSR {target:g}'),
        Line2D([], [], color='tab:orange', lw=2, marker='*', ms=12, mec='black',
               label=f'pipeline fit ({model}), usable sweep points; * = target crossing'),
        Patch(facecolor='none', edgecolor='purple', hatch='//',
              label='final recommended range (last loop)'),
    ]
    fig.legend(handles=handles, loc='outside lower center', ncol=2 if n <= 2 else 3, fontsize=8)
    safe = "".join(c if c.isalnum() or c in '_.+-' else '_' for c in label)
    os.makedirs(plots_dir, exist_ok=True)
    path = os.path.join(plots_dir, f"{stem}_{safe}_loops.png")
    fig.savefig(path, dpi=150)
    plt.close(fig)
    print(f"Per-loop plot saved to: {path}")
    return path


def plot_all(stage, result, target, pop, plots_dir, stem, n_seeds, min_yield, model):
    """Every group's per-loop figure and the merged one. A drawing failure is
    reported, not raised: it must not cost a run its recap or its sweep.
    Returns ({label: per-loop plot}, merged plot or None)."""
    loop_plots = {}
    for l in result['state']:
        rows = [r for r in result['rows'] if r['group'] == l]
        if not rows:
            continue
        try:
            loop_plots[l] = plot_loops(stage, l, rows, result['finals'].get(l),
                                       result['state'][l]['status'], target,
                                       (pop or {}).get(l, ''), plots_dir, stem,
                                       n_seeds, min_yield, model)
        except Exception as e:
            plt.close('all')
            print(f"  [per-loop plot for {l} failed: {type(e).__name__}: {e}]")
    merged = None
    try:
        fig, ax = plt.subplots(figsize=(9, 5.5))
        for l, st in result['state'].items():
            if st['history']:
                plot_nodes(ax, pd.concat(st['history'], ignore_index=True), l,
                           result['finals'].get(l), min_yield)
        merged = finish_plot(ax, target, STAGES[stage]['nsr_param'], stem,
                             f"NSR range finder, auto calibration -- stage {stage}", plots_dir)
    except Exception as e:
        plt.close('all')
        print(f"  [merged plot failed: {type(e).__name__}: {e}]")
    return loop_plots, merged


# =============================================================================
# THE PIPELINE'S AUTO CALIBRATION -- one stage, before its real sweep
# =============================================================================
def _has_groups(experiment):
    try:
        return bool(dm.get_groups(experiment))
    except Exception:
        return False


def auto_calibrate(stage, stamp, runner, target, build, min_seq=30, min_len=100,
                   model='exp', auto=None, starts=None):
    """Auto calibration of one stage (GLOSSARY.md), before its real sweep.

    Each group starts from its own settings range widened to
    auto['wide_orders'] orders of magnitude and loops at auto['steps'] sweep
    points x auto['seeds'] seeds until its OSR tuning window is confirmed or
    auto['max_loops']. The loops run in <EXP_NAME>_auto_calibration_#<stamp>,
    one group per (loop, cohort) named loop<k>__<the stage's group>. Returns
    {label: range} for the real sweep: one order of magnitude centred on each
    group's last OSR tuning window, its settings steps; a group without one
    keeps its settings range, with a warning. Per-loop plots, the merged
    plot, the recap and the per-loop CSV go to that experiment's 05_Plots."""
    auto = cfg.AUTO_CALIBRATION if auto is None else auto
    spec = STAGES[stage]
    sp = sm.read_standard_parameters_values()
    starts = stage_ranges(stage, sp) if starts is None else starts
    windows_d = saturation_windows(stage, sp, starts)
    first = {l: initial_window((r['min'], r['max']), auto['wide_orders'])
             for l, r in starts.items()}
    name = cfg.auto_calibration_name()
    numbered = f"{name}_#{stamp}"
    dm.mark_experiment_started(numbered)

    def dispatch(p, windows):
        settings = loop_settings(stage, windows, auto['steps'], auto['seeds'],
                                 rename=lambda g: loop_group(p, g), **build)
        run_experiment_phase_script(runner, stamp, settings, name,
                                    append=_has_groups(numbered))
        return numbered, {l: loop_group(p, base_group(stage, l)) for l in windows}

    print("\n=========================================================")
    print(f" AUTO CALIBRATION, stage {stage} ({spec['cal']}, {spec['clock']}): "
          f"{', '.join(starts)}; up to {auto['max_loops']} range-finder loops of "
          f"{auto['steps']} sweep points x {auto['seeds']} seeds, in {numbered}")
    print("=========================================================")
    result = run_loops(stage, first, windows_d, target, dispatch, auto['steps'],
                       auto['max_loops'], min_seq, min_len, model=model)

    steps = {l: r['steps'] for l, r in starts.items()}
    ranges, warnings, how, no_data = sweep_ranges(starts, result)

    plots_dir = dm.get_experiment_plots_dir(numbered)
    stem = f"{numbered}_{spec['cal']}"
    names = {l: base_group(stage, l) for l in starts}
    probe = loop_settings(stage, first, auto['steps'], auto['seeds'], **build)
    loop_plots, merged = plot_all(stage, result, target, population_lines(probe, names),
                                  plots_dir, stem, auto['seeds'], DEFAULT_MIN_YIELD, model)
    recap = [f"=== AUTO CALIBRATION, stage {stage} ({spec['cal']}, {spec['clock']}): {numbered} ===",
             f"swept: {spec['nsr_param']}   target OSR = {target}",
             f"{auto['steps']} sweep points/loop, {auto['seeds']} seeds/sweep point, "
             f"max {auto['max_loops']} loops; loop 1 spans {auto['wide_orders']:g} orders "
             f"of magnitude around each group's settings range",
             f"gates: min_seq={min_seq}, min_len={min_len}, min_yield={DEFAULT_MIN_YIELD}, "
             f"saturation at d>{SATURATION_D}",
             *[f"  {l}: settings range {r['min']:g} .. {r['max']:g} ({r['steps']} sweep "
               f"points) -> loop 1 {first[l][0]:.4g} .. {first[l][1]:.4g}"
               for l, r in starts.items()],
             *context_lines(probe), "",
             *loop_recap(result, windows_d, steps, loop_plots),
             f"merged plot (every loop, one line per group): {merged}", ""]
    tail = [f"--- the {spec['cal']} sweep, per group ---",
            *[f"  {l}: {ranges[l]['min']:g} .. {ranges[l]['max']:g}, {ranges[l]['steps']} "
              f"sweep points" for l in ranges],
            *[f"  WARNING: {w}" for w in warnings], "",
            "--- in the settings file's shape ---", *paste_lines(stage, ranges), ""]
    recap_path = os.path.join(plots_dir, f"{stem}_recap.txt")
    with open(recap_path, "w") as fh:
        fh.write("\n".join(recap + tail))
    loop_csv(stage, result['rows']).to_csv(os.path.join(plots_dir, f"{stem}_loops.csv"),
                                           index=False)
    print("\n" + "\n".join(tail))
    print(f"Auto calibration recap: {recap_path}")
    if no_data:
        raise RuntimeError(
            f"{spec['cal']} auto calibration: no usable simulation data, so no sweep range "
            f"(recap: {recap_path}):\n  " + "\n  ".join(no_data))
    cfg.progress(f"{spec['cal']} auto calibration done, sweep ranges: " + ", ".join(
        f"{l} {r['min']:g}..{r['max']:g}{how[l]}" for l, r in ranges.items()))
    return ranges


def sweep_ranges(starts, result):
    """(ranges, warnings, {label: progress suffix}, no-data errors) for the
    real sweep. A group without an OSR tuning window keeps its settings range,
    unless its loops stopped for lack of data: then it is an error, with every
    loop's per-sweep-point reasons."""
    found = recommended(result['finals'], {l: r['steps'] for l, r in starts.items()})
    ranges, warnings, how, no_data = {}, [], {}, []
    for l, r in starts.items():
        st = result['state'][l]
        status = st['status']
        if l in found:
            ranges[l] = found[l]
            how[l] = "" if status == 'converged' else " (UNCONFIRMED)"
            if status != 'converged':
                warnings.append(f"{l}: {status}; sweeping the last OSR tuning window's range "
                                f"{found[l]['min']:g} .. {found[l]['max']:g} anyway")
            continue
        ranges[l] = dict(r)
        how[l] = " (FALLBACK: settings range, no OSR tuning window)"
        if not st.get('no_data'):
            warnings.append(f"{l}: no OSR tuning window ({status}); sweeping its settings "
                            f"range {r['min']:g} .. {r['max']:g}")
        else:
            warnings.append(f"{l}: no usable simulation data ({status}); stage stopped")
            why = [f"{l}: {status}"]
            for row in (x for x in result['rows'] if x['group'] == l):
                att = row.get('attempts')
                if att is None or att.empty:
                    why.append(f"  loop {row['loop']}: no simulation output directory")
                    continue
                for _, a in att.sort_values('nsr').iterrows():
                    d = a.get('reasons') or {}
                    why.append(f"  loop {row['loop']} NSR {a['nsr']:.4g}: {int(a['n_seeds'])} seeds"
                               + (f", dropped: " + ", ".join(f"{n} {k}" for k, n in sorted(d.items()))
                                  if d else ""))
            no_data.append("\n  ".join(why))
    return ranges, warnings, how, no_data
