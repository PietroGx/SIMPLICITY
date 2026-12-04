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
# SOT sanity-check: standard vs long-shedder OSR, two clocks
# ----------------------------------------------------------------------------
# One combined figure, one ROW per long-shedder scenario (--scenarios, default
# SOT/HIV_low/HIV_high), 2 columns. Every row shares the same x/y
# limits per column, so scenarios are directly visually comparable.
#
# LEFT column (global clock, primary axis): standard individuals'
#        distance-from-root vs global sequencing time, plus a black "mixed"
#        line fit on ALL individuals pooled together (what unstratified
#        surveillance data would show). Secondary (right-hand) y-axis on the
#        same panel overlays the long-shedder intra-host clock fit (line
#        only, no scatter) against its own target, for a direct side-by-side
#        read of both clocks.
# RIGHT column (intra-host clock): long shedders only, full detail
#        (scatter + fit). Each long shedder sampled every 10 days since its
#        own infection; one point per lineage of its IH_lineages_trajectory
#        present that day (v2.6.18) -- extraction itself lives in
#        simplicity.tuning.evolutionary_rate.extract_ih_regression_data,
#        shared with long_nsr_calibration_plot.py's Stage 1 calibration fit
#        so the two can never again disagree on what "intra-host clock"
#        means:
#          x = d / 365.25, d = 0, 10, 20, ... days       [years]
#          y = hamming_iw(genome(lineage), genome(inherited))
#              / len(reference)                              [subs/site]
#
# Both loaders apply the same final_time/sequence-count gate (--min-len/
# --min-seq, defaults 100/30) cal_2.py's own calibration fits use, so this
# sanity check validates the same population of seeds calibration was
# actually fit on rather than pooling in short/sparse seeds it excluded.
#
# CRITICAL: intra-host lineage names are unique ONLY within a seed folder --
# extract_ih_regression_data resolves genomes strictly within one ssod;
# only the final numeric (x, y) points are pooled across seeds here.
# ============================================================================

import os
import argparse
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")  # headless / cluster-safe
import matplotlib.pyplot as plt

import simplicity.dir_manager as dm
import simplicity.output_manager as om
import simplicity.tuning.evolutionary_rate as er
import simplicity.tuning.ih_clock_store as ics
from impact_long_shedders_config import (
    scenario_output_dirs, scenario_label, sanity_plot_path, sanity_dir_name,
    consensus_of, resolve_stamp, LATEST)
from long_nsr_calibration_plot import (EXPECTED_SEED_SKIPS, record_seed_skip,
                                       format_seed_skips)

# Cohort styling (matches fig1 D/E colors).
COHORT_STYLE = {
    "standard":     {"color": "#3b528b", "label": "Standard"},
    "long_shedder": {"color": "#e41a1c", "label": "Long shedder"},
}


def assert_sanity_writable(stamp, exp_name):
    """The figure lands in <run>/sanity, so the run's own seal covers it.
    This stage is submitted as its own Slurm job and is the one re-run by
    hand against a finished run, which is how it overwrote a sealed one."""
    dm.assert_experiment_writable(sanity_dir_name(stamp,
                                                  consensus_of(exp_name)))


def set_nature_rcparams():
    """Nature-style rcparams (inlined from fig1_save to avoid its deps)."""
    plt.rcParams.update({
        'font.family': 'sans-serif',
        'font.sans-serif': ['Arial', 'Helvetica', 'DejaVu Sans'],
        'font.size': 7,
        'axes.labelsize': 7,
        'xtick.labelsize': 7,
        'ytick.labelsize': 7,
        'legend.fontsize': 7,
        'pdf.fonttype': 42,
        'ps.fonttype': 42,
    })


# ---------------------------------------------------------------------------
# GLOBAL-CLOCK DATA (left subplot)
# ---------------------------------------------------------------------------
def load_regression_data(exp_name, scenario, stamp, min_seq=30, min_len=100):
    """Concatenate sequencing_data_regression across all seeds of the run.
    Applies the same final_time/sequence-count gate cal_2.py's own
    calibration fits use, so this sanity check validates the same
    population of seeds the calibration was actually fit on."""
    experiment_string = scenario_label(exp_name, scenario, stamp)
    sods = scenario_output_dirs(exp_name, scenario, stamp)
    if not sods:
        raise RuntimeError(
            f"No simulation output dirs for '{experiment_string}'.")

    frames = []
    skips = {}
    for sod in sods:
        for ssod in dm.get_seeded_simulation_output_dirs(sod):
            path = os.path.join(ssod, "sequencing_data_regression.csv")
            if not os.path.isfile(path):
                continue
            try:
                final_time = om.read_final_time(ssod)
                df = om.read_sequencing_data_regression(ssod)
            except EXPECTED_SEED_SKIPS as exc:
                record_seed_skip(skips, exc)
                continue
            if df is None or df.empty:
                continue
            if final_time < min_len or len(df) < min_seq:
                continue
            frames.append(df)

    print(f"  [{experiment_string}] global clock: {len(frames)} seeds used, "
          f"{format_seed_skips(skips)}")
    if not frames:
        raise RuntimeError(
            f"No sequencing_data_regression.csv data for '{experiment_string}' "
            f"passed the min_len={min_len}/min_seq={min_seq} filter "
            f"({format_seed_skips(skips)}).")

    combined = pd.concat(frames, ignore_index=True)
    required = {"Sequencing_time", "Distance_from_root", "individual_type"}
    missing = required - set(combined.columns)
    if missing:
        raise KeyError(
            f"sequencing_data_regression.csv missing columns: {missing}.")
    return combined


# ---------------------------------------------------------------------------
# INTRA-HOST-CLOCK DATA (right subplot) -- long shedders only
# ---------------------------------------------------------------------------
# Point extraction itself lives in simplicity.tuning.evolutionary_rate
# (extract_ih_regression_data) -- shared with long_nsr_calibration_plot.py
# so cal_1's calibration fit and this sanity check can never again disagree
# on what "intra-host clock" means (see BACKLOG: they used to -- cal_1 fit
# the population-pooled global-clock methodology by mistake).
def load_intrahost_long_data(exp_name, scenario, stamp, min_seq=30, min_len=100):
    """
    Concatenate genuine intra-host clock points (own founder genome, own-
    infection-relative time -- see extract_ih_regression_data) across
    every seed of this run. Lineage names/genomes are resolved strictly
    within each ssod; only numeric points cross the ssod boundary.

    Applies the same final_time/sequence-count gate as load_regression_data
    (and cal_2.py's own calibration fits) per ssod, before extracting any
    intra-host points from it -- same seed population, different columns.
    """
    experiment_string = scenario_label(exp_name, scenario, stamp)
    sods = scenario_output_dirs(exp_name, scenario, stamp)
    if not sods:
        raise RuntimeError(
            f"No simulation output dirs for '{experiment_string}'.")

    frames = []
    skips = {}
    for sod in sods:
        for ssod in dm.get_seeded_simulation_output_dirs(sod):
            try:
                final_time = om.read_final_time(ssod)
                seq_data = om.read_sequencing_data_regression(ssod)
            except EXPECTED_SEED_SKIPS as exc:
                record_seed_skip(skips, exc)
                continue
            if seq_data is None or final_time < min_len or len(seq_data) < min_seq:
                continue

            try:
                ih_points = ics.ih_regression_data(ssod)
            except EXPECTED_SEED_SKIPS as exc:
                record_seed_skip(skips, exc)
                continue
            if not ih_points.empty:
                frames.append(ih_points)

    print(f"  [{experiment_string}] intra-host clock: {len(frames)} seeds used, "
          f"{format_seed_skips(skips)}")
    if not frames:
        raise RuntimeError(
            f"No intra-host long-shedder points assembled for "
            f"'{experiment_string}' ({format_seed_skips(skips)}).")

    combined = pd.concat(frames, ignore_index=True)
    combined["individual_type"] = "long_shedder"
    return combined


# ---------------------------------------------------------------------------
# SHARED FIT / PLOT HELPERS
# ---------------------------------------------------------------------------
def fit_cohort(df_cohort):
    """Fit tempest regression; return (slope=OSR, r2, x, y)."""
    fitted = er.tempest_regression(df_cohort)
    x = df_cohort["Sequencing_time"].values.reshape(-1, 1)
    y = df_cohort["Distance_from_root"].values
    slope = float(fitted.coef_[0])
    r2 = float(fitted.score(x, y))
    return slope, r2, x.ravel(), y


def plot_cohort(ax, df_cohort, cohort_key, x_max, scatter=True, label_suffix=""):
    """Fitted zero-intercept line for one cohort, with optional scatter.
    Returns (slope, r2)."""
    style = COHORT_STYLE[cohort_key]
    slope, r2, x, y = fit_cohort(df_cohort)

    if scatter:
        if len(x) > 2000:
            idx = np.random.RandomState(42).choice(len(x), 2000, replace=False)
            xs, ys = x[idx], y[idx]
        else:
            xs, ys = x, y
        ax.scatter(xs, ys, s=8, alpha=0.3, color=style["color"],
                   edgecolors="none", zorder=2)

    ax.plot([0, x_max], [0, slope * x_max], color=style["color"],
            linewidth=1.5, zorder=3,
            label=f"{style['label']}{label_suffix}: {slope:.5f} s/s/y (R²={r2:.2f})")
    return slope, r2


def draw_target(ax, target, x_max, color, label):
    ax.plot([0, x_max], [0, target * x_max], color=color, linestyle="--",
            linewidth=1.0, alpha=0.6, zorder=1, label=label)


DEFAULT_LONG_SCENARIOS = ["SOT", "HIV_low", "HIV_high"]


# ---------------------------------------------------------------------------
# MAIN
# ---------------------------------------------------------------------------
def main():
    parser = argparse.ArgumentParser(
        description="SOT sanity-check, one row per long-shedder scenario: "
                    "standard global clock + mixed-population global clock "
                    "(left) vs long-shedder intra-host clock (right, and "
                    "overlaid on the left's secondary axis). All rows share "
                    "the same x/y limits per column for direct comparison.")
    parser.add_argument('--stamp', default=LATEST,
                        help="Experiment stamp, or 'latest' (default).")
    parser.add_argument('--scenarios', type=str,
                        default=",".join(DEFAULT_LONG_SCENARIOS),
                        help="Comma-separated long-shedder scenarios, one row each.")
    parser.add_argument('--exp-name', type=str, default='impact_long_shedders')
    parser.add_argument('--target-osr-std', type=float, default=0.0013)
    parser.add_argument('--target-osr-long', type=float, default=0.00205)
    parser.add_argument('--min-seq', type=int, default=30,
                        help="Same gate cal_2.py's own calibration fits use: "
                            "minimum sequencing_data_regression.csv rows for a "
                            "seed to count.")
    parser.add_argument('--min-len', type=int, default=100,
                        help="Same gate cal_2.py's own calibration fits use: "
                            "minimum final_time for a seed to count.")
    parser.add_argument('--outfile', type=str, default=None)
    args = parser.parse_args()
    args.stamp = resolve_stamp(args.stamp, args.exp_name)

    scenarios = [s.strip() for s in args.scenarios.split(",") if s.strip()]
    if not scenarios:
        raise SystemExit("--scenarios resolved to an empty list.")

    # Refuse a sealed run BEFORE the fits, not after them.
    if not args.outfile:
        assert_sanity_writable(args.stamp, args.exp_name)

    set_nature_rcparams()

    # ---- Pass 1: load every scenario's data up front, to derive shared axis
    # limits across the whole grid before any drawing happens ----
    per_scenario = []
    for scenario in scenarios:
        combined = load_regression_data(args.exp_name, scenario, args.stamp,
                                        min_seq=args.min_seq, min_len=args.min_len)
        # A scenario with no long shedders (control) has no intra-host clock to
        # measure. Include it anyway: it is the reference every elevation in the
        # other rows is measured against, and its left panel is exactly the
        # baseline. Its right panel is drawn empty.
        try:
            intra = load_intrahost_long_data(args.exp_name, scenario, args.stamp,
                                             min_seq=args.min_seq, min_len=args.min_len)
        except RuntimeError as exc:
            print(f"[{scenario}][info] no intra-host long-shedder data "
                  f"({exc}); drawing the global clock only.")
            intra = pd.DataFrame(columns=["Sequencing_time", "Distance_from_root",
                                          "individual_type"])
        per_scenario.append((scenario, combined, intra))

    def _series_max(df, col):
        return df[col].max() if not df.empty else 0.0

    x_left_max = max(max(_series_max(c, "Sequencing_time"),
                         _series_max(i, "Sequencing_time"))
                     for _, c, i in per_scenario)
    x_right_max = max(_series_max(i, "Sequencing_time") for _, _, i in per_scenario)
    if x_right_max <= 0:
        x_right_max = x_left_max

    # One shared y-limit across EVERY axis in the grid (left primary, left
    # secondary/twin, and right column all measure the same quantity --
    # substitutions/site -- so a single common scale makes the whole figure
    # directly comparable, not just within a column).
    y_max_std = max(
        combined[combined["individual_type"] == "standard"]["Distance_from_root"].max()
        if not combined[combined["individual_type"] == "standard"].empty else 0.0
        for _, combined, _ in per_scenario)
    y_max_intra = max(_series_max(i, "Distance_from_root") for _, _, i in per_scenario)
    y_max = max(y_max_std, y_max_intra,
               args.target_osr_std * x_left_max, args.target_osr_long * x_left_max,
               args.target_osr_long * x_right_max)

    # ---- Pass 2: draw the grid, one row per scenario, shared limits per column ----
    n = len(per_scenario)
    fig, axes = plt.subplots(n, 2, figsize=(12, 4.2 * n), sharex='col')
    if n == 1:
        axes = axes.reshape(1, 2)  # keep 2D indexing uniform for a single row

    for row, (scenario, combined, intra) in enumerate(per_scenario):
        ax_global, ax_intra = axes[row, 0], axes[row, 1]

        # LEFT, primary axis: standard global clock + mixed (all individuals)
        draw_target(ax_global, args.target_osr_std, x_left_max, "#3b528b",
                    f"Target std = {args.target_osr_std}")
        std_sub = combined[combined["individual_type"] == "standard"]
        if std_sub.empty:
            print(f"[{scenario}][warn] global: no 'standard' rows; skipping.")
        else:
            slope, r2 = plot_cohort(ax_global, std_sub, "standard", x_left_max)
            print(f"[{scenario}][global/standard] OSR={slope:.6f} "
                 f"(R²={r2:.3f}, n={len(std_sub)})")

        slope_mix, r2_mix, _, _ = fit_cohort(combined)
        ax_global.plot([0, x_left_max], [0, slope_mix * x_left_max], color="black",
                       linewidth=1.5, zorder=3,
                       label=f"Mixed (all individuals): {slope_mix:.5f} s/s/y "
                             f"(R²={r2_mix:.2f})")
        print(f"[{scenario}][global/mixed] OSR={slope_mix:.6f} "
             f"(R²={r2_mix:.3f}, n={len(combined)})")

        ax_global.set_ylabel(f"{scenario}\nDistance (subs/site) -- global clock")
        ax_global.set_xlim(left=0, right=x_left_max * 1.02)
        ax_global.set_ylim(0, y_max * 1.05)
        ax_global.spines['top'].set_visible(False)

        # LEFT, secondary axis: long-shedder intra-host clock (line only)
        ax_global2 = ax_global.twinx()
        draw_target(ax_global2, args.target_osr_long, x_left_max, "#e41a1c",
                    f"Target long (intra-host) = {args.target_osr_long}")
        if intra.empty:
            print(f"[{scenario}][intra/long_shedder, left panel] no long shedders")
        else:
            slope_long, r2_long = plot_cohort(ax_global2, intra, "long_shedder",
                                              x_left_max, scatter=False,
                                              label_suffix=" (intra-host)")
            print(f"[{scenario}][intra/long_shedder, left panel] OSR={slope_long:.6f} "
                 f"(R²={r2_long:.3f}, n={len(intra)})")
        ax_global2.set_ylabel("Distance (subs/site) -- intra-host clock")
        ax_global2.set_ylim(0, y_max * 1.05)
        ax_global2.spines['top'].set_visible(False)

        h1, l1 = ax_global.get_legend_handles_labels()
        h2, l2 = ax_global2.get_legend_handles_labels()
        ax_global.legend(h1 + h2, l1 + l2, fontsize=6, loc="upper left", frameon=False)

        if row == 0:
            ax_global.set_title("Global clock (standard + mixed) & "
                                "long-shedder intra-host clock",
                                fontsize=7, fontweight="bold")
        if row == n - 1:
            ax_global.set_xlabel("Time (years)")

        # RIGHT: intra-host clock, long shedders only, shared column limits
        draw_target(ax_intra, args.target_osr_long, x_right_max, "#e41a1c",
                    f"Target long = {args.target_osr_long}")
        if intra.empty:
            ax_intra.text(0.5, 0.5, "no long shedders", ha="center", va="center",
                          transform=ax_intra.transAxes, fontsize=7, color="0.45")
            print(f"[{scenario}][intra/long_shedder] no long shedders")
        else:
            slope, r2 = plot_cohort(ax_intra, intra, "long_shedder", x_right_max)
            print(f"[{scenario}][intra/long_shedder] OSR={slope:.6f} "
                 f"(R²={r2:.3f}, n={len(intra)})")
        ax_intra.set_xlim(left=0, right=x_right_max * 1.02)
        ax_intra.set_ylim(0, y_max * 1.05)
        ax_intra.spines['top'].set_visible(False)
        ax_intra.spines['right'].set_visible(False)
        ax_intra.legend(fontsize=6, loc="upper left", frameon=False)
        if row == 0:
            ax_intra.set_title("Intra-host clock (distance from infecting strain)",
                              fontsize=7, fontweight="bold")
        if row == n - 1:
            ax_intra.set_xlabel("Time since infection (years)")

    plt.tight_layout()

    if args.outfile:
        out_path = args.outfile
    else:
        assert_sanity_writable(args.stamp, args.exp_name)
        # spelled once, in the config, so this cannot drift from where the
        # pipeline's artifact list looks for it
        out_path = sanity_plot_path(args.stamp, consensus_of(args.exp_name))
        os.makedirs(os.path.dirname(out_path), exist_ok=True)

    plt.savefig(out_path, format="png", dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"\n[saved] {out_path}")


if __name__ == "__main__":
    main()
