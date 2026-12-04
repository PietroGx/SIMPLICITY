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
# cal_1.nsr_long / cal_1.nsr_long_groups and cal_2.nsr_std in the settings
# file should be set to before a production run. --settings picks the file,
# as the pipeline does.
#
# The logic -- measurement, sweep-point gates, OSR tuning window, range-finder
# loops, plots -- is scripts/experiments_pipeline/nsr_range_finder.py, the
# module the pipeline's auto calibration (cal_1/cal_2 --auto) runs. This file
# only submits: one experiment per probe or loop, named
# nsr_range_finder_test_s<stage>[_loop<k>]_#<test_n>, through the config's
# builders (rf.loop_settings) at each stage's own population.
#
#   stage 1  sweeps nucleotide_substitution_rate_long, measures each seed's
#            INTRA-HOST clock (er.extract_ih_regression_data), one group per
#            (tau_3_long, R_long), each over its own range;
#   stage 2  sweeps nucleotide_substitution_rate in a 0% long-shedder
#            population, measures the GLOBAL clock over STANDARD individuals.
#
# Manual calibration (default): probe each group's settings range (or
# --nsr-min..--nsr-max for all) once, print its OSR tuning window.
# Auto calibration (--auto): range-finder loops per group, as the pipeline's.
#
# Writes Data/tests/test_nsr_range_out_#{test_n}.txt (and, with --auto, a
# per-loop CSV), zipped with the plots into Data/{EXP_NAME}_#{test_n}_artifacts.zip.
# ============================================================================

import os
import re
import sys
import zipfile
import argparse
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

import nsr_range_finder as rf
from impact_long_shedders_config import (
    SETTINGS, SETTINGS_PATH, SCENARIOS, USER_FIXED_PARAMS, CAL1_ISOLATED_FIXED_PARAMS,
    add_slurm_resource_args, set_slurm_resource_env, set_calibration_output_env,
)

EXP_NAME = "nsr_range_finder_test"

DEFAULT_SCENARIO = "SOT"
DEFAULT_STEPS = 3
DEFAULT_SEEDS = 30
DEFAULT_MAX_LOOPS = 3
DEFAULT_WIDE_ORDERS = 3.0

RUNNERS = {
    'serial': simplicity.runners.serial,
    'multiprocessing': simplicity.runners.multiprocessing,
    'slurm': simplicity.runners.slurm,
}


# =============================================================================
# GROUPS, SETTINGS, DISPATCH
# =============================================================================
def stage_groups(stage, sp, scenario_arg):
    """({label: settings range}, {label: saturation window, d}) of the groups
    to probe. Stage 1: 'all', or the groups holding any of the
    comma-separated scenario names."""
    ranges = rf.stage_ranges(stage, sp)
    if stage == 1 and scenario_arg != 'all':
        names = [n.strip() for n in scenario_arg.split(',') if n.strip()]
        known = {s['name']: s for s in SCENARIOS}
        for n in names:
            if n not in known or known[n]['long_shedders_ratio'] <= 0:
                raise SystemExit(f"--scenario {n}: not a long-shedder scenario "
                                 f"of {SETTINGS_PATH}")
        ranges = {l: r for l, r in ranges.items() if set(l.split('+')) & set(names)}
    return ranges, rf.saturation_windows(stage, sp, ranges)


def stage_spec(stage, args):
    target = args.target_osr_long if stage == 1 else args.target_osr_std
    return rf.STAGES[stage]['nsr_param'], target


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


def stage_settings(stage, windows, args):
    """settings_func for one probe: {label: (lo, hi)}, each group its own."""
    R = CAL1_ISOLATED_FIXED_PARAMS['R'] if stage == 1 else USER_FIXED_PARAMS['R']
    return rf.loop_settings(stage, windows, args.steps, args.n_seeds,
                            overrides=stage_overrides(args), R=R,
                            ih_virus_emergence_rate=args.ih_virus_emergence_rate,
                            consensus=args.consensus)


def run_probe(stage, numbered, settings_func, args):
    set_slurm_resource_env(args.slurm_mem if stage == 1 else args.slurm_mem_stage2,
                           args.slurm_time)
    run_experiment(numbered, settings_func, simplicity_runner=RUNNERS[args.runner],
                   archive_experiment=False)


def names_of(stage, labels):
    return {l: rf.base_group(stage, l) for l in labels}


# =============================================================================
# MANUAL CALIBRATION
# =============================================================================
def run_stage(stage, args, sp):
    """Submit, measure, recommend and plot one stage, each group over its
    settings range (or --nsr-min..--nsr-max)."""
    nsr_param, target = stage_spec(stage, args)
    ranges, windows_d = stage_groups(stage, sp, args.scenario)
    windows = {l: (args.nsr_min, args.nsr_max) if args.nsr_min is not None
               else (r['min'], r['max']) for l, r in ranges.items()}
    settings_func = stage_settings(stage, windows, args)
    numbered = f"{EXP_NAME}_s{stage}_#{args.test_n}"
    ctx = rf.context_lines(settings_func, stage_overrides(args))
    sweep = [f"  {l}: {w[0]:g} .. {w[1]:g}" for l, w in windows.items()]

    print("\n=========================================================")
    print(f" STAGE {stage} MANUAL CALIBRATION -- {rf.STAGES[stage]['cal']}, "
          f"{rf.STAGES[stage]['clock']}")
    print(f" experiment: {numbered}   sweep {nsr_param} ({args.steps} sweep points, "
          f"{args.n_seeds} seeds/sweep point):")
    print("\n".join(sweep + ctx))
    print("=========================================================\n")

    run_probe(stage, numbered, settings_func, args)
    points_df, attempts_df = rf.collect_points(numbered, stage, names_of(stage, windows),
                                               args.min_seq, args.min_len)
    recap = [f"=== STAGE {stage} MANUAL CALIBRATION: {numbered} ===",
             f"swept: {nsr_param}", f"measured: {rf.STAGES[stage]['clock']}",
             f"target OSR = {target}",
             f"{args.steps} sweep points, {args.n_seeds} seeds/sweep point, per group:",
             *sweep,
             f"gates: min_seq={args.min_seq}, min_len={args.min_len}, "
             f"min_yield={args.min_yield}, saturation at d>{rf.SATURATION_D}",
             *ctx, ""]

    fig, ax = plt.subplots(figsize=(9, 5.5))
    result = {'recap': recap, 'plot_path': None, 'recommendations': {}, 'stage': stage}
    for label in windows:
        window = windows_d[label]
        recap.append(f"--- {label} (window {window:.1f} d) ---")
        nodes = rf.node_table(points_df, attempts_df, label)
        if nodes.empty:
            recap.extend(["  no simulation output for this group", ""])
            print(f"{label:20s}: no simulation output")
            continue
        rec = rf.recommend_range(nodes, target, window, args.min_yield)
        recap.extend(rf.format_node_table(rec['table']))
        if rec['ok']:
            recap.append(f"  OSR tuning window: OSR {rec['osr_lo']:.6f} @ NSR "
                         f"{rec['lo']:g}  ->  {rec['osr_hi']:.6f} @ NSR {rec['hi']:g}")
            recap.append(f"  highest usable sweep point (yield+saturation): {rec['ceiling']:g}")
            result['recommendations'][label] = {
                'min': float(f"{rec['lo']:.3g}"), 'max': float(f"{rec['hi']:.3g}"),
                'steps': ranges[label]['steps']}
            print(f"{label:20s}: manual calibration: OSR tuning window [{rec['lo']:g}, "
                  f"{rec['hi']:g}]  (usable ceiling {rec['ceiling']:g})")
        else:
            recap.append(f"  NO RECOMMENDATION: {rec['reason']}")
            print(f"{label:20s}: {rec['reason']}")
        group_points = rf.of_group(points_df, label)
        if stage == 1 and not group_points.empty:
            nsr_long, how = rf.calibrated_nsr_from_probe(group_points, nsr_param, target,
                                                         rec, args.model)
            recap.append(f"  inverts to NSR_long {nsr_long:.8f}  [{how}]")
            print(f"{label:20s}: inverts to NSR_long {nsr_long:.8f} ({how})")
        recap.append("")
        rf.plot_nodes(ax, rec['table'], label, None, args.min_yield)

    result['plot_path'] = rf.finish_plot(ax, target, nsr_param, numbered,
                                         f"NSR range finder, manual calibration -- stage {stage}")
    return result


# =============================================================================
# AUTO CALIBRATION -- the pipeline's range-finder loops, one experiment per loop
# =============================================================================
def loop1_windows(stage, args, ranges):
    if args.start_min is not None:
        return {l: (args.start_min, args.start_max) for l in ranges}
    return {l: rf.initial_window((r['min'], r['max']), args.wide_orders)
            for l, r in ranges.items()}


def dry_run(stage, args, sp):
    """Print what the first probe of a stage would submit; run nothing."""
    ranges, windows_d = stage_groups(stage, sp, args.scenario)
    windows = (loop1_windows(stage, args, ranges) if args.auto else
               {l: (args.nsr_min, args.nsr_max) if args.nsr_min is not None
                else (r['min'], r['max']) for l, r in ranges.items()})
    settings_func = stage_settings(stage, windows, args)
    varying, _, seeds = settings_func()
    n = len(varying['_scenario_groups']) * args.steps * seeds
    print(f"\n--- stage {stage} {'auto calibration, loop 1' if args.auto else 'manual calibration'}: "
          f"{n} simulations ({len(windows)} group(s) x {args.steps} sweep points x "
          f"{seeds} seeds){' per loop, at most' if args.auto else ''} ---")
    print("\n".join(rf.context_lines(settings_func, stage_overrides(args))))
    nsr_param = rf.STAGES[stage]['nsr_param']
    for g in varying['_scenario_groups']:
        print(f"  {g['name']}: {nsr_param} " + ", ".join(f"{x:.3g}" for x in g[nsr_param]))
    for l in windows:
        print(f"  {l}: saturation window {windows_d[l]:.1f} d")


def run_zoom_stage(stage, args, sp):
    nsr_param, target = stage_spec(stage, args)
    ranges, windows_d = stage_groups(stage, sp, args.scenario)
    starts = loop1_windows(stage, args, ranges)
    first = stage_settings(stage, starts, args)
    ctx = rf.context_lines(first, stage_overrides(args))
    print("\n".join(ctx))

    def dispatch(p, windows):
        numbered = f"{EXP_NAME}_s{stage}_loop{p}_#{args.test_n}"
        run_probe(stage, numbered, stage_settings(stage, windows, args), args)
        return numbered, names_of(stage, windows)

    result = rf.run_loops(stage, starts, windows_d, target, dispatch, args.steps,
                          args.max_loops, args.min_seq, args.min_len, args.min_yield,
                          args.model)
    steps = {l: r['steps'] for l, r in ranges.items()}
    plots_dir = dm.get_experiment_plots_dir(f"{EXP_NAME}_s{stage}_loop1_#{args.test_n}")
    loop_plots, merged = rf.plot_all(
        stage, result, target, rf.population_lines(first, names_of(stage, ranges)),
        plots_dir, f"{EXP_NAME}_s{stage}_zoom_#{args.test_n}", args.n_seeds,
        args.min_yield, args.model)
    recap = [f"=== STAGE {stage} AUTO CALIBRATION ({rf.STAGES[stage]['cal']}, "
             f"{rf.STAGES[stage]['clock']}) ===",
             f"swept: {nsr_param}   target OSR = {target}",
             *[f"  {l}: loop 1 {starts[l][0]:.4g} .. {starts[l][1]:.4g} "
               + ("(--start-min/--start-max)" if args.start_min is not None else
                  f"({args.wide_orders:g} orders around its settings range "
                  f"{r['min']:g} .. {r['max']:g})") for l, r in ranges.items()],
             f"{args.steps} sweep points/loop, {args.n_seeds} seeds/sweep point, "
             f"max {args.max_loops} loops",
             f"gates: min_seq={args.min_seq}, min_len={args.min_len}, "
             f"min_yield={args.min_yield}, saturation at d>{rf.SATURATION_D}",
             *ctx, "",
             *rf.loop_recap(result, windows_d, steps, loop_plots),
             f"merged plot (every loop, one line per group): {merged}", ""]
    return {'recap': recap, 'plot_path': merged, 'rows': result['rows'],
            'plot_paths': list(loop_plots.values()), 'stage': stage,
            'recommendations': rf.recommended(result['finals'], steps)}


# =============================================================================
# ARTIFACTS
# =============================================================================
def test_tag(s):
    """A test number or a launch stamp; it ends up in experiment names after `#`."""
    if not re.fullmatch(r"\d+|\d{8}-\d{4}(-\d+)?", s):
        raise argparse.ArgumentTypeError(f"not a test number or stamp: {s!r}")
    return s


def write_artifacts(test_n, stage_results, auto):
    """One recap covering every stage run, zipped with each stage's plot."""
    recap = []
    for r in stage_results:
        recap.extend(r['recap'])
    recap.append(f"--- paste into the settings file ({SETTINGS_PATH}); "
                 + ("one order of magnitude centred on each group's OSR tuning window ---"
                    if auto else "each group's OSR tuning window: choose the next range ---"))
    for r in stage_results:
        recap.extend(rf.paste_lines(r['stage'], r['recommendations']))
    recap.append("")

    recap_dir = os.path.join(dm.get_data_dir(), "tests")
    os.makedirs(recap_dir, exist_ok=True)
    recap_path = os.path.join(recap_dir, f"test_nsr_range_out_#{test_n}.txt")
    with open(recap_path, "w") as f:
        f.write("\n".join(recap))
    tail = recap.index(next(l for l in recap if l.startswith("--- paste")))
    print("\n" + "\n".join(recap[tail:]))
    print(f"\nRecap written to: {recap_path}")

    csv_path = None
    if any(r.get('rows') for r in stage_results):
        csv_path = os.path.join(recap_dir, f"test_nsr_range_loops_#{test_n}.csv")
        pd.concat([rf.loop_csv(r['stage'], r['rows']) for r in stage_results if r.get('rows')],
                  ignore_index=True).to_csv(csv_path, index=False)
        print(f"Per-loop table written to: {csv_path}")

    zip_path = os.path.join(dm.get_data_dir(), f"{EXP_NAME}_#{test_n}_artifacts.zip")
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
    parser.add_argument('--stage', type=str, default='both', choices=['both', '1', '2'])
    parser.add_argument('--runner', type=str, default='slurm',
                        choices=['serial', 'multiprocessing', 'slurm'])
    parser.add_argument('--scenario', type=str, default=None,
                        help="Stage 1 groups: 'all', or comma-separated scenario "
                             f"names. Default {DEFAULT_SCENARIO}; 'all' with --auto.")
    parser.add_argument('--n-seeds', type=int, default=DEFAULT_SEEDS)
    parser.add_argument('--nsr-min', type=float, default=None,
                        help="Manual calibration: one range for every group "
                             "(default: each group's settings range).")
    parser.add_argument('--nsr-max', type=float, default=None)
    parser.add_argument('--steps', type=int, default=DEFAULT_STEPS,
                        help="Sweep points per probe (per loop with --auto).")
    parser.add_argument('--auto', action='store_true',
                        help="Auto calibration: range-finder loops, each "
                             "re-centred on the last OSR tuning window.")
    parser.add_argument('--max-loops', type=int, default=DEFAULT_MAX_LOOPS)
    parser.add_argument('--wide-orders', type=float, default=DEFAULT_WIDE_ORDERS,
                        help="Loop 1 width in orders of magnitude, centred on "
                             "each group's settings range.")
    parser.add_argument('--start-min', type=float, default=None,
                        help="Loop 1 window instead, every group (needs --stage 1 or 2).")
    parser.add_argument('--start-max', type=float, default=None)
    parser.add_argument('--dry-run', action='store_true',
                        help="Print each stage's first probe; run nothing.")
    parser.add_argument('--population-size', type=int, default=None,
                        help="Override; default is the stage's own value.")
    parser.add_argument('--infected-at-start', type=int, default=None,
                        help="Override; default is the stage's own value.")
    parser.add_argument('--final-time', type=int, default=None,
                        help="Override every group's window; default is each "
                             "stage's (and each cal_1 group's) own.")
    parser.add_argument('--target-osr-std', type=float, default=SETTINGS['targets']['osr_std'])
    parser.add_argument('--target-osr-long', type=float, default=SETTINGS['targets']['osr_long'])
    parser.add_argument('--model', type=str, default='exp', choices=['lin', 'log', 'exp', 'tan'],
                        help="Fit model (cal_1/cal_2's default: exp). Manual "
                             "calibration: inverts stage 1's probe into an "
                             "NSR_long; auto calibration: the fit drawn on every "
                             "per-loop plot.")
    parser.add_argument('--consensus', type=str, default=SETTINGS['consensus'],
                        choices=list(es.CONSENSUS_MODES))
    parser.add_argument('--ih-virus-emergence-rate', type=float,
                        default=USER_FIXED_PARAMS['IH_virus_emergence_rate'])
    parser.add_argument('--min-seq', type=int, default=30)
    parser.add_argument('--min-len', type=int, default=100)
    parser.add_argument('--min-yield', type=float, default=rf.DEFAULT_MIN_YIELD,
                        help="Min share of seeds a sweep point must keep to be usable.")
    add_slurm_resource_args(parser)
    parser.set_defaults(slurm_mem=sl["mem"],
                        slurm_time=sl["time"] or os.environ["SIMPLICITY_SLURM_TIME"])
    parser.add_argument('--slurm-mem-stage2', type=str, default=sl["mem_cal2"] or sl["mem"],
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
    if (args.nsr_min is None) != (args.nsr_max is None):
        raise SystemExit("--nsr-min and --nsr-max go together")
    if args.start_min is not None and len(stages) > 1:
        raise SystemExit("--start-min/--start-max need --stage 1 or --stage 2")
    if args.auto and args.steps < rf.MIN_LOOP_STEPS:
        raise SystemExit(f"--auto needs --steps >= {rf.MIN_LOOP_STEPS}")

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
    print(f" {args.n_seeds} seeds/sweep point, {args.steps} sweep points")
    print(" population: the stage's own" if not stage_overrides(args) else
          f" population OVERRIDES: {stage_overrides(args)}")
    print("#########################################################")

    if args.dry_run:
        for stage in stages:
            dry_run(stage, args, sp)
        return
    run = run_zoom_stage if args.auto else run_stage
    write_artifacts(args.test_n, [run(stage, args, sp) for stage in stages], args.auto)


if __name__ == "__main__":
    main()
