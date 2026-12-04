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
"""
Created on Tue Aug 27 19:36:24 2024

@author: pietro
"""

import json
import os
import subprocess
from datetime import datetime

# Default data directory 
DEFAULT_DATA_DIR = os.path.join(os.getcwd(), "Data")
os.makedirs(DEFAULT_DATA_DIR,exist_ok=True)

# Global variable to store the data directory path
_data_dir = DEFAULT_DATA_DIR

# set env variables
os.environ["SIMPLICITY_MAX_PARALLEL_SEEDED_SIMULATIONS_MULTIPROCESS"] = str(10)
os.environ["SIMPLICITY_MAX_PARALLEL_SEEDED_SIMULATIONS_SLURM"] = str(200)
os.environ["QT_QPA_PLATFORM"] = "offscreen"
# Per-task SLURM resource request defaults (1G/5h), cut from 4G/2 days on
# the profile in tests/profile_simulation_cost.py. Peak RSS is ~293 MB of
# interpreter and imports plus ~4.2 KB per intra-host lineage, and tracks
# nothing else -- not population_size, barely the infection count. The
# heaviest configuration the pipeline actually submits is cal_1's edge_case
# cohort at 401 MB; 1G is reached at ~174,000 lineages, 7x that.
# 5h is ~7x the slowest task on record (2,423s, of unbound #1's 1,400) -- and
# that task ran with NSR_long swept to 0.5, where the range now stops at 0.01,
# so it is an overestimate of anything this pipeline now submits.
# Both were sized by failures in the deleted bound pipeline rather than by
# measurement: memory until OOM kills went 284 -> 72 -> 4 -> 0, time after
# edge_case cohorts were killed mid-simulation past a 1-day wall.
# NOTE the simulation's own max_runtime (86000s, ~24h) now sits ABOVE this
# wall, so Slurm kills a long task before it can stop itself and write.
# CLI scripts that expose --slurm-mem/--slurm-time overwrite these with the
# user's chosen value before submitting; this is just the baseline.
os.environ["SIMPLICITY_SLURM_MEM"] = "1G"
os.environ["SIMPLICITY_SLURM_TIME"] = "05:00:00"
# Slurm QOS for every sbatch SIMPLICITY makes, passed as --qos because Curta's
# job_submit.lua ignores SBATCH_QOS. Not overwritten: a standalone script takes
# it from the caller's environment. Empty falls back to SBATCH_QOS, then none.
os.environ.setdefault("SIMPLICITY_SLURM_QOS", "")


def slurm_qos():
    return os.environ.get("SIMPLICITY_SLURM_QOS") or os.environ.get("SBATCH_QOS", "")


def slurm_qos_args():
    """['--qos=<QOS>'] (slurm_qos), or [] when there is none."""
    qos = slurm_qos()
    return [f"--qos={qos}"] if qos else []


# Margin between the simulation's own stop and the Slurm wall: whatever runs
# outside extrande's clock (interpreter start, settings reads) plus the final
# output write. Measured writes are seconds; 10 minutes is deliberate slack.
RUNTIME_MARGIN_S = 600
RUNTIME_MARGIN_FRACTION = 0.05


def slurm_seconds(spec):
    """A Slurm walltime in seconds, in the forms sbatch accepts:
    MM, MM:SS, HH:MM:SS, D-HH, D-HH:MM, D-HH:MM:SS."""
    days, sep, rest = spec.partition('-')
    if sep:
        parts = [int(x) for x in rest.split(':')] + [0, 0]
        return int(days) * 86400 + parts[0] * 3600 + parts[1] * 60 + parts[2]
    parts = [int(x) for x in spec.split(':')]
    if len(parts) == 1:
        return parts[0] * 60                       # bare minutes
    if len(parts) == 2:
        return parts[0] * 60 + parts[1]            # MM:SS
    return parts[0] * 3600 + parts[1] * 60 + parts[2]


def graceful_max_runtime(walltime=None):
    """The simulation's own max_runtime, set just under the Slurm wall.

    extrande's max_runtime is a GRACEFUL stop -- it ends the run and writes
    its output. A walltime kill does not. Whichever is lower decides, so the
    two cannot be set independently: 86000s (~24h) was chosen against a 1-day
    wall and became unreachable, silently, the moment the wall came down.
    Derived here so there is one number to change, not two to keep in step.
    """
    seconds = slurm_seconds(walltime or os.environ["SIMPLICITY_SLURM_TIME"])
    return max(60, seconds - max(RUNTIME_MARGIN_S,
                                 int(seconds * RUNTIME_MARGIN_FRACTION)))

def set_data_dir(path):
    """Set the data directory path."""
    global _data_dir
    _data_dir = path

def get_data_dir():
    """Get the current data directory path."""
    return _data_dir

def get_reference_parameters_dir():
    reference_parameters_dir = os.path.join(get_data_dir(), '00_Reference_parameters')
    os.makedirs(reference_parameters_dir, exist_ok=True)
    return reference_parameters_dir

# The numbered subdirectories, named once. They were spelled as literals in
# eleven places, so a rename meant finding all eleven.
SETTINGS_DIRNAME    = "01_Settings"
SIMULATIONS_DIRNAME = "02_Simulations"
REPEATS_DIRNAME     = "03_Repeats"
OUTPUT_DIRNAME      = "04_Output"


def create_directories(experiment_name):
    """Create necessary subdirectories within the data directory."""
    
    experiment_dir = os.path.join(_data_dir,experiment_name)
    subdirectories = [SETTINGS_DIRNAME,
                      SIMULATIONS_DIRNAME,
                      REPEATS_DIRNAME,
                      OUTPUT_DIRNAME,
                      ]
    
    for subdir in subdirectories:
        path = os.path.join(experiment_dir, subdir)
        os.makedirs(path, exist_ok=True)

def get_experiment_dir(experiment_name):
    """Get the experiment_name directory path."""
    experiment_dir = os.path.join(_data_dir,experiment_name)
    if os.path.isdir(experiment_dir):
        return experiment_dir
    else:
        raise ValueError('No experiment with that name!')
        
# ---------------------------------------------------------------------------
# EXPERIMENT LIFECYCLE -- when a run started, and whether it is finished
# ---------------------------------------------------------------------------
# One JSON per experiment, in its own directory. A completed experiment is
# SEALED: every guarded writer refuses it, wherever the write is attempted.
# ABSENT means UNKNOWN, and unknown is writable -- every experiment on disk
# predates this file. Seal a legacy run by hand with
# `python -m simplicity.dir_manager --seal <experiment>`.
EXPERIMENT_STATE_FILENAME = "experiment_state.json"


def get_experiment_state_path(experiment_name):
    """The lifecycle file's path. Not via get_experiment_dir: the state is
    written before the first stage has created the directory."""
    return os.path.join(_data_dir, experiment_name, EXPERIMENT_STATE_FILENAME)


def read_experiment_state(experiment_name):
    """The lifecycle record, or None when the experiment has none."""
    path = get_experiment_state_path(experiment_name)
    if not os.path.isfile(path):
        return None
    with open(path) as fh:
        return json.load(fh)


def _git_commit():
    """HEAD of the repo this module lives in, or None."""
    try:
        result = subprocess.run(
            ['git', 'rev-parse', 'HEAD'],
            cwd=os.path.dirname(os.path.abspath(__file__)),
            capture_output=True, text=True, timeout=10)
        if result.returncode != 0:
            return None
        return result.stdout.strip() or None
    except Exception:
        return None


def _write_experiment_state(experiment_name, state):
    path = get_experiment_state_path(experiment_name)
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, 'w') as fh:
        json.dump(state, fh, indent=2)
        fh.write("\n")
    return path


def _enclosing_experiments(experiment_name):
    """`experiment_name` and every experiment it nests inside, innermost
    first. The sanity grid is named <run>/sanity, so sealing <run> seals it."""
    parts = os.path.normpath(experiment_name).split(os.sep)
    return [os.path.join(*parts[:n]) for n in range(len(parts), 0, -1)]


def assert_experiment_writable(experiment_name):
    """Raise if this experiment, or one it nests inside, is sealed."""
    for name in _enclosing_experiments(experiment_name):
        state = read_experiment_state(name)
        if state and state.get('completed'):
            via = '' if name == experiment_name else f' (which {experiment_name} nests inside)'
            raise RuntimeError(
                f"{name} was completed at {state['completed']}{via} and is "
                f"sealed: nothing may write into a finished experiment. "
                f"State file: {get_experiment_state_path(name)}. To write "
                f"again, that file is the only thing standing in the way -- "
                f"remove its 'completed' deliberately, or write elsewhere.")


def mark_experiment_started(experiment_name):
    """Record when this experiment was FIRST run. Idempotent: an existing
    `started` is left alone. Refuses a sealed experiment."""
    assert_experiment_writable(experiment_name)
    state = read_experiment_state(experiment_name)
    if state is not None:
        return state
    state = {'experiment': experiment_name,
             'started': datetime.now().isoformat(timespec='seconds'),
             'started_commit': _git_commit(),
             'completed': None,
             'completed_commit': None}
    _write_experiment_state(experiment_name, state)
    print(f"[lifecycle] {experiment_name} started "
          f"{state['started']} -> {get_experiment_state_path(experiment_name)}")
    return state


def mark_experiment_complete(experiment_name):
    """Seal the experiment. Raises if it is already complete: a second
    completion means a pipeline ran twice over the same experiment."""
    state = read_experiment_state(experiment_name)
    if state and state.get('completed'):
        raise RuntimeError(
            f"{experiment_name} was already completed at "
            f"{state['completed']}: a second completion means a pipeline ran "
            f"twice over the same experiment. State file: "
            f"{get_experiment_state_path(experiment_name)}.")
    assert_experiment_writable(experiment_name)
    if state is None:
        # A legacy run sealed by hand: nothing recorded when it started, and
        # the time of the seal is not that.
        state = {'experiment': experiment_name, 'started': None,
                 'started_commit': None, 'completed': None,
                 'completed_commit': None}
    state['completed'] = datetime.now().isoformat(timespec='seconds')
    state['completed_commit'] = _git_commit()
    _write_experiment_state(experiment_name, state)
    print(f"[lifecycle] {experiment_name} completed {state['completed']}; "
          f"sealed against further writes.")
    return state


def get_experiment_settings_dir(experiment_name):
    """Get the experiment_name simulation parameters directory path."""
    experiment_dir = os.path.join(_data_dir,experiment_name)
    if os.path.isdir(experiment_dir):
        return os.path.join(experiment_dir, SETTINGS_DIRNAME)
    else:
         raise ValueError('No experiment with that name!')

def get_simulation_parameters_dir(experiment_name):
    """Get the experiment_name simulation parameters directory path."""
    experiment_dir = os.path.join(_data_dir,experiment_name)
    if os.path.isdir(experiment_dir):
        return os.path.join(experiment_dir, SIMULATIONS_DIRNAME)
    else:
         raise ValueError('No experiment with that name!')
         
def get_repeats_dir(experiment_name, group=None):
    """The repeats directory: one ordered repeat list per group, plus that
    group's state and progress. Replaces 03_Seeded_simulation_parameters, which
    held a copy of the combination's parameters per seed plus five signal files
    that carried one bit each by existing."""
    base = os.path.join(get_experiment_dir(experiment_name), REPEATS_DIRNAME)
    path = base if group is None else os.path.join(base, group)
    os.makedirs(path, exist_ok=True)
    return path


def get_experiment_output_dir(experiment_name):
    """Get the experiment_name output directory path."""
    experiment_dir = os.path.join(_data_dir,experiment_name)
    if os.path.isdir(experiment_dir):
        return os.path.join(experiment_dir, OUTPUT_DIRNAME)
    else:
         raise ValueError('No experiment with that name!')
         
def get_experiment_plots_dir(experiment_name):
    experiment_dir = os.path.join(_data_dir,experiment_name)
    experiment_plots_dir = os.path.join(experiment_dir, '05_Plots')
    os.makedirs(experiment_plots_dir, exist_ok=True) 
    return experiment_plots_dir

def get_experiment_simulations_plots_dir(experiment_name):
    experiment_plots_dir = get_experiment_plots_dir(experiment_name)
    experiment_simulations_plots_dir = os.path.join(experiment_plots_dir, 'Simulations')
    os.makedirs(experiment_simulations_plots_dir, exist_ok=True) 
    return experiment_simulations_plots_dir

def get_experiment_tree_dir(experiment_name):
    experiment_dir = get_experiment_dir(experiment_name)
    experiment_tree_dir = os.path.join(experiment_dir, '06_Trees')
    os.makedirs(experiment_tree_dir, exist_ok=True) 
    return experiment_tree_dir

def get_nextstrain_dir(experiment_name):
    base = get_experiment_tree_dir(experiment_name)
    ns_dir = os.path.join(base, "nextstrain")
    os.makedirs(ns_dir, exist_ok=True)
    return ns_dir

def get_experiment_cluster_dir(experiment_name):
    exp_dir = get_experiment_dir(experiment_name)
    out = os.path.join(exp_dir, "07_Clustering")
    os.makedirs(out, exist_ok=True)
    return out

def get_experiment_fit_result_dir(experiment_name):
    fit_result_dir = os.path.join(get_experiment_dir(experiment_name), 'Fit_results')
    os.makedirs(fit_result_dir, exist_ok=True)
    return fit_result_dir

def get_slurm_logs_dir(experiment_name):
    slurm_logs_dir = os.path.join(get_experiment_dir(experiment_name), 'slurm','slurm_logs')
    os.makedirs(slurm_logs_dir, exist_ok=True)
    return slurm_logs_dir

def get_slurm_id_map_dir(experiment_name):
    slurm_id_map_dir  = os.path.join(get_experiment_dir(experiment_name), 'slurm','job_id_mapping')
    os.makedirs(slurm_id_map_dir , exist_ok=True)
    return slurm_id_map_dir

def get_simulation_output_dirs(experiment_name, group=None):
    """Every simulation's output directory, or only one group's.

    group=None returns all of them, which is what every existing caller gets.
    Passing a group is how a read says which part of a heterogeneous experiment
    it means: an experiment already holds several independent sweeps (one
    _scenario_groups entry each), and a listing that mixes them feeds a plot
    series sorting by parameter value across sweeps it should not compare.

    Ordered: groups as declared, then simulations by id (the sim_NNN prefix
    makes the string sort an id sort, up to 999 simulations).
    """
    experiment_output_dir = get_experiment_output_dir(experiment_name)
    if group is None:
        groups = get_groups(experiment_name)
    else:
        if group not in get_groups(experiment_name):
            raise ValueError(f'{experiment_name} has no group {group!r}; it '
                             f'has {get_groups(experiment_name)}')
        groups = [group]

    simulation_output_dirs = []
    for name in groups:
        group_dir = os.path.join(experiment_output_dir, name)
        if not os.path.isdir(group_dir):
            continue
        simulation_output_dirs.extend(sorted(
            os.path.join(group_dir, folder)
            for folder in os.listdir(group_dir)
            if os.path.isdir(os.path.join(group_dir, folder))))
    return simulation_output_dirs


def get_group_from_SSOD(seeded_simulation_output_dir):
    """The group of Data/<exp>/04_Output/<group>/<simulation>/<seed>."""
    return os.path.basename(os.path.dirname(
        os.path.dirname(seeded_simulation_output_dir)))


def get_groups(experiment_name):
    """The experiment's group names, in declared order."""
    import simplicity.settings_manager as sm
    return [g['name'] for g in sm.read_groups(experiment_name)]


def get_seeded_simulation_output_dirs(simulation_output_dir):
    """This simulation's repeats, sorted -- so seed_0000 is always first."""
    return sorted(
        os.path.join(simulation_output_dir, subfolder)
        for subfolder in os.listdir(simulation_output_dir)
        if os.path.isdir(os.path.join(simulation_output_dir, subfolder)))

# SSOD = seeded_simulation_output_dir
def get_simulation_output_foldername_from_SSOD(seeded_simulation_output_dir):
    ''' Get the simulation_output folder_name of Data/experiment/04_Output/simulation_output/seed_nr'''
    simulation_output_foldername = os.path.basename(os.path.dirname(seeded_simulation_output_dir))
    return simulation_output_foldername

def get_experiment_foldername_from_SSOD(seeded_simulation_output_dir):
    """The experiment folder name, found by locating the output directory
    component rather than counting back a fixed number of parts.

    It was path_parts[-4], which is only right while the tree is exactly
    <experiment>/04_Output/<simulation>/<seed>. Add or remove one level and it
    silently returns a different component -- "04_Output" as the experiment
    name, say -- with nothing to signal it.
    """
    path_parts = os.path.normpath(seeded_simulation_output_dir).split(os.sep)
    for index in range(len(path_parts) - 1, 0, -1):     # last match wins
        if path_parts[index] == OUTPUT_DIRNAME:
            return path_parts[index - 1]
    raise ValueError(f'Not a path under {OUTPUT_DIRNAME}/: '
                     f'{seeded_simulation_output_dir}')

def get_experiment_tree_simulation_dir(experiment_name,
                                       seeded_simulation_output_dir):
    experiment_tree_dir = get_experiment_tree_dir(experiment_name)
    simulation_output_foldername = get_simulation_output_foldername_from_SSOD(seeded_simulation_output_dir)
    experiment_tree_simulation_dir = os.path.join(experiment_tree_dir,simulation_output_foldername)
    os.makedirs(experiment_tree_simulation_dir,exist_ok=True)
    return experiment_tree_simulation_dir

def get_experiment_tree_simulation_files_dir(experiment_name,
                                       seeded_simulation_output_dir):
    experiment_tree_simulation_dir = get_experiment_tree_simulation_dir(experiment_name,
                                           seeded_simulation_output_dir)
   
    experiment_tree_simulation_files_dir = os.path.join(experiment_tree_simulation_dir,
                                                       'files')
    os.makedirs(experiment_tree_simulation_files_dir,exist_ok=True)
    return experiment_tree_simulation_files_dir

def get_experiment_tree_simulation_plots_dir(experiment_name,
                                       seeded_simulation_output_dir):
    experiment_tree_simulation_dir = get_experiment_tree_simulation_dir(experiment_name,
                                           seeded_simulation_output_dir)
    experiment_tree_simulation_plots_dir = os.path.join(experiment_tree_simulation_dir,
                                                       'plots')
    os.makedirs(experiment_tree_simulation_plots_dir,exist_ok=True)
    return experiment_tree_simulation_plots_dir

def get_ssod(sim_out_dir, seed_number):
    """
    Returns the seeded simulation output directory (SSOD) for the given seed number.
    """
    all_seed_dirs = get_seeded_simulation_output_dirs(sim_out_dir)
    target = f"seed_{seed_number:04d}"
    
    for path in all_seed_dirs:
        if os.path.basename(path) == target:
            return path

    raise ValueError(f"Seed folder '{target}' not found in {sim_out_dir}")
    
def get_seed_from_SSOD(seeded_simulation_output_dir):
    """
    Extract the zero-padded seed number (e.g. '0007')
    """
    import re
    m = re.search(r"seed_(\d+)$", seeded_simulation_output_dir)
    if not m:
        raise ValueError(f"Could not find 'seed_####' at the end of: {seeded_simulation_output_dir}")
    return m.group(1)

# Outputs a run may be told not to write, by base name without ".csv". Set
# SIMPLICITY_SKIP_OUTPUTS to a comma-separated list. Lives here because both
# population (which streams two of them) and output_manager (which saves them)
# need it, and importing one from the other closes a cycle.
#
# Why this exists: a calibration run reads only final_time.csv,
# sequencing_data_regression.csv, individuals_data.csv and
# phylogenetic_data.csv -- the first two for the OSR fit, the other two through
# evolutionary_rate.extract_ih_regression_data for the intra-host clock. It
# wrote three more files that nothing in the calibration or sanity path ever
# opened. Measured on the calibrated grid: lineage_frequency.csv alone reached
# 100.6 GB, one simulation of the top NSR_long sweep point weighing 1.1 GB --
# a grid point that exists to be rejected by the fit.
SKIP_OUTPUTS_ENV = "SIMPLICITY_SKIP_OUTPUTS"

# Every output that can be skipped, by LOGICAL NAME -- the same string the
# streams, the buffers and the skip list are all keyed on, so nothing has to
# derive one from the other (it used to slice four characters off a filename,
# which stopped working the moment an extension changed length).
ALL_OUTPUTS = ("lineage_frequency", "simulation_trajectory", "sequencing_data")

# What a run writes when it has said nothing else. Skipping is the DEFAULT:
# lineage_frequency reached 100.6 GB on the calibrated grid and is read by one
# figure, for one seed per scenario; sequencing_data is read by nothing at all
# (sequencing_data_regression.csv carries what the fits need). A stage that
# wants them says so.
DEFAULT_SKIPPED_OUTPUTS = ("lineage_frequency", "sequencing_data")


def declare_outputs(skip=DEFAULT_SKIPPED_OUTPUTS):
    """State which outputs this run must NOT write. Every stage calls this.

    The list is COMPLETE, not additive: what is not named here gets written.
    Call it once, before the simulations start; it reaches the tasks through
    the environment, which is how sbatch carries it to a compute node.
    """
    unknown = sorted(set(skip) - set(ALL_OUTPUTS))
    if unknown:
        raise ValueError(
            f"not skippable outputs: {unknown}. Known: {sorted(ALL_OUTPUTS)}")
    os.environ[SKIP_OUTPUTS_ENV] = ",".join(skip)


def skipped_outputs():
    """Base names of the outputs this run must not write.

    Raises when no stage declared them. Deliberate: the previous default was
    "skip nothing", so a script that forgot wrote every output -- 100.6 GB of
    lineage_frequency on the calibrated grid, for files nothing opened. A
    crash names the caller; a silent default names nobody.
    """
    raw = os.environ.get(SKIP_OUTPUTS_ENV)
    if raw is None:
        raise RuntimeError(
            f"{SKIP_OUTPUTS_ENV} is unset: this run never declared which "
            f"outputs to write. Call dir_manager.declare_outputs() -- with no "
            f"argument for the default ({', '.join(DEFAULT_SKIPPED_OUTPUTS)} "
            f"skipped), or with the complete list this stage needs.")
    return frozenset(name.strip() for name in raw.split(",") if name.strip())


def skipping(name):
    return name in skipped_outputs()


def _state_cli():
    """`python -m simplicity.dir_manager --show|--seal <experiment>`: read an
    experiment's lifecycle state, or seal a legacy run that has none."""
    import argparse
    parser = argparse.ArgumentParser(
        description="Show or seal an experiment's lifecycle state.")
    parser.add_argument('experiment')
    parser.add_argument('--data-dir', default=None,
                        help="Default: ./Data (run from the repo root).")
    action = parser.add_mutually_exclusive_group()
    action.add_argument('--show', action='store_true',
                        help="Print the state (the default).")
    action.add_argument('--seal', action='store_true',
                        help="Mark it complete. Nothing may write into it "
                             "afterwards.")
    args = parser.parse_args()

    if args.data_dir:
        set_data_dir(args.data_dir)
    if not os.path.isdir(os.path.join(get_data_dir(), args.experiment)):
        raise SystemExit(f"No experiment directory: "
                         f"{os.path.join(get_data_dir(), args.experiment)}")

    if args.seal:
        try:
            mark_experiment_complete(args.experiment)
        except RuntimeError as exc:
            raise SystemExit(str(exc))
        return

    state = read_experiment_state(args.experiment)
    path = get_experiment_state_path(args.experiment)
    if state is None:
        print(f"{args.experiment}: UNKNOWN -- no state file ({path}). "
              f"Treated as writable; seal it with --seal.")
    elif state.get('completed'):
        print(f"{args.experiment}: COMPLETE -- started "
              f"{state['started'] or 'unrecorded (sealed by hand)'}, "
              f"completed {state['completed']}. Sealed; nothing may write "
              f"into it. ({path})")
    else:
        print(f"{args.experiment}: STARTED {state['started']}, not completed. "
              f"Writable. ({path})")
    for key in ('started_commit', 'completed_commit'):
        if state and state.get(key):
            print(f"  {key}: {state[key]}")


if __name__ == "__main__":
    _state_cli()
