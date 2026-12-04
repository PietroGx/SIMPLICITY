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
Created on Mon Feb 24 17:54:52 2025

@author: pietro
"""
import json
import math

from simplicity.runme import run_experiment, run_experiment_phase
from simplicity.runners.unit_run import run_seeded_simulation
import simplicity.settings_manager as sm
import simplicity.runners.serial
import simplicity.runners.multiprocessing
import simplicity.runners.slurm


def _runner_module(runner: str):
    if runner == 'serial':
        return simplicity.runners.serial
    if runner == 'multiprocessing':
        return simplicity.runners.multiprocessing
    if runner == 'slurm':
        return simplicity.runners.slurm
    raise ValueError('Runner must be either "serial" or "multiprocessing" '
                     'or "slurm"')


def _same(a, b):
    if isinstance(a, float) or isinstance(b, float):
        return (isinstance(a, (int, float)) and isinstance(b, (int, float))
                and math.isclose(a, b, rel_tol=1e-9, abs_tol=0.0))
    if isinstance(a, dict) and isinstance(b, dict):
        return a.keys() == b.keys() and all(_same(a[k], b[k]) for k in a)
    if isinstance(a, list) and isinstance(b, list):
        return len(a) == len(b) and all(map(_same, a, b))
    return a == b


def declared_phase(numbered, settings_func):
    """On a resume (SIMPLICITY_RESUME=1): this phase's groups when the
    experiment already declares every one of them with the same simulations
    and seeds, None when it declares none of them (a phase not reached yet).
    A partial or different declaration is refused: resuming it would attach
    finished output to other parameters."""
    if not simplicity.runners.slurm.resuming():
        return None
    try:
        existing = sm.read_experiment_settings_file(numbered)
    except (OSError, ValueError):
        return None
    varying, fixed, n_seeds = settings_func()
    fresh = json.loads(json.dumps(sm.generate_experiment_settings(varying, fixed)))
    groups = list(dict.fromkeys(r['group'] for r in fresh))
    seeds = {g['name']: g['n_seeds'] for g in existing['groups']}
    present = [g for g in groups if g in seeds]
    if not present:
        return None
    old = [(r['group'], r['parameters']) for r in existing['simulations'] if r['group'] in groups]
    new = [(r['group'], r['parameters']) for r in fresh]
    why = (f"declares only {len(present)} of its {len(groups)} groups" if len(present) != len(groups)
           else f"records {[seeds[g] for g in groups]} seeds per group, the phase now builds {n_seeds}"
           if any(seeds[g] != n_seeds for g in groups)
           else "records other simulations for these groups" if not _same(old, new) else None)
    if why:
        raise RuntimeError(f"[resume] cannot resume phase {groups} of {numbered}: the experiment "
                           f"{why}. The code, the settings or an upstream fit changed since "
                           f"the first launch; launch a new --stamp.")
    print(f"[resume] {numbered}: phase {groups} already declared, identical; "
          f"running what is unfinished")
    return groups


def run_experiment_phase_script(runner: str,
                                experiment_number: int,
                                user_set_experiment_settings,
                                experiment_name,
                                append: bool = True):
    """One phase of ONE experiment (stage 8). The stages call this instead of
    run_experiment_script: every phase goes into experiment_name_#N and only
    its own groups are run."""
    runner_module = _runner_module(runner)
    numbered = f'{experiment_name}_#{experiment_number}'
    print('')
    print('##########################################')
    print(f'Running a phase of {numbered}')
    print('##########################################')
    print('')
    try:
        groups = declared_phase(numbered, user_set_experiment_settings)
        if groups is not None:
            runner_module.run_seeded_simulations(numbered, run_seeded_simulation,
                                                 groups=groups)
        else:
            groups = run_experiment_phase(numbered,
                                          user_set_experiment_settings,
                                          simplicity_runner=runner_module,
                                          append=append)
    except Exception as e:
        # same reasoning as run_experiment_script below: a later stage would
        # otherwise fit against data that was never produced
        print(f'The simulation failed to run: {e}')
        raise

    print('')
    print(f'{numbered} groups {groups} -- COMPLETED.')
    print('##########################################')
    return groups


def run_experiment_script(runner:str, 
                          experiment_number:int, 
                          user_set_experiment_settings,
                          experiment_name):
    if runner == 'serial':
        runner_module = simplicity.runners.serial
    elif runner == 'multiprocessing':
        runner_module = simplicity.runners.multiprocessing
    elif runner == 'slurm':
        runner_module = simplicity.runners.slurm
    else:
        raise ValueError('Runner must be either "serial" or "multiprocessing" or "slurm"')
    print('')
    print('##########################################')
    print(f'Running {experiment_name}')
    print('##########################################')
    print('')
    try:
        run_experiment(f'{experiment_name}_#{experiment_number}',
                       user_set_experiment_settings,
                       simplicity_runner  = runner_module,
                       archive_experiment = False)
    except Exception as e:
        # Re-raise instead of swallowing: a caller several stages downstream
        # (e.g. a calibration fit, or the next pipeline stage) would otherwise
        # proceed against data that was never actually produced -- silently
        # printing "COMPLETED" regardless of whether anything ran -- and fail
        # later with a confusing, unrelated-looking error instead of this one.
        print(f'The simulation failed to run: {e}')
        raise

    print('')
    print(f'{experiment_name} #{experiment_number} -- COMPLETED.')
    print('##########################################')