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

'''
In this file we perform the TempEst linear regression to estimate the observed
evolutionary rate u from the simulated data of a SIMPLICITY run. There are also
the functions to plot E (model nucleotide substitution rate) vs u (observed substitution rate)
or vs any other simulation parameter.
'''

import os
import sklearn.linear_model
import numpy as np
import pandas as pd
import lmfit
import simplicity.output_manager as om
import simplicity.phenotype.distance as dis
# from tqdm import tqdm

# Upper bound on NSR.
NSR_SANITY_MAX = 1.0

_INTRAHOST_COLUMNS = ["Sequencing_time", "Distance_from_root"]

# Days between the intra-host clock's sampling days, counted from each long
# shedder's own t_infection.
IH_SAMPLING_INTERVAL_DAYS = 10.0


def _long_shedder_hosts(ssod):
    """(rows, genome_map) for the long shedders of one ssod, or None."""
    ind_path = os.path.join(ssod, "individuals_data.csv")
    phylo_path = os.path.join(ssod, "phylogenetic_data.csv")
    if not (os.path.isfile(ind_path) and os.path.isfile(phylo_path)):
        return None
    ind_df = om.read_individuals_data(ssod)
    if "type" not in ind_df.columns:
        return None
    ind_df = ind_df[ind_df["type"] == "long_shedder"]
    if ind_df.empty:
        return None
    phylo_df = om.read_phylogenetic_data(ssod)
    genome_map = dict(zip(phylo_df["Lineage_name"].astype(str), phylo_df["Genome"]))
    return ind_df, genome_map


def _host_founder(row, genome_map):
    """(t_infection, inherited genome, trajectory) or None if unusable."""
    inherited = str(row.get("inherited_lineage"))
    t_inf = row.get("t_infection")
    traj = row.get("IH_lineages_trajectory")
    if inherited not in genome_map or pd.isna(t_inf) or not isinstance(traj, dict):
        return None
    return float(t_inf), genome_map[inherited], traj


def extract_ih_regression_data(ssod, interval_days=IH_SAMPLING_INTERVAL_DAYS,
                               weight="copies"):
    """
    Intra-host clock points for one seeded simulation output dir (ssod).
    Every long shedder is sampled at fixed days since its OWN t_infection,
    d = 0, interval_days, 2*interval_days, ... while t_infection + d < end
    (end = t_not_infected, or the run's final_time for a host still infected
    at the end). On each day every slot of the host is one point:

        x = d / 365.25                                            [years]
        y = hamming_iw(genome(lineage in slot), genome(inherited_lineage))
            / len(dis.reference)                                  [subs/site]

    Fixed days, not each lineage's ih_birth: a lineage is created only by a
    mutation, so a point at its birth always carries that mutation (the floor
    in extract_ih_birth_points). Slots, not distinct lineages: mutation acts
    per slot, and counting a 1-slot mutant like its 9-slot parent inflates the
    slope (CHANGELOG 2.6.18).

    weight="copies" reads each lineage's slot count on the day from the
    'copies' history in IH_lineages_trajectory; an output without one falls
    back to "distinct" and says so (outputs made before v2.6.18).
    weight="distinct": one point per distinct lineage present (ih_birth <= t
    < ih_death, ih_death None = still present).

    Returns a DataFrame with columns ['Sequencing_time', 'Distance_from_root']
    (tempest_regression's input names; here host-relative), one row per slot
    -- empty if ssod has no long shedders or the required files/fields are
    missing. Lineage names are unique only within one ssod: call once per
    ssod and concatenate.
    """
    per_host = ih_points_by_host(ssod, interval_days, weight)
    if not per_host:
        return pd.DataFrame(columns=_INTRAHOST_COLUMNS)
    return pd.DataFrame(np.concatenate([p for _, p in per_host]),
                        columns=_INTRAHOST_COLUMNS)


def _copies_at(hist, t):
    """Slot count on each day of t from a [(time, n), ...] history: the last
    entry at or before it, 0 before the first."""
    times = np.array([h[0] for h in hist], dtype=float)
    ns = np.array([h[1] for h in hist], dtype=int)
    i = np.searchsorted(times, t, side="right") - 1
    return np.where(i >= 0, ns[np.clip(i, 0, None)], 0)


def ih_points_by_host(ssod, interval_days=IH_SAMPLING_INTERVAL_DAYS,
                      weight="copies"):
    """extract_ih_regression_data's points kept per host: [(host_index,
    (N, 2) array of [x, y])], hosts with no point left out."""
    if weight not in ("copies", "distinct"):
        raise ValueError(f"weight must be 'copies' or 'distinct', not {weight!r}")
    hosts = _long_shedder_hosts(ssod)
    if hosts is None:
        return []
    ind_df, genome_map = hosts
    if weight == "copies" and not any(
            isinstance(ev, dict) and "copies" in ev
            for traj in ind_df["IH_lineages_trajectory"] if isinstance(traj, dict)
            for ev in traj.values()):
        print(f"[intra-host clock] {ssod}: no 'copies' history in "
              f"IH_lineages_trajectory (output predates it); one point per "
              f"distinct lineage instead of per slot")
        weight = "distinct"
    ref_len = len(dis.reference)
    run_end = None

    out = []
    for host_index, row in ind_df.iterrows():
        host = _host_founder(row, genome_map)
        if host is None:
            continue
        t_inf, inh_genome, traj = host
        end = row.get("t_not_infected")
        if end is None or pd.isna(end):
            if run_end is None:
                ft = os.path.join(ssod, "final_time.csv")
                run_end = om.read_final_time(ssod) if os.path.isfile(ft) else np.nan
            end = run_end
        if pd.isna(end) or float(end) <= t_inf:
            continue
        days = np.arange(0.0, float(end) - t_inf, interval_days)
        t = t_inf + days
        xs, ys = [], []
        for lineage, ev in traj.items():
            lin_name = str(lineage)
            if lin_name not in genome_map or not isinstance(ev, dict):
                continue
            if weight == "copies":
                n = _copies_at(ev.get("copies") or [], t)
            else:
                birth, death = ev.get("ih_birth"), ev.get("ih_death")
                if birth is None:
                    continue
                present = t >= float(birth)
                if death is not None:
                    present &= t < float(death)
                n = present.astype(int)
            if not n.any():
                continue
            d = np.repeat(days, n)
            y = dis.hamming_iw(genome_map[lin_name], inh_genome) / ref_len
            xs.append(d / 365.25)
            ys.append(np.full(len(d), y))
        if xs:
            out.append((host_index, np.column_stack([np.concatenate(xs), np.concatenate(ys)])))
    return out


def extract_ih_birth_points(ssod):
    """
    The pre-v2.6.18 intra-host points, kept for diagnostics only: one point
    per lineage at its ih_birth, x = (ih_birth - t_infection) / 365.25, y as
    in extract_ih_regression_data. Biased: every lineage born after day 0 was
    created by a mutation, so the through-origin slope carries a floor of
    ~(1/L) sum(x)/sum(x^2) that does not depend on NSR_long.
    """
    hosts = _long_shedder_hosts(ssod)
    if hosts is None:
        return pd.DataFrame(columns=_INTRAHOST_COLUMNS)
    ind_df, genome_map = hosts
    ref_len = len(dis.reference)

    points = []
    for _, row in ind_df.iterrows():
        host = _host_founder(row, genome_map)
        if host is None:
            continue
        t_inf, inh_genome, traj = host
        for lineage, ev in traj.items():
            lin_name = str(lineage)
            if lin_name not in genome_map:
                continue
            ih_birth = ev.get("ih_birth") if isinstance(ev, dict) else None
            if ih_birth is None:
                continue
            y = dis.hamming_iw(genome_map[lin_name], inh_genome) / ref_len
            points.append(((float(ih_birth) - t_inf) / 365.25, y))

    return pd.DataFrame(points, columns=_INTRAHOST_COLUMNS)


def tempest_regression(sequencing_data_df):
    '''
    perform TempEst regression on dataframe of sequencing data

    Parameters
    ----------
    df : pandas df 
        output of create_joint_sequencing_df.

    Returns
    -------
    u : TYPE
        observed substitution rate (OSR)
    model : func
        fitted model (sklearn linear regression).

    '''
    x = sequencing_data_df['Sequencing_time'].values.reshape(-1, 1)
    y = sequencing_data_df['Distance_from_root'].values
    tempest_regression = sklearn.linear_model.LinearRegression(fit_intercept=False)
    fitted_tempest_regression = tempest_regression.fit(x, y)
    
    return fitted_tempest_regression
    
def factory_model_func(model_type: str):
    # Define the models
    def linear_model(x, A, B):
        return A * x + B

    def log_model(x, A, B):
        return A * np.log(B * x)

    def exp_model(x, A, B):
        return A * x**B 

    def tan_model(x, A, B, C):
        return A * np.tan(B * x - C)
    
    # Define knot positions for the spline 
    knots = np.logspace(-3, 0, 6)
    spline_model = lmfit.models.SplineModel(prefix='spline_', xknots=knots)
    
    # Model selection dictionary
    models = {
        "lin": linear_model,
        "log": log_model,
        "exp": exp_model,
        "tan": tan_model,
        "spline": spline_model,
    }
    
    if model_type not in models:
        raise ValueError(f"Unknown model type: {model_type}")
    
    return models[model_type]

def factory_model_lmfit(model_type: str):
    
    # select the model, assign parameters and return it
    if model_type == 'lin':
        model = lmfit.Model(factory_model_func(model_type))
        # Set initial parameter guesses 
        params = model.make_params(A=0.01, B=0)
        return model, params 
    
    elif model_type == 'log':
        model = lmfit.Model(factory_model_func(model_type))
        # Set initial parameter guesses 
        params = model.make_params(A=0.9, B=0.7)
        # Set boundaries for parameters
        params['B'].set(min=0.000001)  
        return model, params 
    
    elif model_type == 'exp':
        model = lmfit.Model(factory_model_func(model_type))
        # Set initial parameter guesses 
        params = model.make_params(A=0.9, B=0.7)
        return model, params 
    
    elif model_type == 'tan':
        model = lmfit.Model(factory_model_func(model_type))
        # Set initial parameter guesses 
        params = model.make_params(A=1, B=1, C=0)
        return model, params 
    
    if model_type == 'spline':
        model = factory_model_func(model_type)
        # Create parameters 
        params = model.make_params()
        return model, params 
    
    else: raise ValueError('Invalid model selection')

def fit_observed_substitution_rate_regressor(df, model_type, weights=None,
                                             parameter_name='nucleotide_substitution_rate'):
    """
    Fits a model to the observed substitution rate against a varying parameter.

    Computes and returns; persists nothing. Persisting is the calibration
    stage's job, so that a tool refitting a finished experiment cannot write
    into it just by asking for a fit. Callers that own the experiment call
    om.write_fit_results_csv themselves right after.

    Parameters:
        df (pd.DataFrame): Data containing the parameter column and 'observed_substitution_rate'
        model_type (str): Type of model to fit ('lin', 'log', etc.)
        weights: Optional weights for fitting
        parameter_name (str): The column name of the independent variable (x-axis). 
                              Defaults to 'nucleotide_substitution_rate'.
    """
    
    if parameter_name not in df.columns:
        # Fallback for flexibility: try using the first column if specific name not found
        # This is useful if the DF structure varies slightly between steps
        print(f"[Fit] Warning: '{parameter_name}' not found in DF. Using column 0: {df.columns[0]}")
        x_data = df.iloc[:, 0]
    else:
        x_data = df[parameter_name] 
        
    y_data = df['observed_substitution_rate']  
    
    # Create the Model
    model, params = factory_model_lmfit(model_type)
    
    # Fit the model to the data
    try:
        if weights is None:
            fit_result = model.fit(y_data, params, x=x_data)
        else:
            fit_result = model.fit(y_data, params, x=x_data, weights=weights)
            
        # Print the fit results
        print(fit_result.fit_report())

        return fit_result
        
    except Exception as e:
        print(f"Fit failed for {model_type}: {e}")
        # Return a dummy object or None so the pipeline can handle it gracefully
        # If using lmfit, we might want to return None and check in the caller
        raise e




# ==============================================================================
# INVERSE FUNCTIONS & BRIDGE
# ==============================================================================

def inverse_linear_regressor(OSR, params):
    """
    Computes inverse of: y = A * x + B
    Returns: x = (y - B) / A
    """
    A = params.get('A', 0)
    B = params.get('B', 0)
    
    if A == 0:
        raise ValueError("Parameter A is zero; cannot invert linear function.")
        
    return (OSR - B) / A

def inverse_log_regressor(OSR, params):
    """
    Computes inverse of: y = A * log(B * x)
    Returns: x = (exp(y / A)) / B
    """
    A = params.get('A', 1)
    B = params.get('B', 1)
    
    if A == 0:
        raise ValueError("Parameter A is zero; cannot invert log function.")
    if B == 0:
        raise ValueError("Parameter B is zero; cannot invert log function.")
    
    # x = (exp(y/A)) / B
    val = (np.exp(OSR / A)) / B
    return val
    
def inverse_exp_regressor(OSR, params):
    """
    Computes inverse of: y = A * x**B 
    Returns: x = ((y) / A) ** (1/B)
    """
    A = params.get('A', 1)
    B = params.get('B', 1)
    
    if A == 0 or B == 0:
        raise ValueError("Parameters A and B must be non-zero.")
    
    # Ensure domain validity if possible
    # if np.any(OSR - C <= 0): ... (checked by caller or numpy raises warning)

    NSR = ((OSR) / A) ** (1 / B)
    return NSR

def inverse_tan_regressor(OSR, params):
    """
    Computes inverse of: y = A * tan(B * x - C)
    Returns: x = (arctan((y) / A) + C) / B
    """
    A = params.get('A', 1)
    B = params.get('B', 1)
    C = params.get('C', 0)

    if A == 0 or B == 0:
        raise ValueError("Parameters A or B are zero.")

    # (y) / A = tan(Bx - C)
    # arctan(...) = Bx - C
    # x = (arctan(...) + C) / B
    val = (np.arctan((OSR) / A) + C) / B
    return val

def compute_calibrated_parameter(model_type, fit_result, target_osr):
    """
    The unified bridge function.
    Dispatches the calculation to the correct inverse function.

    Parameters:
        model_type (str): 'lin', 'log', 'exp', 'tan'.
        fit_result (lmfit.model.ModelResult): The result object from fitting.
        target_osr (float): The target Observed Substitution Rate.

    Returns:
        float: The calibrated parameter value (NSR or Factor).
    """
    dispatch_map = {
        'lin': inverse_linear_regressor,
        'log': inverse_log_regressor,
        'exp': inverse_exp_regressor,
        'tan': inverse_tan_regressor,
        # 'spline' is not supported analytically
    }

    if model_type not in dispatch_map:
        raise NotImplementedError(
            f"Inverse function for model '{model_type}' is not implemented."
        )

    # Extract parameters as a dictionary of values
    # fit_result.params is an lmfit Parameters object; values accessed via key lookups or .valuesdict()
    params_dict = fit_result.params.valuesdict()

    try:
        nsr = dispatch_map[model_type](target_osr, params_dict)
    except OverflowError as e:
        raise ValueError(
            f"Calibrated NSR overflowed ({e}) -- exceeds NSR_SANITY_MAX="
            f"{NSR_SANITY_MAX} (model_type={model_type!r}, "
            f"target_osr={target_osr!r}, fit params={params_dict!r}). "
            "Refusing to return it."
        ) from e

    if nsr > NSR_SANITY_MAX:
        raise ValueError(
            f"Calibrated NSR {nsr!r} exceeds NSR_SANITY_MAX={NSR_SANITY_MAX} "
            f"(model_type={model_type!r}, target_osr={target_osr!r}, "
            f"fit params={params_dict!r}). Refusing to return it."
        )

    return nsr