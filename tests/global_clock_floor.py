#!/usr/bin/env python3
'''Where does cal_2's global clock come from when NSR is small?

Test_R_switch #20261208-1819's cal_2 measured OSR 0.000597 at NSR 4.8e-6
(~125x NSR) and a power-law exponent of 0.40. This runs cal_2's own simulation
(build_cal2_settings, Test_R_switch.json) at NSR 0 and a few low and
calibrated values, and decomposes each seed's slope.

Two arms, same seeds, same builder output:
    pipeline   cal_2 exactly.
    neutral    the same, with phenotype.update.fitness_from_distance held at
               1.0 in the simulation process: every host transmits with equal
               weight. A counterfactual, not the pipeline.

Per seed (test_global_clock_floor_per_seed.csv):
    osr_cal2         impact_long_shedders_cal_2._std_seed_osr_row: what cal_2
                     fits (NaN when the min_seq/min_len gate drops the seed)
    osr_ungated      nsr_range_finder.ungated_osr(2, ...)
    osr_icpt, icpt   the same points, regression with an intercept
    osr_host_slot    one point per diagnosed host, its slot-weighted mean
                     distance (the v2.6.18 estimator applied to the global clock)
    osr_host_distinct  one point per host, mean over its distinct genomes
    osr_pre_switch   through-origin slope on points before the R switch
    neutral_ratio    mean distance / mean(NSR * t): 1 if the sampled genomes
                     carry what NSR alone puts on one lineage
    excess_subs      mean substitutions per row above NSR * t * L
    events, expected_events   mutation events in phylogenetic_data vs
                     NSR * L * slot-years (copies histories): 1 if mutation
                     follows NSR and nothing else creates substitutions
    supply_per_site_y  events / L / years run: the population's mutation supply

Run from the repo root:
    python tests/global_clock_floor.py --smoke              # local, tiny
    sbatch ... tests/global_clock_floor.sh                  # Curta (see that file)
'''
import argparse
import contextlib
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(HERE)
PIPE = os.path.join(REPO, 'scripts', 'experiments_pipeline')
sys.path[:0] = [REPO, PIPE]

DEFAULT_SETTINGS = os.path.join(REPO, 'scripts', 'experiments_settings',
                                'Test_R_switch.json')
NSRS = [0.0, 4.8e-6, 1.9e-5, 1.2e-4, 1.2e-3]
ARMS = ('pipeline', 'neutral')
NAME = 'test_global_clock_floor_#1'
SMOKE_NAME = 'test_global_clock_floor_smoke_#1'
SMOKE = dict(population_size=300, infected_individuals_at_start=10,
             final_time=365, R_switch_threshold=270)
MIN_SEQ, MIN_LEN = 30, 100


def _activate(settings):
    sys.path.insert(0, PIPE)
    import experiment_settings as es
    es.activate(settings)


def group_name(arm):
    return f'test_global_clock_floor_{arm}'


def builder(seeds, smoke):
    '''cal_2's builder, two named groups (one per arm) at NSRS.'''
    import impact_long_shedders_config as cfg
    cfg.set_calibration_output_env()
    make = cfg.build_cal2_settings(seeds, cfg.NSR_RANGES['cal_std'],
                                   consensus=cfg.SETTINGS['consensus'])

    def settings():
        varying, fixed, n = make()
        assert len(varying['_scenario_groups']) == 1
        if smoke:
            fixed.update(SMOKE)
        groups = [{'name': group_name(a), 'nucleotide_substitution_rate': list(NSRS)}
                  for a in ARMS]
        return {'_scenario_groups': groups}, fixed, n
    return settings


class _NoRun:
    @staticmethod
    def run_seeded_simulations(*a, **k):
        return None


def setup(name, seeds, smoke):
    from simplicity.runme import run_experiment_phase
    run_experiment_phase(name, builder(seeds, smoke), simplicity_runner=_NoRun,
                         append=False)


def repeats(name):
    import simplicity.jobs as jobs
    return jobs.all_repeats(name)


@contextlib.contextmanager
def arm_patch(arm):
    import simplicity.phenotype.update as pu
    original = pu.fitness_from_distance
    if arm == 'neutral':
        pu.fitness_from_distance = lambda population, d: 1.0
    try:
        yield
    finally:
        pu.fitness_from_distance = original


def run_task(name, i):
    import impact_long_shedders_config as cfg
    from simplicity.runners.unit_run import run_seeded_simulation
    cfg.set_calibration_output_env()
    group, record = repeats(name)[i]
    arm = group.rsplit('_', 1)[1]
    print(f'[test_global_clock_floor] task {i}: {group} {record["stem"]} '
          f'seed {record["seed"]} arm={arm}', flush=True)
    with arm_patch(arm):
        run_seeded_simulation(name, group, record['index'])


# ---------------------------------------------------------------- measuring

def _slope0(x, y):
    import numpy as np
    x, y = np.asarray(x, float), np.asarray(y, float)
    sxx = float((x * x).sum())
    return float((x * y).sum() / sxx) if sxx > 0 else float('nan')


def _slot_years(ind, end_day):
    '''Sum over standard hosts and lineages of copies x days, in years.'''
    total = 0.0
    for _, r in ind.iterrows():
        if r['type'] != 'standard' or not isinstance(r['IH_lineages_trajectory'], dict):
            continue
        for traj in r['IH_lineages_trajectory'].values():
            hist = traj.get('copies') if isinstance(traj, dict) else None
            if not hist:
                continue
            for (t0, n), nxt in zip(hist, list(hist[1:]) + [[end_day, 0]]):
                total += n * max(0.0, min(nxt[0], end_day) - t0)
    return total / 365.25


def measure(task):
    ssod, nsr, arm, sim_name, threshold = task
    import numpy as np
    import simplicity.output_manager as om
    import simplicity.phenotype.distance as dis
    import impact_long_shedders_cal_2 as cal2
    import nsr_range_finder as nrf
    L = len(dis.reference)
    tag, row = cal2._std_seed_osr_row((ssod, nsr, sim_name, MIN_SEQ, MIN_LEN))
    out = dict(arm=arm, nsr=nsr, seed=os.path.basename(ssod), ssod=ssod,
               cal2_tag=tag,
               osr_cal2=row['observed_substitution_rate'] if tag == 'row' else np.nan,
               osr_ungated=nrf.ungated_osr(2, ssod))
    end_day = om.read_final_time(ssod)
    out['final_time'] = end_day
    reg = om.read_sequencing_data_regression(ssod)
    reg = reg[reg['individual_type'] == 'standard']
    x, y = reg['Sequencing_time'].to_numpy(float), reg['Distance_from_root'].to_numpy(float)
    out.update(n_rows=len(reg), n_hosts=int(reg['individual_index'].nunique()),
               mean_t_y=float(x.mean()) if len(x) else np.nan,
               mean_subs=float(y.mean() * L) if len(y) else np.nan,
               frac_rows_mutated=float((y > 0).mean()) if len(y) else np.nan)
    if len(x) >= 2:
        b, a = np.polyfit(x, y, 1)
        out.update(osr_icpt=float(b), icpt=float(a))
    if len(x) and nsr > 0:
        out['neutral_ratio'] = float(y.mean() / (nsr * x.mean()))
    out['excess_subs'] = (float((y.mean() - nsr * x.mean()) * L)
                          if len(x) else np.nan)

    ind = om.read_individuals_data(ssod)
    phylo = om.read_phylogenetic_data(ssod)
    genome = dict(zip(phylo['Lineage_name'], phylo['Genome']))
    dx, ds, dd = [], [], []
    for _, r in ind.iterrows():
        td = r.get('t_diagnosis')
        if r['type'] != 'standard' or td is None or (isinstance(td, float) and np.isnan(td)):
            continue
        lins = r['IH_lineages'] or []
        d = [dis.hamming(genome.get(l, {})) for l in lins]
        if not d:
            continue
        distinct = {}
        for l, v in zip(lins, d):
            distinct[tuple(sorted(genome.get(l, {}).items()))] = v
        dx.append(round(float(td) / 365.25, 4))
        ds.append(np.mean(d) / L)
        dd.append(np.mean(list(distinct.values())) / L)
    out.update(osr_host_slot=_slope0(dx, ds), osr_host_distinct=_slope0(dx, dd),
               n_diag_hosts=len(dx))

    t_inf = np.sort(ind['t_infection'].dropna().to_numpy(float))
    t_sw = float(t_inf[threshold - 1]) / 365.25 if threshold and len(t_inf) >= threshold else np.nan
    out['t_switch_y'] = t_sw
    pre = x < t_sw if np.isfinite(t_sw) else np.zeros(len(x), bool)
    out['osr_pre_switch'] = _slope0(x[pre], y[pre]) if pre.sum() >= 2 else np.nan
    out['n_pre_switch'] = int(pre.sum())

    events = int(phylo['Lineage_parent'].notna().sum())
    sy = _slot_years(ind, end_day)
    out.update(events=events, slot_years=sy, expected_events=nsr * L * sy,
               supply_per_site_y=events / L / (end_day / 365.25) if end_day else np.nan,
               n_infected_ever=len(t_inf),
               max_lineage_subs=int(max((dis.hamming(g) for g in phylo['Genome']), default=0)))
    return out


def report(name, workers, out_dir):
    import numpy as np
    import pandas as pd
    import simplicity.dir_manager as dm
    import simplicity.settings_manager as sm
    import simplicity.output_manager as om
    tasks = []
    for arm in ARMS:
        for sod in dm.get_simulation_output_dirs(name, group=group_name(arm)):
            nsr = float(sm.get_parameter_value_from_simulation_output_dir(
                sod, 'nucleotide_substitution_rate'))
            thr = sm.get_parameter_value_from_simulation_output_dir(sod, 'R_switch_threshold')
            for ssod in dm.get_seeded_simulation_output_dirs(sod):
                if os.path.isfile(os.path.join(ssod, 'final_time.csv')):
                    tasks.append((ssod, nsr, arm, os.path.basename(sod),
                                  int(thr) if thr else None))
    print(f'[test_global_clock_floor] {len(tasks)} finished seeds', flush=True)
    if workers > 1:
        from multiprocessing import Pool
        with Pool(workers) as p:
            rows = p.map(measure, tasks)
    else:
        rows = [measure(t) for t in tasks]
    df = pd.DataFrame(rows).sort_values(['arm', 'nsr', 'seed'])
    # cal_2 applies detect_sod_outliers per simulation before the fit
    df['cal2_outlier'] = 0
    for (arm, nsr), g in df[df['cal2_tag'] == 'row'].groupby(['arm', 'nsr']):
        f = om.detect_sod_outliers(g.rename(columns={'osr_cal2': 'observed_substitution_rate'}))
        df.loc[f.index, 'cal2_outlier'] = f['is_outlier']
    os.makedirs(out_dir, exist_ok=True)
    df.to_csv(os.path.join(out_dir, 'test_global_clock_floor_per_seed.csv'), index=False)

    kept = df['osr_cal2'].where((df['cal2_tag'] == 'row') & (df['cal2_outlier'] == 0))
    df['osr_cal2_fitted'] = kept
    cols = ['osr_cal2_fitted', 'osr_ungated', 'osr_icpt', 'icpt', 'osr_host_slot',
            'osr_host_distinct', 'osr_pre_switch', 'neutral_ratio', 'excess_subs',
            'mean_subs', 'frac_rows_mutated', 'events', 'expected_events',
            'supply_per_site_y', 'n_rows', 'n_hosts', 'final_time', 't_switch_y']
    summ = df.groupby(['arm', 'nsr'])[cols].mean()
    summ['n_seeds'] = df.groupby(['arm', 'nsr']).size()
    summ['n_gated'] = df.groupby(['arm', 'nsr'])['cal2_tag'].apply(lambda s: int((s != 'row').sum()))
    summ['osr_over_nsr'] = summ['osr_ungated'] / summ.index.get_level_values('nsr')
    summ['events_over_expected'] = summ['events'] / summ['expected_events']
    summ = summ.replace([np.inf, -np.inf], np.nan)
    summ.to_csv(os.path.join(out_dir, 'test_global_clock_floor_summary.csv'))
    with pd.option_context('display.width', 250, 'display.max_columns', 40,
                           'display.float_format', '{:.4g}'.format):
        print(summ.T)
    print(f'[test_global_clock_floor] written to {out_dir}')
    return summ


def main():
    p = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    p.add_argument('mode', nargs='?', choices=['setup', 'count', 'task', 'report'])
    p.add_argument('--smoke', action='store_true',
                   help='setup + every task + report in this process, '
                        f'{SMOKE["population_size"]} people, {SMOKE["final_time"]} d')
    p.add_argument('--settings', default=DEFAULT_SETTINGS)
    p.add_argument('--seeds', type=int, help='seeds per NSR and arm (default 10; --smoke 2)')
    p.add_argument('--index', type=int)
    p.add_argument('--workers', type=int,
                   default=int(os.environ.get('SLURM_CPUS_PER_TASK', 1)))
    p.add_argument('--data-dir', help='Data/ root (default: the repo\'s)')
    a = p.parse_args()
    _activate(a.settings)
    import simplicity.dir_manager as dm
    import simplicity.settings_manager as sm
    if a.data_dir:
        dm.set_data_dir(a.data_dir)
        sm._data_dir = a.data_dir
    name = SMOKE_NAME if a.smoke else NAME
    seeds = a.seeds or (2 if a.smoke else 10)
    out_dir = os.path.join(dm.get_data_dir(), name.replace('_#', '_report_'))
    if a.smoke:
        setup(name, seeds, smoke=True)
        for i in range(len(repeats(name))):
            run_task(name, i)
        report(name, 1, out_dir)
    elif a.mode == 'setup':
        setup(name, seeds, smoke=False)
        print(f'[test_global_clock_floor] {len(repeats(name))} tasks')
    elif a.mode == 'count':
        print(len(repeats(name)))
    elif a.mode == 'task':
        i = a.index if a.index is not None else int(os.environ['SLURM_ARRAY_TASK_ID'])
        run_task(name, i)
    elif a.mode == 'report':
        report(name, a.workers, out_dir)
    else:
        p.error('give a mode or --smoke')
    return 0


if __name__ == '__main__':
    sys.exit(main())
