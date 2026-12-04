#!/usr/bin/env python3
"""The R switch and the long-shedder onset, exercised on real simulations.

    python tests/test_r_switch_onset.py [--data-dir /path/to/Data] [--quick]

R switch: transmission events per infectious host-day, per host type, split
where cumulative infections reach each threshold, against R / tau_inf with
tau_inf = tau_2 + tau_3 (tau_3_long for long shedders), the expression in
simplicity/extrande.py:get_helpers. A control simulation with the thresholds out of
reach is split at the same counts and must show no jump. Every reaction checks
a0 <= B, Extrande's bound.

Onset: no host infected before long_shedder_onset is a long shedder; right
after the step the susceptibles hold exactly round(n x ratio) long shedders;
the share among infections after it is long_shedders_ratio within its
binomial interval. The same with long_shedder_onset_at_switch, where the step
must fire once, on the pass right after the infection that brings cumulative
infections to R_switch_threshold, the pass on which the new beta takes effect.

--data-dir supplies reference.txt and any precomputed_A_exponentials_*.pkl
(default: this checkout's Data/), copied into
the scratch directory, which is named test_r_switch_onset_* and removed at exit.
--quick skips the simulations.
"""
import argparse
import atexit
import os
import shutil
import sys
import tempfile
from concurrent.futures import ProcessPoolExecutor

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

import numpy as np                                                # noqa: E402
import scipy.stats                                                # noqa: E402

import simplicity                                                 # noqa: E402
assert simplicity.__file__.startswith(os.path.join(ROOT, 'simplicity')), \
    f"imported {simplicity.__file__}, not this checkout's simplicity"
import simplicity.dir_manager as dm                               # noqa: E402

# The data directory is set before anything reads the reference genome:
# simplicity.phenotype.consensus reads it at import, and fetches it from NCBI
# when it is missing. Workers inherit the directory through the environment.
_ENV = 'TEST_R_SWITCH_ONSET_DATA'
_ap = argparse.ArgumentParser()
_ap.add_argument('--data-dir', default=os.path.join(ROOT, 'Data'))
_ap.add_argument('--quick', action='store_true')
ARGS = _ap.parse_known_args()[0]
if _ENV not in os.environ:
    _reference = os.path.join(ARGS.data_dir, 'reference.txt')
    if not os.path.isfile(_reference):
        raise SystemExit(f"no {_reference}: pass --data-dir holding reference.txt "
                         f"(get_reference would otherwise fetch it from NCBI)")
    _scratch = tempfile.mkdtemp(prefix='test_r_switch_onset_')
    atexit.register(shutil.rmtree, _scratch, True)
    os.environ[_ENV] = os.path.join(_scratch, 'Data')
    os.makedirs(os.environ[_ENV])
    shutil.copy(_reference, os.environ[_ENV])
    for _f in os.listdir(ARGS.data_dir):
        if _f.startswith('precomputed_A_exponentials_') and _f.endswith('.pkl'):
            shutil.copy(os.path.join(ARGS.data_dir, _f), os.environ[_ENV])
DATA = os.environ[_ENV]
dm.set_data_dir(DATA)
import simplicity.extrande as ex                                  # noqa: E402
import simplicity.population as pop                               # noqa: E402
import simplicity.population_model as SIDR                        # noqa: E402
import simplicity.settings_manager as sm                          # noqa: E402

fails = []


def check(label, ok, detail=''):
    if not ok:
        fails.append(label)
    print(f"  {'ok  ' if ok else 'FAIL'} {label:66s} {detail}")


BASE = dict(sm._STANDARD_VALUES_DEFAULTS, population_size=1000,
            infected_individuals_at_start=20, final_time=120,
            IH_virus_emergence_rate=0.1, nucleotide_substitution_rate=1e-4,
            nucleotide_substitution_rate_long=1e-3, max_runtime=3000, t_0=0)
SWITCH = dict(BASE, seed=11, R=1.5, R_long=1.5, long_shedders_ratio=0.3,
              tau_3_long=60.0, R_after_switch=2.5, R_switch_threshold=300,
              R_long_after_switch=4.5, R_long_switch_threshold=600)
CONTROL = dict(SWITCH, R_switch_threshold=10 ** 9, R_long_switch_threshold=10 ** 9)
SPLIT = {'standard': 300, 'long_shedder': 600}
ONSET = dict(BASE, seed=12, R=1.3, R_long=1.3, long_shedders_ratio=0.2,
             tau_3_long=60.0, long_shedder_onset=40.0)
AT_SWITCH = dict(BASE, seed=13, R=1.5, R_long=1.5, R_after_switch=1.04, R_switch_threshold=300,
                 long_shedders_ratio=0.2, tau_3_long=60.0, long_shedder_onset_at_switch=True)


def tau_inf(p, kind):
    return p['tau_2'] + (p['tau_3'] if kind == 'standard' else p['tau_3_long'])


def simulate(args):
    """One simulation in a worker, instrumented; returns plain summaries."""
    params, data_dir, label, split = args
    dm.set_data_dir(data_dir)
    dm.declare_outputs(('lineage_frequency', 'sequencing_data', 'simulation_trajectory'))
    from simplicity.simulation import Simplicity

    last = {}
    stats = dict(reactions=0, max_a0_over_B=0.0, switch=[], onset=None,
                 events={}, days={}, passes=0, onsets=0)
    orig_prop = SIDR.SIDR_propensities

    def propensities(population, *a):
        props, ps = orig_prop(population, *a)
        last['a0'] = sum(rate for _, rate, _ in props)
        return props, ps
    SIDR.SIDR_propensities = propensities

    def regime(population, kind):
        return 'after' if population.cumulative_infections >= split[kind] else 'before'

    orig_update_time = pop.Population.update_time

    def update_time(self, t):
        dt = t - self.time
        for kind, n in (('standard', self.infectious_standard),
                        ('long_shedder', self.infectious_long)):
            key = (kind, regime(self, kind))
            stats['days'][key] = stats['days'].get(key, 0.0) + n * dt
        stats['passes'] += 1
        orig_update_time(self, t)
    pop.Population.update_time = update_time

    orig_assign = pop.Population._assign_long_shedders

    def assign(self):
        orig_assign(self)
        stats['onsets'] += 1
        ind = self.individuals
        sus, res = sorted(self.susceptibles_i), sorted(self.reservoir_i)
        ever = [i for i, x in ind.items() if x['state'] != 'susceptible']
        stats['onset'] = dict(
            time=self.time, n_sus=len(sus), pass_=stats['passes'],
            cumulative=self.cumulative_infections,
            n_long_sus=sum(ind[i]['type'] == 'long_shedder' for i in sus),
            n_res=len(res), n_long_res=sum(ind[i]['type'] == 'long_shedder' for i in res),
            ever_infected=len(ever),
            long_ever_infected=sum(ind[i]['type'] == 'long_shedder' for i in ever),
            max_range_long=sorted({int(x['IH_lineages_max']) for x in ind.values()
                                   if x['type'] == 'long_shedder'}),
            max_range_std=sorted({int(x['IH_lineages_max']) for x in ind.values()
                                  if x['type'] == 'standard'}))
    pop.Population._assign_long_shedders = assign

    orig_helpers = ex.get_helpers

    def get_helpers(*a, **k):
        h = orig_helpers(*a, **k)
        step, betas = h['reaction_step'], h['betas']

        def reaction_step(population, B):
            before = betas(population)
            reg = {kind: regime(population, kind) for kind in split}
            rid = step(population, B)
            stats['reactions'] += 1
            stats['max_a0_over_B'] = max(stats['max_a0_over_B'], last['a0'] / B)
            if rid in ('infection_standard', 'infection_long'):
                kind = 'standard' if rid == 'infection_standard' else 'long_shedder'
                key = (kind, reg[kind])
                stats['events'][key] = stats['events'].get(key, 0) + 1
            after = betas(population)
            if after != before:
                stats['switch'].append(dict(time=population.time, before=before, after=after,
                                            cumulative=population.cumulative_infections,
                                            pass_=stats['passes']))
            return rid
        h['reaction_step'] = reaction_step
        return h
    ex.get_helpers = get_helpers

    out = os.path.join(data_dir, f'test_r_switch_onset_out_{label}')
    os.makedirs(out, exist_ok=True)
    sim = Simplicity(params, out, label)
    sim.run()
    p = sim.population
    hosts = {i: (x['type'], x['t_infection'], x['parent'])
             for i, x in p.individuals.items() if x['state'] != 'susceptible'}
    stats['hosts'] = hosts
    stats['final_time'] = p.time
    stats['cumulative'] = p.cumulative_infections
    return label, stats


def poisson_ci(k, days):
    lo = scipy.stats.chi2.ppf(0.025, 2 * k) / 2 if k else 0.0
    hi = scipy.stats.chi2.ppf(0.975, 2 * k + 2) / 2
    return lo / days, hi / days


def report_switch(stats, params, label, expect_jump):
    print(f"\n-- R switch: {label} --")
    check(f'{label}: a0 <= B on every reaction ({stats["reactions"]} reactions)',
          stats['max_a0_over_B'] <= 1 + 1e-12, f"max a0/B = {stats['max_a0_over_B']:.4f}")
    hosts = stats['hosts']
    for kind, R, R2, sw in (('standard', 'R', 'R_after_switch', 'R_switch_threshold'),
                            ('long_shedder', 'R_long', 'R_long_after_switch',
                             'R_long_switch_threshold')):
        tau = tau_inf(params, kind)
        cis = {}
        for reg in ('before', 'after'):
            k = stats['events'].get((kind, reg), 0)
            d = stats['days'].get((kind, reg), 0.0)
            want = (params[R2] if expect_jump and reg == 'after' else params[R]) / tau
            lo, hi = poisson_ci(k, d) if d else (np.nan, np.nan)
            print(f"     {kind:12s} {reg:6s}: {k:5d} events / {d:9.1f} infectious host-days "
                  f"= {k / d if d else np.nan:.4f}/d  95% CI [{lo:.4f}, {hi:.4f}]  "
                  f"R/tau = {want:.4f}")
            check(f'{label}: {kind} {reg} switch rate within its 95% CI of R/tau',
                  d > 0 and lo <= want <= hi)
            cis[reg] = (lo, hi)
        if expect_jump:
            check(f'{label}: {kind} rate jumps (before and after 95% CIs disjoint)',
                  cis['before'][1] < cis['after'][0] or cis['after'][1] < cis['before'][0])
        # the output's own record: transmissions by transmitter type agree
        # with the events counted at the reaction
        n_out = sum(1 for t, _, par in hosts.values()
                    if par not in ('root', None) and hosts[par][0] == kind)
        n_ev = sum(v for (kd, _), v in stats['events'].items() if kd == kind)
        check(f'{label}: {kind} transmissions in the host record = events counted',
              n_out == n_ev, f"{n_out} vs {n_ev}")
    if expect_jump:
        sw = stats['switch']
        got = [(s['cumulative'], s['before'], s['after']) for s in sw]
        print(f"     switches: {[(round(s['time'], 3), s['cumulative']) for s in sw]}")
        check(f'{label}: beta_standard switched once, at R_switch_threshold',
              sum(1 for c, b, a in got if b[0] != a[0]) == 1
              and any(c == params['R_switch_threshold'] and b[0] != a[0] for c, b, a in got))
        check(f'{label}: beta_long switched once, at R_long_switch_threshold',
              sum(1 for c, b, a in got if b[1] != a[1]) == 1
              and any(c == params['R_long_switch_threshold'] and b[1] != a[1]
                      for c, b, a in got))
    else:
        check(f'{label}: no switch with the thresholds out of reach', not stats['switch'])


def report_onset(stats, params, at_switch=False):
    print(f"\n-- long-shedder onset{' at the R switch' if at_switch else ''} --")
    o = stats['onset']
    ratio = params['long_shedders_ratio']
    if at_switch:
        sw = stats['switch'][0]
        threshold = params['R_switch_threshold']
        print(f"     beta switched at t = {sw['time']:.4f} (pass {sw['pass_']}, cumulative "
              f"{sw['cumulative']}); onset step at t = {o['time']:.4f} (pass {o['pass_']}, "
              f"cumulative {o['cumulative']})")
        check('the onset step ran once', stats['onsets'] == 1, f"{stats['onsets']}")
        check('on the pass right after the threshold infection, at the threshold count',
              o['pass_'] == sw['pass_'] + 1 and o['cumulative'] == sw['cumulative'] == threshold)
        before = lambda ti: ti <= sw['time']
        hosts = sorted(stats['hosts'].values(), key=lambda h: h[1])
        check('the first R_switch_threshold infections, the starting infected included, are all standard',
              len([h for h in hosts if before(h[1])]) == threshold
              and all(t == 'standard' for t, ti, _ in hosts if before(ti)),
              f"{sum(before(ti) for _, ti, _ in hosts)} hosts up to the switch")
    else:
        T = params['long_shedder_onset']
        check('the onset step ran once, at the first time >= long_shedder_onset',
              o is not None and o['time'] >= T and stats['onsets'] == 1,
              f"t = {o and o['time']:.4f}")
        before = lambda ti: ti < T
    want = int(round(o['n_sus'] * ratio))
    check('susceptibles right after it: exactly round(n x ratio) long shedders',
          o['n_long_sus'] == want,
          f"{o['n_long_sus']}/{o['n_sus']} = {o['n_long_sus'] / o['n_sus']:.4f}, want {want}")
    lo, hi = scipy.stats.binom.interval(0.999, o['n_res'], ratio)
    check('reservoir: i.i.d. at ratio (99.9% binomial range)', lo <= o['n_long_res'] <= hi,
          f"{o['n_long_res']}/{o['n_res']} = {o['n_long_res'] / o['n_res']:.4f}")
    check('no host infected by then is a long shedder',
          o['long_ever_infected'] == 0, f"{o['ever_infected']} hosts ever infected")
    check('long shedders carry IH_lineages_max 5-15, standard 1-4',
          set(o['max_range_long']) <= set(range(5, 16))
          and set(o['max_range_std']) <= set(range(1, 5)),
          f"{o['max_range_long']} / {o['max_range_std']}")
    hosts = stats['hosts'].values()
    pre = [t for t, ti, _ in hosts if before(ti)]
    post = [t for t, ti, _ in hosts if not before(ti)]
    check('every host infected before the onset is standard',
          all(t == 'standard' for t in pre), f"{len(pre)} hosts")
    n_long = sum(t == 'long_shedder' for t in post)
    ci = scipy.stats.binomtest(n_long, len(post), ratio).proportion_ci(0.95)
    check('long-shedder share of infections after the onset ~ ratio (95% CI)',
          ci.low <= ratio <= ci.high,
          f"{n_long}/{len(post)} = {n_long / len(post):.4f}, CI [{ci.low:.4f}, {ci.high:.4f}]")


def quick_checks(data_dir):
    print("-- quick checks, no simulation --")
    dm.set_data_dir(data_dir)
    dm.declare_outputs(())

    class Stub:
        cumulative_infections = 0
    h = ex.get_helpers('immune_waning', SWITCH, None, None)
    b_s, b_l = SWITCH['R'] / tau_inf(SWITCH, 'standard'), SWITCH['R_long'] / tau_inf(SWITCH, 'long')
    b_s2 = SWITCH['R_after_switch'] / tau_inf(SWITCH, 'standard')
    b_l2 = SWITCH['R_long_after_switch'] / tau_inf(SWITCH, 'long')
    got = []
    for n in (299, 300, 599, 600):
        Stub.cumulative_infections = n
        got.append(h['betas'](Stub))
    check('betas switch at each threshold, independently',
          got == [(b_s, b_l), (b_s2, b_l), (b_s2, b_l), (b_s2, b_l2)])
    h0 = ex.get_helpers('immune_waning', dict(BASE, seed=0), None, None)
    Stub.cumulative_infections = 10 ** 9
    check('with no switch set, betas are R / tau whatever the count',
          h0['betas'](Stub) == (BASE['R'] / tau_inf(BASE, 'standard'),
                                BASE['R_long'] / tau_inf(BASE, 'long')))
    for bad, needle in ((dict(R_after_switch=2.0), 'set together'),
                        (dict(R_long_switch_threshold=5), 'set together'),
                        (dict(R_after_switch=2.0, R_switch_threshold=0.5), 'integer'),
                        (dict(R_after_switch=-1.0, R_switch_threshold=5), 'R_after_switch'),
                        (dict(long_shedder_onset=-1.0), 'long_shedder_onset'),
                        (dict(long_shedder_onset_at_switch=True, long_shedders_ratio=0.2),
                         'needs R_switch_threshold'),
                        (dict(AT_SWITCH, long_shedder_onset=5.0), 'needs long_shedder_onset 0'),
                        (dict(AT_SWITCH, long_shedders_ratio=0.0), 'long_shedders_ratio > 0'),
                        (dict(long_shedder_onset_at_switch=1), 'true or false')):
        try:
            ex.get_helpers('immune_waning', {**BASE, 'seed': 0, **bad}, None, None)
            msg = ''
        except ValueError as exc:
            msg = str(exc)
        check(f'refused at run start: {needle}', needle in msg)
    check('folder abbreviations', sm.generate_filename_from_params(dict(
        R_after_switch=2.0, R_switch_threshold=300, R_long_after_switch=1.0,
        R_long_switch_threshold=400, long_shedder_onset=30.0, long_shedder_onset_at_switch=True)),
        'LSsw_True_R2_2_Rsw_300_Rl2_1_Rlsw_400_LSon_30.json')
    check('the toggle off adds nothing to the folder name',
          sm.simulation_stem({'id': 0, 'parameters': dict(long_shedder_onset_at_switch=False)},
                             sm._STANDARD_VALUES_DEFAULTS), 'sim_000__standard_values')

    small = dict(ONSET, population_size=200)
    p = pop.create_population(dict(small, seed=3))
    types = {x['type'] for x in p.individuals.values()}
    maxes = {int(x['IH_lineages_max']) for x in p.individuals.values()}
    check('onset > 0: every host created standard, IH_lineages_max 1-4',
          types == {'standard'} and maxes <= {1, 2, 3, 4}, f"{types} {sorted(maxes)}")
    p.update_time(small['long_shedder_onset'] - 1e-6)
    check('no step before the onset', {x['type'] for x in p.individuals.values()} == {'standard'})
    p.update_time(small['long_shedder_onset'])
    n_sus = len(p.susceptibles_i)
    n_long = sum(p.individuals[i]['type'] == 'long_shedder' for i in p.susceptibles_i)
    check('step at the onset: susceptibles hold round(n x ratio)',
          n_long == round(n_sus * small['long_shedders_ratio']), f"{n_long}/{n_sus}")
    check('the starting infected stay standard', all(p.individuals[i]['type'] == 'standard'
                                     for i in p.infected_i))
    before = {i: x['type'] for i, x in p.individuals.items()}
    p.update_time(small['long_shedder_onset'] + 5)
    check('the step runs once', before == {i: x['type'] for i, x in p.individuals.items()})
    p0 = pop.create_population(dict(small, seed=3, long_shedder_onset=0.0))
    check('onset 0: long shedders assigned at creation, as before',
          sum(x['type'] == 'long_shedder' for i, x in p0.individuals.items() if i < 200)
          == round(200 * small['long_shedders_ratio']))
    check('cumulative_infections = infected + diagnosed + recovered, the starting infected included',
          p0.cumulative_infections == small['infected_individuals_at_start'])

    small = dict(AT_SWITCH, population_size=200, R_switch_threshold=25)
    p = pop.create_population(dict(small, seed=3))
    check('onset at the switch: every host created standard',
          {x['type'] for x in p.individuals.values()} == {'standard'})
    p.update_time(50.0)
    check('no step on any day while cumulative infections are below the threshold',
          {x['type'] for x in p.individuals.values()} == {'standard'})
    p.recovered += 5
    p.update_time(50.1)
    n_sus = len(p.susceptibles_i)
    n_long = sum(p.individuals[i]['type'] == 'long_shedder' for i in p.susceptibles_i)
    check('step once the count reaches the threshold: round(n x ratio) of susceptibles',
          n_long == round(n_sus * small['long_shedders_ratio']), f"{n_long}/{n_sus}")
    p = pop.create_population(dict(small, seed=3, R_switch_threshold=20))
    p.update_time(0.01)
    check('a threshold at or below the starting infected: the step on the first pass, they stay standard',
          any(x['type'] == 'long_shedder' for x in p.individuals.values())
          and all(p.individuals[i]['type'] == 'standard' for i in p.infected_i))


if __name__ == '__main__':
    quick_checks(DATA)
    if not ARGS.quick:
        jobs = [(SWITCH, DATA, 'switch', SPLIT), (CONTROL, DATA, 'control', SPLIT),
                (ONSET, DATA, 'onset', SPLIT), (AT_SWITCH, DATA, 'at_switch', SPLIT)]
        with ProcessPoolExecutor(max_workers=2, max_tasks_per_child=1) as pool:
            results = dict(pool.map(simulate, jobs))
        report_switch(results['switch'], SWITCH, 'switch', True)
        report_switch(results['control'], CONTROL, 'control', False)
        report_onset(results['onset'], ONSET)
        report_onset(results['at_switch'], AT_SWITCH, at_switch=True)
    print('\nR SWITCH / ONSET PASSED' if not fails else f'\nFAILED: {fails}')
    raise SystemExit(1 if fails else 0)
