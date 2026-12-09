#!/usr/bin/env python3
"""The experiment settings file: what the config loads from it, what the
pipeline records, and the reservoir it implies.

    python tests/test_experiment_settings.py

No simulation runs. Scratch files are named test_experiment_settings_* and
removed at exit.
"""
import argparse
import atexit
import contextlib
import io
import hashlib
import json
import os
import shutil
import subprocess
import sys
import tempfile

REPO = os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), os.pardir))
PIPE = os.path.join(REPO, 'scripts', 'experiments_pipeline')
sys.path[:0] = [REPO, PIPE]

import simplicity                                                 # noqa: E402
assert simplicity.__file__.startswith(os.path.join(REPO, 'simplicity')), simplicity.__file__
import simplicity.dir_manager as dm                               # noqa: E402
import simplicity.population as pop                               # noqa: E402
import simplicity.settings_manager as sm                          # noqa: E402

import experiment_settings as es                                  # noqa: E402
import impact_long_shedders_config as cfg                         # noqa: E402
import run_impact_long_shedders_pipeline as runner                # noqa: E402

SCRATCH = tempfile.mkdtemp(prefix='test_experiment_settings_')
atexit.register(shutil.rmtree, SCRATCH, True)
shutil.copytree(os.path.join(dm.get_data_dir(), '00_Reference_parameters'),
                os.path.join(SCRATCH, 'Data', '00_Reference_parameters'))
dm.set_data_dir(os.path.join(SCRATCH, 'Data'))

fails = []


def check(label, got, want):
    ok = got == want
    if not ok:
        fails.append(label)
    print(f"  {'ok  ' if ok else 'FAIL'} {label:60s} got={got!r}")


def default():
    return json.loads(json.dumps(es.load(es.DEFAULT_SETTINGS)))


def scratch_file(name, s):
    path = os.path.join(SCRATCH, f'test_experiment_settings_{name}.json')
    with open(path, 'w') as fh:
        json.dump(s, fh)
    return path


def test_config_reads_the_file():
    """Every value the config builds from comes out of the file it loaded."""
    s = es.load(cfg.SETTINGS_PATH)
    check('without the env var the config loads the default file',
          cfg.SETTINGS_PATH, os.path.abspath(es.DEFAULT_SETTINGS))
    p = s['population']
    check('population_size', cfg.POPULATION_SIZE, p['population_size'])
    check('infected_individuals_at_start', cfg.INFECTED_AT_START,
          p['infected_individuals_at_start'])
    check('USER_FIXED_PARAMS', cfg.USER_FIXED_PARAMS,
          {'population_size': p['population_size'],
           'infected_individuals_at_start': p['infected_individuals_at_start'],
           'R': p['R'], 'final_time': p['final_time'],
           'IH_virus_emergence_rate': p['IH_virus_emergence_rate']})
    check('cal_1 R and window', (cfg.CAL1_ISOLATED_FIXED_PARAMS['R'], cfg.CAL1_FINAL_TIME,
                                 cfg.CAL1_MIN_CYCLES),
          (s['cal_1']['R'], s['cal_1']['final_time'], s['cal_1']['min_cycles']))
    check('cal_2 window is the experiment phase\'s', cfg.CAL2_FINAL_TIME, p['final_time'])
    check('NSR ranges', cfg.NSR_RANGES,
          {'cal_long': s['cal_1']['nsr_long'], 'cal_std': s['cal_2']['nsr_std']})
    check('scenarios', cfg.SCENARIOS, s['scenarios'])
    check('no per-group cal_1 range unless the file names one', cfg.CAL1_GROUP_RANGES,
          s['cal_1']['nsr_long_groups'])
    check('auto calibration off unless the file turns it on',
          cfg.AUTO_CALIBRATION, es.OPTIONAL_SECTIONS['auto_calibration'])
    check('the code-level default consensus does not follow the file',
          cfg.DEFAULT_CONSENSUS, 'distribution')


def test_validation():
    """A file the pipeline cannot use is refused, naming the field."""
    cases = {
        'unknown top-level key': (lambda s: s.update(extra=1), "unknown key 'extra'"),
        'missing section': (lambda s: s.pop('seeds'), "missing 'seeds'"),
        'misspelt nested key': (lambda s: s['population'].update(Rr=1.0), "unknown key 'Rr'"),
        'I0 not below N': (lambda s: s['population'].update(infected_individuals_at_start=3000),
                           'must be below population_size'),
        'bool is not an integer': (lambda s: s['seeds'].update(cal=True), 'seeds.cal'),
        'control with a shedding duration': (
            lambda s: s['scenarios'][0].update(inf_duration_long=63.0), 'must be null'),
        'long scenario without R_long': (lambda s: s['scenarios'][1].update(R_long=None),
                                         'R_long'),
        'duplicate scenario names': (lambda s: s['scenarios'][2].update(name='SOT'),
                                     'duplicate names'),
        'a name that would nest a directory': (
            lambda s: s['scenarios'][1].update(name='SOT/x'), 'name must be'),
        'prevalence above 1': (lambda s: s['scenarios'][1].update(long_shedders_ratio=1.5),
                               'long_shedders_ratio'),
        'sweep max not above min': (lambda s: s['cal_2']['nsr_std'].update(max=1e-6),
                                    'must exceed min'),
        'a one-point sweep': (lambda s: s['cal_1']['nsr_long'].update(steps=1), 'steps'),
        'bad Slurm memory': (lambda s: s['slurm'].update(mem='3 GB'), 'slurm.mem'),
        'bad Slurm time': (lambda s: s['slurm'].update(time='5h'), 'slurm.time'),
        'unknown consensus': (lambda s: s.update(consensus='mode'), 'consensus'),
        'the old schema, with exp_num': (lambda s: s.update(schema=1, exp_num=2), 'schema'),
        'a per-group range for no group': (
            lambda s: s['cal_1'].update(nsr_long_groups={'HIV_low': {'min': 1e-4, 'max': 1e-3,
                                                                     'steps': 5}}),
            "cal_1.nsr_long_groups 'HIV_low': not a cal_1 group"),
        'one group named twice': (
            lambda s: s['cal_1'].update(nsr_long_groups={
                'HIV_low+HIV_high': {'min': 1e-4, 'max': 1e-3, 'steps': 5},
                'HIV_high+HIV_low': {'min': 1e-4, 'max': 1e-3, 'steps': 5}}), 'the same group'),
        'a per-group range without steps': (
            lambda s: s['cal_1'].update(nsr_long_groups={'SOT': {'min': 1e-4, 'max': 1e-3}}),
            "cal_1.nsr_long_groups 'SOT': missing 'steps'"),
        'a per-group range upside down': (
            lambda s: s['cal_1'].update(nsr_long_groups={'SOT': {'min': 1e-3, 'max': 1e-4,
                                                                 'steps': 5}}),
            'must exceed min'),
        'auto calibration with 4 sweep points': (
            lambda s: s.update(auto_calibration={'steps': 4}), 'auto_calibration.steps'),
        'auto calibration with 1 seed': (
            lambda s: s.update(auto_calibration={'seeds': 1}), 'auto_calibration.seeds'),
        'auto calibration on as a string': (
            lambda s: s.update(auto_calibration={'enabled': 'yes'}), 'auto_calibration.enabled'),
        'a misspelt auto calibration key': (
            lambda s: s.update(auto_calibration={'loops': 2}), "unknown key 'loops'"),
    }
    check('the default file is valid', es.validate(default()), [])
    for label, (mutate, needle) in cases.items():
        s = default()
        mutate(s)
        errs = es.validate(s)
        check(f'refused: {label}', any(needle in e for e in errs), True)
    s = default()
    s['population']['R'] = 1
    check('an integer R is stored as a float', type(es.check(s)['population']['R']), float)
    s = default()
    s['cal_1']['nsr_long_groups'] = {'HIV_high+HIV_low': {'min': 1, 'max': 2, 'steps': 5},
                                     'edge_case': {'min': 1e-4, 'max': 1e-3, 'steps': 7}}
    s['auto_calibration'] = {'enabled': True, 'wide_orders': 2}
    check('per-group ranges, in any name order, and a partial auto section are valid',
          es.validate(s), [])
    n = es.check(s)
    check('auto calibration keys left out take their defaults',
          n['auto_calibration'], dict(es.OPTIONAL_SECTIONS['auto_calibration'],
                                      enabled=True, wide_orders=2.0))
    check('per-group bounds are stored as floats',
          type(n['cal_1']['nsr_long_groups']['HIV_high+HIV_low']['min']), float)
    sp = sm.read_standard_parameters_values()
    by_pair = cfg.cal1_ranges(sp, groups=n['cal_1']['nsr_long_groups'])
    labels = cfg.cal1_group_labels(sp)
    check('cal1_ranges: each group its own, the rest cal_1.nsr_long',
          {l: by_pair[p] for l, p in labels.items()},
          {'SOT': cfg.NSR_RANGES['cal_long'],
           'HIV_low+HIV_high': {'min': 1.0, 'max': 2.0, 'steps': 5},
           'edge_case': {'min': 1e-4, 'max': 1e-3, 'steps': 7}})
    try:
        cfg.cal1_ranges(sp, groups={'nobody': {'min': 1, 'max': 2, 'steps': 3}})
        got = 'accepted'
    except ValueError:
        got = 'refused'
    check('cal1_ranges refuses a range for no group', got, 'refused')
    v, _, _ = cfg.build_cal1_settings(1, by_pair)()
    check('build_cal1_settings sweeps each group over its own range',
          {g['name']: len(g['nucleotide_substitution_rate_long']) for g in v['_scenario_groups']},
          {'calib_long__SOT': cfg.NSR_RANGES['cal_long']['steps'],
           'calib_long__HIV_low+HIV_high': 5, 'calib_long__edge_case': 7})


def test_env_var_reaches_a_fresh_interpreter():
    """What every stage subprocess does: import the config under the env var."""
    s = default()
    s['population'].update(population_size=10000, infected_individuals_at_start=300,
                           final_time=1825)
    s['scenarios'] = s['scenarios'][:2]
    path = scratch_file('n10000', s)
    code = ('import sys; sys.path[:0] = %r\n'
            'import json, impact_long_shedders_config as c\n'
            'v, f, _ = c.build_cal2_settings(1, c.NSR_RANGES["cal_std"])()\n'
            'g, f1, _ = c.build_cal1_settings(1, c.NSR_RANGES["cal_long"])()\n'
            'print(json.dumps([c.SETTINGS_PATH, f["population_size"], f["final_time"],\n'
            '  f1["population_size"], [x["name"] for x in c.SCENARIOS]]))\n' % [REPO, PIPE])
    r = subprocess.run([sys.executable, '-c', code], capture_output=True, text=True,
                       env=dict(os.environ, **{es.SETTINGS_ENV: path}))
    out = json.loads(r.stdout.strip().splitlines()[-1]) if r.returncode == 0 else r.stderr[-300:]
    check('the subprocess loaded that file', out[0] if isinstance(out, list) else out, path)
    check('cal_2 builds at its population and window',
          out[1:3] if isinstance(out, list) else out, [10000, 1825])
    check('cal_1 builds at its population', out[3] if isinstance(out, list) else out, 10000)
    check('and its scenarios', out[4] if isinstance(out, list) else out, ['control', 'SOT'])

    s['population']['R'] = -1
    bad = scratch_file('invalid', s)
    r = subprocess.run([sys.executable, '-c', code], capture_output=True, text=True,
                       env=dict(os.environ, **{es.SETTINGS_ENV: bad}))
    check('an invalid file stops the import', r.returncode != 0 and 'population.R' in r.stderr,
          True)


def test_pipeline_reads_settings_from_argv():
    """--settings is applied before the config loads: the orchestrator's own
    --help names, as the --settings default, the file the config read."""
    path = scratch_file('argv', default())
    script = os.path.join(PIPE, 'run_impact_long_shedders_pipeline.py')
    r = subprocess.run([sys.executable, script, '--settings', path, '--help'],
                       capture_output=True, text=True, cwd=REPO)
    check('--help runs', r.returncode, 0)
    check('the config loaded the file from argv',
          os.path.basename(path) in r.stdout.replace('\n', '').replace(' ', ''), True)
    check('activate_from_argv takes both spellings',
          (es.activate_from_argv(['--settings', es.DEFAULT_SETTINGS]),
           es.activate_from_argv([f'--settings={es.DEFAULT_SETTINGS}']),
           es.activate_from_argv(['--stamp', '3'])),
          (os.path.abspath(es.DEFAULT_SETTINGS),) * 2 + (None,))
    os.environ.pop(es.SETTINGS_ENV, None)


def test_stamps():
    """GLOSSARY.md: stamp. A new one is the current minute; an old number is
    still one; nothing that could nest or split a name is."""
    import re
    check('a new stamp is YYYYMMDD-HHMM',
          bool(re.fullmatch(r'\d{8}-\d{4}', cfg.new_stamp())), True)
    for ok in ('20261122-1533', '2', '910'):
        check(f'accepted: {ok}', cfg.check_stamp(ok), ok)
    for bad in ('a/b', 'x_y', '', '-1', '2026 11'):
        try:
            cfg.check_stamp(bad)
            got = 'accepted'
        except ValueError:
            got = 'refused'
        check(f'refused: {bad!r}', got, 'refused')

    # latest = most recently STARTED, not the highest or newest-named
    for stamp, started in (('20261122-1533', '2026-11-22T15:33:00'),
                           ('3', '2026-11-25T09:00:00'),
                           ('20261124-0800', '2026-11-24T08:00:00')):
        name = cfg.run_exp_name(stamp)
        os.makedirs(os.path.join(dm.get_data_dir(), name))
        with open(dm.get_experiment_state_path(name), 'w') as fh:
            json.dump({'experiment': name, 'started': started, 'completed': None}, fh)
    os.makedirs(os.path.join(dm.get_data_dir(), f'{cfg.EXP_NAME}_amx_#20991231-2359'))
    check('stamps on disk, oldest first', cfg.stamps_on_disk(),
          ['20261122-1533', '20261124-0800', '3'])
    with contextlib.redirect_stderr(io.StringIO()) as err:
        got = cfg.resolve_stamp('latest')
    check('latest is the last one started', got, '3')
    check('and it says which', 'impact_long_shedders_#3' in err.getvalue(), True)
    check('another mode has its own latest',
          cfg.resolve_stamp('latest', f'{cfg.EXP_NAME}_amx'), '20991231-2359')
    check('an explicit stamp is passed through', cfg.resolve_stamp('20261122-1533'),
          '20261122-1533')
    try:
        cfg.resolve_stamp('latest', 'test_experiment_settings_nothing')
        got = 'resolved'
    except SystemExit:
        got = 'refused'
    check('latest with nothing on disk is refused', got, 'refused')
    for d in os.listdir(dm.get_data_dir()):
        if d.startswith(cfg.EXP_NAME):
            shutil.rmtree(os.path.join(dm.get_data_dir(), d))


def _args(**kw):
    base = dict(stamp='991', r_cal1=1.0, r_cal2=1.05, ih_virus_emergence_rate=0.1,
                target_osr_std=0.0013, target_osr_long=0.00205, cal_seeds=30, exp_seeds=50,
                slurm_mem='3G', slurm_mem_cal2='1G', slurm_time='05:00:00')
    base.update(kw)
    return argparse.Namespace(**base)


def test_the_run_records_what_it_ran_with():
    eff = runner.effective_settings(_args(exp_seeds=7, r_cal2=1.1), 'distribution')
    check('a CLI override reaches the recorded settings', eff['seeds']['exp'], 7)
    check('so does R for cal_2 and the experiment phase', eff['population']['R'], 1.1)
    check('the stamp is not a setting', 'stamp' in eff, False)
    check('the rest is the file', eff['scenarios'], cfg.SCENARIOS)
    saved = os.environ.get(es.SETTINGS_ENV)
    try:
        path = runner.record_settings(eff, '991', 'distribution')
        check('written into the run\'s setup_data',
              path, os.path.join(cfg.setup_dir('991'), es.RUN_SETTINGS_FILENAME))
        check('and read back unchanged', es.load(path), eff)
        check('stages are pointed at the recorded copy', os.environ.get(es.SETTINGS_ENV), path)
        check('the same settings again are accepted',
              runner.record_settings(eff, '991', 'distribution'), path)
        other = runner.effective_settings(_args(exp_seeds=8), 'distribution')
        try:
            with contextlib.redirect_stdout(io.StringIO()):
                runner.record_settings(other, '991', 'distribution')
            outcome = 'accepted'
        except SystemExit as exc:
            outcome = 'refused' if 'seeds' in str(exc) else str(exc)
        check('different settings into the same run are refused, naming the field',
              outcome, 'refused')
        cv = runner.record_code_version('991', 'distribution')
        runner.record_code_version('991', 'distribution')
        with open(cv) as fh:
            recs = json.load(fh)
        head = subprocess.run(['git', 'rev-parse', 'HEAD'], capture_output=True, text=True).stdout.strip()
        check('the code version sits beside the settings', os.path.dirname(cv), os.path.dirname(path))
        check('one record per launch', len(recs), 2)
        check('the commit is the checkout\'s', recs[-1]['commit'], head)
        check('with a dirty flag', isinstance(recs[-1]['dirty'], bool), True)
        check('no settings given, no settings keys', 'settings_file' in recs[-1], False)
        sf = os.path.join('scripts', 'experiments_settings', 'impact_long_shedders_N3000_T1095.json')
        with open(sf, 'rb') as fh:
            digest = hashlib.sha256(fh.read()).hexdigest()
        for given in (sf, os.path.abspath(sf)):
            with open(runner.record_code_version('991', 'distribution', settings=given)) as fh:
                rec = json.load(fh)[-1]
            check('the settings file, from the repo root', rec['settings_file'], sf)
            check('with the sha256 of its bytes', rec['settings_sha256'], digest)
    finally:
        if saved is None:
            os.environ.pop(es.SETTINGS_ENV, None)
        else:
            os.environ[es.SETTINGS_ENV] = saved


def test_reservoir_scales_with_population():
    dm.declare_outputs()
    sp = sm.read_standard_parameters_values()
    for n in (50, 300):
        p = pop.create_population(dict(sp, population_size=n,
                                       infected_individuals_at_start=5, seed=0))
        check(f'N={n}: reservoir is {pop.RESERVOIR_PER_CAPITA} x N', p.reservoir,
              pop.RESERVOIR_PER_CAPITA * n)
        check(f'N={n}: every slot is an individual', len(p.individuals), p.reservoir)
        check(f'N={n}: the rest wait in the reservoir', len(p.reservoir_i), p.reservoir - n)
    check('the settings module reports the same number', es.reservoir(3000),
          pop.RESERVOIR_PER_CAPITA * 3000)


def test_optional_keys():
    """The R switch and long_shedder_onset are optional: every file written
    before them loads, and a missing key means the feature is off."""
    for f in sorted(os.listdir(es.SETTINGS_DIR)):
        if f.endswith('.json'):
            path = os.path.join(es.SETTINGS_DIR, f)
            with open(path) as fh:
                raw = json.load(fh)
            s = es.load(path)
            filled = [s[sec][k] == v for sec in es.OPTIONAL for k, v in es.OPTIONAL[sec].items()
                      if k not in raw[sec]]
            filled += [s[sec] == d for sec, d in es.OPTIONAL_SECTIONS.items() if sec not in raw]
            filled += [y[k] == v for x, y in zip(raw['scenarios'], s['scenarios'])
                       for k, v in es.SCENARIO_OPTIONAL.items() if k not in x]
            check(f'{f} loads, every optional key it leaves out at its default',
                  all(filled), True)
    raw = default()
    for sec in es.OPTIONAL_SECTIONS:
        raw.pop(sec, None)
    for k in es.OPTIONAL['cal_1']:
        raw['cal_1'].pop(k, None)
    for k in es.OPTIONAL['population']:
        raw['population'].pop(k, None)
    for x in raw['scenarios']:
        for k in es.SCENARIO_OPTIONAL:
            x.pop(k, None)
    check('a file without the optional keys is valid', es.validate(raw), [])
    check('with_defaults adds them and leaves the rest alone',
          {k: v for k, v in es.with_defaults(raw)['population'].items()
           if k not in es.OPTIONAL['population']}, raw['population'])
    check('with_defaults leaves a malformed file for validate to name',
          es.with_defaults({'population': 3, 'scenarios': 'x'}), {'population': 3, 'scenarios': 'x'})

    def sw(s):
        s['population'].update(R_after_switch=2, R_switch_threshold=300)
        s['scenarios'][1].update(R_long_after_switch=2, R_long_switch_threshold=300,
                                 long_shedder_onset=30)
    s = default()
    sw(s)
    check('the switch and an onset are accepted', es.validate(s), [])
    n = es.check(s)
    check('R_after_switch, R_long_after_switch and long_shedder_onset are stored as floats',
          (type(n['population']['R_after_switch']), type(n['scenarios'][1]['R_long_after_switch']),
           type(n['scenarios'][1]['long_shedder_onset']), type(n['population']['R_switch_threshold'])),
          (float, float, float, int))
    cases = {
        'R_after_switch without its threshold': (
            lambda s: s['population'].update(R_after_switch=2.0), 'population.R_switch_threshold'),
        'a threshold without R_after_switch': (
            lambda s: s['population'].update(R_switch_threshold=300), 'population.R_switch_threshold'),
        'a threshold of 0': (
            lambda s: s['population'].update(R_after_switch=2.0, R_switch_threshold=0),
            'population.R_switch_threshold'),
        'a fractional threshold': (
            lambda s: s['population'].update(R_after_switch=2.0, R_switch_threshold=300.5),
            'population.R_switch_threshold'),
        'a negative R_after_switch': (
            lambda s: s['population'].update(R_after_switch=-1.0, R_switch_threshold=300),
            'population.R_after_switch'),
        'half an R_long switch': (
            lambda s: s['scenarios'][1].update(R_long_after_switch=2.0), 'R_long_switch_threshold'),
        'a control with an R_long switch': (
            lambda s: s['scenarios'][0].update(R_long_after_switch=2.0, R_long_switch_threshold=5),
            'must be null'),
        'a control with an onset': (
            lambda s: s['scenarios'][0].update(long_shedder_onset=30.0), 'long_shedder_onset must be 0'),
        'a negative onset': (
            lambda s: s['scenarios'][1].update(long_shedder_onset=-1.0), 'long_shedder_onset'),
        'a misspelt optional key': (
            lambda s: s['scenarios'][1].update(long_shedder_onst=3.0), "unknown key 'long_shedder_onst'"),
        'onset at the switch with no R switch': (
            lambda s: s['scenarios'][1].update(long_shedder_onset_at_switch=True),
            'needs population.R_switch_threshold'),
        'onset at the switch and an onset day': (
            lambda s: (s['population'].update(R_after_switch=1.0, R_switch_threshold=300),
                       s['scenarios'][1].update(long_shedder_onset_at_switch=True,
                                                long_shedder_onset=30.0)),
            'the day is unused'),
        'a control with the onset at the switch': (
            lambda s: (s['population'].update(R_after_switch=1.0, R_switch_threshold=300),
                       s['scenarios'][0].update(long_shedder_onset_at_switch=True)),
            'long_shedder_onset_at_switch must be false'),
        'a non-boolean toggle': (
            lambda s: s['scenarios'][1].update(long_shedder_onset_at_switch=1),
            'true or false'),
    }
    for label, (mutate, needle) in cases.items():
        s = default()
        mutate(s)
        errs = es.validate(s)
        check(f'refused: {label}', any(needle in e for e in errs), True)


_BUILD = r"""
import sys, os, json, argparse; sys.path[:0] = %r
import pandas as pd
import simplicity.dir_manager as dm
dm.set_data_dir(%r)
import impact_long_shedders_config as c
import impact_long_shedders_cal_2 as cal2
sp = __import__('simplicity.settings_manager', fromlist=['x']).read_standard_parameters_values()
pairs = {p: 1e-3 for p in c.unique_long_tau_r_long_pairs(sp)}
args = argparse.Namespace(consensus='distribution', R=c.USER_FIXED_PARAMS['R'],
                          ih_virus_emergence_rate=0.1, target_osr_long=0.002, model='exp')
path = cal2.write_frozen_table('test1', 1e-4, pairs, args, 'x', 'x')
table = pd.read_csv(path)
old = table.drop(columns=list(c.OPTIONAL_TABLE_COLUMNS))
build = lambda t: {r['scenario_name']: c.build_exp_scenario_settings(r, 1)()[1] for _, r in t.iterrows()}
cal1 = c.build_cal1_settings(1, c.NSR_RANGES['cal_long'])()
cal2f = c.build_cal2_settings(1, c.NSR_RANGES['cal_std'])()[1]
phase = c.build_exp_phase_settings([r for _, r in table.iterrows()], 1)()
print(json.dumps(dict(columns=list(table.columns), new=build(table), old=build(old),
                      cal1=[cal1[1]] + cal1[0]['_scenario_groups'], cal2=cal2f,
                      phase=phase[0]['_scenario_groups'])))
"""


def _builds(settings_file, tag):
    data = os.path.join(SCRATCH, f'test_experiment_settings_{tag}_Data')
    os.makedirs(data, exist_ok=True)
    r = subprocess.run([sys.executable, '-c', _BUILD % ([REPO, PIPE], data)],
                       capture_output=True, text=True, cwd=REPO,
                       env=dict(os.environ, **{es.SETTINGS_ENV: settings_file}))
    if r.returncode:
        print(r.stderr[-2000:])
        return None
    return json.loads(r.stdout.strip().splitlines()[-1])


NEW_KEYS = set(es.OPTIONAL['population']) | set(es.SCENARIO_OPTIONAL)


def test_switch_and_onset_reach_the_builders():
    """From the settings file through cal_2's frozen table to the experiment
    phase's parameters; a table frozen before the new columns still builds."""
    off = _builds(scratch_file('off', default()), 'off')
    check('default file: the builders ran', off is not None, True)
    if off is None:
        return
    check('the frozen table carries the new columns',
          set(es.OPTIONAL['population']) | set(es.SCENARIO_OPTIONAL) <= set(off['columns']), True)
    check('default file: no new key reaches any scenario',
          {k for f in off['new'].values() for k in f} & NEW_KEYS, set())
    check('default file: the new table builds what a table without the columns builds',
          off['new'], off['old'])
    check('default file: nor cal_1 or cal_2', {k for f in off['cal1'] + [off['cal2']] for k in f}
          & NEW_KEYS, set())

    s = default()
    s['population'].update(R_after_switch=2.0, R_switch_threshold=300)
    s['scenarios'][1].update(R_long_after_switch=2.0, R_long_switch_threshold=300,
                             long_shedder_onset=30.0)
    s['scenarios'][3]['long_shedder_onset_at_switch'] = True
    check('the onset at the switch is accepted', es.validate(s), [])
    on = _builds(scratch_file('on', s), 'on')
    check('switch file: the builders ran', on is not None, True)
    if on is None:
        return
    sw = {'R_after_switch': 2.0, 'R_switch_threshold': 300}
    check('control runs the standard R switch, no R_long switch, no onset',
          {k: on['new']['control'].get(k) for k in NEW_KEYS},
          {**sw, 'R_long_after_switch': None, 'R_long_switch_threshold': None,
           'long_shedder_onset': None, 'long_shedder_onset_at_switch': None})
    check('SOT runs both switches and its onset',
          {k: on['new']['SOT'].get(k) for k in NEW_KEYS},
          {**sw, 'R_long_after_switch': 2.0, 'R_long_switch_threshold': 300,
           'long_shedder_onset': 30.0, 'long_shedder_onset_at_switch': None})
    check('HIV_low runs the standard switch only',
          {k: on['new']['HIV_low'].get(k) for k in NEW_KEYS},
          {**sw, 'R_long_after_switch': None, 'R_long_switch_threshold': None,
           'long_shedder_onset': None, 'long_shedder_onset_at_switch': None})
    check('HIV_high runs the standard switch and its onset at the switch',
          {k: on['new']['HIV_high'].get(k) for k in NEW_KEYS},
          {**sw, 'R_long_after_switch': None, 'R_long_switch_threshold': None,
           'long_shedder_onset': None, 'long_shedder_onset_at_switch': True})
    check('thresholds stay integers through the csv',
          type(on['new']['SOT']['R_long_switch_threshold']), int)
    check('cal_2 runs with the R switch', {k: on['cal2'].get(k) for k in sw}, sw)
    check('cal_1 runs with neither feature',
          {k for f in on['cal1'] for k in f} & NEW_KEYS, set())
    check('the experiment phase groups carry the same values',
          {g['name']: {k: g.get(k) for k in NEW_KEYS} for g in on['phase']},
          {f'exp__{n}': {k: f.get(k) for k in NEW_KEYS} for n, f in on['new'].items()})
    check('a table frozen without the columns falls back to the settings\' R switch only',
          {n: {k: f.get(k) for k in NEW_KEYS} for n, f in on['old'].items()},
          {n: {**sw, 'R_long_after_switch': None, 'R_long_switch_threshold': None,
               'long_shedder_onset': None, 'long_shedder_onset_at_switch': None}
           for n in on['old']})


def test_cal1_starting_infected():
    """cal_1.infected_individuals_at_start sets cal_1's starting infected alone; null or absent
    leaves it at the population's."""
    code = ('import sys; sys.path[:0] = %r\n'
            'import json, impact_long_shedders_config as c\n'
            'v, f, _ = c.build_cal2_settings(1, c.NSR_RANGES["cal_std"])()\n'
            'g, f1, _ = c.build_cal1_settings(1, c.NSR_RANGES["cal_long"])()\n'
            'print(json.dumps([f1["infected_individuals_at_start"], f["infected_individuals_at_start"],\n'
            '  c.USER_FIXED_PARAMS["infected_individuals_at_start"]]))\n' % [REPO, PIPE])

    def run(s, name):
        r = subprocess.run([sys.executable, '-c', code], capture_output=True, text=True,
                           env=dict(os.environ, **{es.SETTINGS_ENV: scratch_file(name, s)}))
        return json.loads(r.stdout.strip().splitlines()[-1]) if r.returncode == 0 else r.stderr[-300:]
    s = default()
    i0 = s['population']['infected_individuals_at_start']
    s['cal_1'].pop('infected_individuals_at_start', None)
    check('absent: cal_1, cal_2 and the experiment start with the population\'s', run(s, 'cal1_absent'), [i0] * 3)
    s['cal_1']['infected_individuals_at_start'] = 40
    check('set: cal_1 alone starts with 40', run(s, 'cal1_40'), [40, i0, i0])
    for v, label in [(0, 'zero'), (s['population']['population_size'], 'equal to N'), (2.5, 'not an integer')]:
        s['cal_1']['infected_individuals_at_start'] = v
        check(f'cal_1 starting infected {label} is refused',
              any(e.startswith('cal_1.infected_individuals_at_start') for e in es.validate(s)), True)


if __name__ == '__main__':
    print('-- the config reads the file --');      test_config_reads_the_file()
    print('-- validation --');                     test_validation()
    print('-- env var, fresh interpreter --');     test_env_var_reaches_a_fresh_interpreter()
    print('-- --settings on the orchestrator --'); test_pipeline_reads_settings_from_argv()
    print('-- stamps --');                         test_stamps()
    print('-- the run records its settings --');   test_the_run_records_what_it_ran_with()
    print('-- reservoir --');                      test_reservoir_scales_with_population()
    print('-- optional keys --');                  test_optional_keys()
    print('-- switch and onset to the builders --'); test_switch_and_onset_reach_the_builders()
    print('-- cal_1 starting infected --');        test_cal1_starting_infected()
    print('\nEXPERIMENT SETTINGS PASSED' if not fails else f'\nFAILED: {fails}')
    raise SystemExit(1 if fails else 0)
