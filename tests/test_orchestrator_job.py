#!/usr/bin/env python3
'''The orchestrator job (GLOSSARY.md): run_pipeline_and_grid.sh submits stage 1
as one Slurm job and stage 2 after it, and runs nothing else on the login node.

    python tests/test_orchestrator_job.py

No Slurm, no simulations. The launcher runs from a scratch clone of this tree
(committed, with a scratch upstream, so its git checks pass) with a fake
sbatch, squeue and scancel on PATH that record their arguments. Checked:

  --check-only submits nothing; a launch makes exactly two sbatch calls: the
  orchestrator job (--qos, CPUs/mem/time from slurm.orchestrator_*, output
  Data/logs/pipeline/<name>_orchestrator_#<stamp>.out, append) running
  v2.6.23's stage-1 command unchanged, and the prepare job with
  --dependency=afterok:<orchestrator> running v2.6.23's stage-2 command; the
  launcher itself starts no stage (no pipeline log, no experiment);
  slurm.orchestrator_* keys reach the sbatch line and bad values are refused;
  a typed --stamp whose run exists resumes (stage 1 gets --resume), and is
  refused while a job of that stamp is queued, when the typed overrides
  differ from what the run recorded, or when the run is sealed;
  the pipeline records the same effective settings and hands cal_1 the same
  command as v2.6.23 (278367b, exported from git), orchestrator keys aside;
  --resume reaches the stages as SIMPLICITY_RESUME=1;
  a phase already declared is resumed, not re-declared, and refused when its
  parameters changed; slurm.run_seeded_simulations submits nothing when a
  resume finds every repeat completed;
  orchestrator_job.sh: one BLAS thread, exit code passed through, and on
  failure or SIGTERM the stamp's arrays (and only those) scancelled.

The smoke test (--smoke, v2.6.26): the shrunk settings, the test_smoke_
names, both jobs' commands, the pipeline's run summary (PASS, and FAIL at the
failing stage, stages stubbed), stage2_check.sh's check job and its verdict
from a fake sacct, and every name it creates (launcher log, sanity job)
carrying test. Production runs get the same check job, named check_#<stamp>
(v2.6.30).

Scratch lives in a temporary directory named test_orchestrator_job_*.
'''
import atexit
import json
import os
import shutil
import signal
import subprocess
import sys
import tempfile
import time

REPO = os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), os.pardir))
F = 'scripts/experiments_settings/Test_R_switch.json'
PIPELINE = 'scripts/experiments_pipeline/run_impact_long_shedders_pipeline.py'
V2623 = '278367b'
SCRATCH = tempfile.mkdtemp(prefix='test_orchestrator_job_')
atexit.register(shutil.rmtree, SCRATCH, True)
CLONE = os.path.join(SCRATCH, 'test_repo')
FAKE = os.path.join(SCRATCH, 'test_fake')
BIN = os.path.join(SCRATCH, 'test_bin')
PY = sys.executable

fails = []


def check(label, ok, detail=''):
    print(f"  [{'ok' if ok else 'FAIL'}] {label}" + (f"  ({detail})" if detail and not ok else ''))
    if not ok:
        fails.append(label)


def sh(*cmd, cwd=None, env=None):
    return subprocess.run(cmd, cwd=cwd, env=env, capture_output=True, text=True, check=True).stdout


def make_clone():
    files = sh('git', 'ls-files', '-co', '--exclude-standard', cwd=REPO).splitlines()
    for f in files:
        src = os.path.join(REPO, f)
        if os.path.isfile(src):
            os.makedirs(os.path.dirname(os.path.join(CLONE, f)), exist_ok=True)
            shutil.copy2(src, os.path.join(CLONE, f))
    g = ['git', '-c', 'user.name=test', '-c', 'user.email=test@test']
    sh('git', 'init', '-q', '-b', 'main', cwd=CLONE)
    sh('git', 'add', '-A', cwd=CLONE)
    sh(*g, 'commit', '-q', '-m', 'test', cwd=CLONE)
    sh('git', 'clone', '-q', '--bare', CLONE, os.path.join(SCRATCH, 'test_remote.git'))
    sh('git', 'remote', 'add', 'origin', os.path.join(SCRATCH, 'test_remote.git'), cwd=CLONE)
    sh('git', 'fetch', '-q', 'origin', cwd=CLONE)
    sh('git', 'branch', '-q', '-u', 'origin/main', cwd=CLONE)
    ref = os.path.join(REPO, 'Data', '00_Reference_parameters')
    if not os.path.isdir(ref):
        ref = os.path.join(os.path.dirname(REPO), 'SIMPLICITY', 'Data', '00_Reference_parameters')
    shutil.copytree(ref, os.path.join(CLONE, 'Data', '00_Reference_parameters'))


def make_fakes():
    os.makedirs(BIN)
    os.makedirs(FAKE)
    fakes = {
        'sbatch': 'n=$(cat "$TEST_FAKE/n" 2>/dev/null || echo 4241); n=$((n+1)); echo $n > "$TEST_FAKE/n"\n'
                  'for a in "$@"; do printf "%s\\n" "$a"; done >> "$TEST_FAKE/sbatch.log"\n'
                  'echo "<<end>>" >> "$TEST_FAKE/sbatch.log"\necho "$n"\n',
        'squeue': 'cat "$TEST_FAKE/queue" 2>/dev/null; exit 0\n',
        'scancel': 'echo "$*" >> "$TEST_FAKE/scancel.log"\n',
        'sacct': 'cat "$TEST_FAKE/sacct"\n',
    }
    for name, body in fakes.items():
        with open(os.path.join(BIN, name), 'w') as fh:
            fh.write('#!/bin/sh\n' + body)
        os.chmod(os.path.join(BIN, name), 0o755)


ENV = {k: v for k, v in os.environ.items()
       if k not in ('SBATCH_QOS', 'SIMPLICITY_SLURM_QOS', 'SIMPLICITY_EXPERIMENT_SETTINGS', 'STORE',
                    'SIMPLICITY_RESUME', 'SLURM_JOB_ID', 'TMUX')}
ENV.update(CONDA_DEFAULT_ENV='simplicity', TEST_FAKE=FAKE, USER=ENV.get('USER', 'test'),
           PATH=os.pathsep.join([BIN, os.path.dirname(PY), ENV.get('PATH', '')]))


def reset_fakes(queue=''):
    for f in ('n', 'sbatch.log', 'scancel.log'):
        if os.path.exists(os.path.join(FAKE, f)):
            os.remove(os.path.join(FAKE, f))
    with open(os.path.join(FAKE, 'queue'), 'w') as fh:
        fh.write(queue)


def sbatch_calls():
    p = os.path.join(FAKE, 'sbatch.log')
    if not os.path.exists(p):
        return []
    calls, cur = [], []
    for line in open(p).read().splitlines():
        if line == '<<end>>':
            calls.append(cur)
            cur = []
        else:
            cur.append(line)
    return calls


def launch(*args, settings=F, queue=''):
    reset_fakes(queue)
    r = subprocess.run(['bash', 'scripts/launchers/run_pipeline_and_grid.sh', settings, *args],
                       cwd=CLONE, env=ENV, capture_output=True, text=True, input='')
    return r.returncode, r.stdout + r.stderr, sbatch_calls()


def split(call):
    """(sbatch options, command after the job script's --)"""
    i = call.index('--')
    return call[:i], call[i + 1:]


def opts(call):
    o = {}
    for a in split(call)[0]:
        if a.startswith('--') and '=' in a:
            k, v = a.split('=', 1)
            o[k] = v
    return o


def test_launch():
    print('-- the launcher: two sbatch calls, nothing run here --')
    rc, out, calls = launch('--check-only', '--stamp', 'test-orchestrator-job-1')
    check('--check-only: passes, submits nothing', rc == 0 and calls == [], out[-800:])
    check('--check-only: the jobs line on the screen', '\njobs ' in out and '4 CPUs, 8G, 3-00:00:00' in out, out[-800:])

    for label, extra, tail in (('plain', (), []),
                               ('--seeds 2', ('--seeds', '2'),
                                ['--cal-seeds', '2', '--exp-seeds', '2', '--auto-seeds', '2'])):
        stamp = f'test-orchestrator-job-{2 + len(extra)}'
        rc, out, calls = launch(*extra, '--stamp', stamp, '--yes')
        check(f'{label}: exit 0, two sbatch calls', rc == 0 and len(calls) == 2, out[-1500:])
        if len(calls) != 2:
            continue
        o1, o2 = opts(calls[0]), opts(calls[1])
        c1, c2 = split(calls[0])[1], split(calls[1])[1]
        print(f"       job 1: sbatch {' '.join(split(calls[0])[0])}\n"
              f"              -- {' '.join(c1)}")
        print(f"       job 2: sbatch {' '.join(split(calls[1])[0])}\n"
              f"              -- {' '.join(c2)}")
        out1 = os.path.join(CLONE, 'Data', 'logs', 'pipeline', f'impact_long_shedders_orchestrator_#{stamp}.out')
        check(f'{label}: job 1 resources', o1.get('--qos') == 'standard' and o1.get('--cpus-per-task') == '4'
              and o1.get('--mem') == '8G' and o1.get('--time') == '3-00:00:00'
              and o1.get('--output') == out1 and o1.get('--open-mode') == 'append'
              and o1.get('--job-name') == f'orchestrator_#{stamp}' and o1.get('--chdir') == CLONE, str(o1))
        check(f'{label}: job 1 runs orchestrator_job.sh --cancel-stamp S',
              split(calls[0])[0][-3:] == ['scripts/launchers/orchestrator_job.sh', '--cancel-stamp', stamp],
              str(split(calls[0])[0][-3:]))
        check(f'{label}: job 1 command == v2.6.23 stage 1',
              c1 == ['python', PIPELINE, '--settings', F, '--stamp', stamp, '--runner', 'slurm', *tail,
                     '--pack-results'], str(c1))
        check(f'{label}: job 2 after job 1 (afterok), dropped if it fails',
              o2.get('--dependency') == 'afterok:4242' and o2.get('--kill-on-invalid-dep') == 'yes'
              and o2.get('--qos') == 'standard' and o2.get('--cpus-per-task') == '1', str(o2))
        seeds = '2' if extra else '10'
        plog = os.path.join(CLONE, 'Data', 'logs', 'pipeline', f'impact_long_shedders_pipeline_#{stamp}.log')
        check(f'{label}: job 2 command == v2.6.23 stage 2, under stage2_check.sh with the pipeline log',
              c2 == ['env', 'SIMPLICITY_SLURM_QOS=standard', 'bash', 'scripts/launchers/stage2_check.sh', stamp,
                     plog, '--finalize', '--consensus', 'distribution', '--store',
                     os.path.join(CLONE, 'Data', 'figures'), '--', 'python', '-I', 'figures_data_processing/prepare.py',
                     '--slurm', '--yes', '--stamp', stamp, '--exp-name', 'impact_long_shedders',
                     '--seeds', seeds, '--pack'], str(c2))
        check(f'{label}: launcher log impact_long_shedders_pipeline_and_grid_#S_<time>.log',
              [n for n in os.listdir(os.path.join(CLONE, 'Data', 'logs', 'pipeline'))
               if f'#{stamp}_' in n and n.startswith('impact_long_shedders_pipeline_and_grid_')] != [])
        check(f'{label}: no stage ran on the login node',
              not os.path.exists(os.path.join(CLONE, 'Data', 'logs', 'pipeline',
                                              f'impact_long_shedders_pipeline_#{stamp}.log'))
              and not os.path.exists(os.path.join(CLONE, 'Data', f'impact_long_shedders_#{stamp}')))
        check(f'{label}: prints the job ids and how to watch',
              'orchestrator job 4242' in out and 'prepare job      4243' in out
              and f'tail -f Data/logs/pipeline/impact_long_shedders_orchestrator_#{stamp}.out' in out
              and 'scancel 4242' in out and f"then stage 2's from check_#{stamp}" in out, out[-800:])

    rc, out, calls = launch('--begin', '2026-12-05T04:00', '--stamp', 'test-orchestrator-job-9', '--yes')
    ok = rc == 0 and len(calls) == 2
    check('--begin: job 1 held until TIME, job 2 unchanged (afterok)',
          ok and opts(calls[0]).get('--begin') == '2026-12-05T04:00' and '--begin' not in opts(calls[1])
          and opts(calls[1]).get('--dependency') == 'afterok:4242'
          and 'held until 2026-12-05T04:00' in out, out[-800:])
    rc, out, calls = launch('--stamp', 'test-orchestrator-job-10', '--yes')
    check('no --begin: no --begin passed', rc == 0 and calls and '--begin' not in opts(calls[0]), str(calls[:1]))


def test_settings_keys():
    print('-- slurm.orchestrator_* --')
    sys.path[:0] = [REPO, os.path.join(REPO, 'scripts', 'experiments_pipeline')]
    import experiment_settings as es
    base = json.load(open(os.path.join(REPO, F)))
    check('absent: defaults 4 CPUs, 8G, 3-00:00:00',
          {k: es.check(base)['slurm'][k] for k in es.ORCHESTRATOR_KEYS}
          == {'orchestrator_cpus': 4, 'orchestrator_mem': '8G', 'orchestrator_time': '3-00:00:00'})
    for k, v in (('orchestrator_cpus', 0), ('orchestrator_cpus', 2.5), ('orchestrator_mem', 'lots'),
                 ('orchestrator_time', 'forever'), ('orchestrator_gpus', 1)):
        s = json.loads(json.dumps(base))
        s['slurm'][k] = v
        check(f'refused: slurm.{k} = {v!r}', any(k in e for e in es.validate(s)), str(es.validate(s)))
    s = json.loads(json.dumps(base))
    s['slurm'].update(orchestrator_cpus=2, orchestrator_mem='16G', orchestrator_time='7-00:00:00')
    path = os.path.join(CLONE, 'scripts', 'experiments_settings', 'test_orchestrator_job.json')
    with open(path, 'w') as fh:
        json.dump(s, fh, indent=2)
    rc, out, calls = launch('--stamp', 'test-orchestrator-job-10', '--yes',
                            settings='scripts/experiments_settings/test_orchestrator_job.json')
    o1 = opts(calls[0]) if calls else {}
    check('from the file to the sbatch line', rc == 0 and o1.get('--cpus-per-task') == '2'
          and o1.get('--mem') == '16G' and o1.get('--time') == '7-00:00:00', out[-600:])
    os.remove(path)


_DRIVER = r'''
import json, os, sys
repo, data, argv = sys.argv[1], sys.argv[2], json.loads(sys.argv[3])
pipe = os.path.join(repo, "scripts", "experiments_pipeline")
sys.path[:0] = [repo, pipe]
import experiment_settings as es
es.activate_from_argv(argv)
import simplicity.dir_manager as dm
dm.set_data_dir(data)
import run_impact_long_shedders_pipeline as p
class Stop(Exception):
    pass
def stage(cmd, log_fh):
    print("CAL1 " + json.dumps(cmd[2:]))
    print("RESUME " + str(os.environ.get("SIMPLICITY_RESUME")))
    raise Stop
p.run_stage = stage
sys.argv = ["test_orchestrator_job"] + argv
try:
    p.main()
except Stop:
    pass
'''


def drive(repo, data, stamp, *args):
    """(recorded settings, cal_1 argv, SIMPLICITY_RESUME) of the pipeline's
    main on `repo`'s code, run_stage stubbed."""
    argv = ['--settings', os.path.join(repo, F), '--stamp', stamp, '--runner', 'slurm', *args,
            '--log-file', os.path.join(SCRATCH, f'test_orchestrator_job_{stamp}.log')]
    r = subprocess.run([PY, '-c', _DRIVER, repo, data, json.dumps(argv)], cwd=SCRATCH,
                       env=ENV, capture_output=True, text=True)
    lines = r.stdout.splitlines()
    cal1 = [json.loads(l[5:]) for l in lines if l.startswith('CAL1 ')]
    res = [l[7:] for l in lines if l.startswith('RESUME ')]
    path = os.path.join(data, f'impact_long_shedders_#{stamp}', 'setup_data', 'experiment_settings.json')
    if r.returncode != 0 or len(cal1) != 1 or not os.path.exists(path):
        return None, r.stderr[-800:], None
    c = cal1[0]
    c[c.index('--stamp') + 1] = 'S'
    return json.load(open(path)), c, res[0]


def test_effective_settings():
    print('-- effective settings and cal_1 command: this tree vs v2.6.23 --')
    old = os.path.join(SCRATCH, 'test_v2623')
    os.makedirs(old)
    tar = subprocess.run(['git', 'archive', V2623, 'scripts', 'simplicity'], cwd=REPO,
                         capture_output=True, check=True).stdout
    subprocess.run(['tar', '-x', '-C', old], input=tar, check=True)
    shutil.copy(os.path.join(REPO, F), os.path.join(old, F))   # one settings file, two codes
    data = os.path.join(SCRATCH, 'test_data')
    shutil.copytree(os.path.join(CLONE, 'Data', '00_Reference_parameters'),
                    os.path.join(data, '00_Reference_parameters'))
    import experiment_settings as es
    for label, args in (('plain', ['--pack-results']),
                        ('--seeds 2', ['--cal-seeds', '2', '--exp-seeds', '2', '--auto-seeds', '2',
                                       '--pack-results'])):
        n = 'p' if label == 'plain' else 's'
        new_s, new_c, _ = drive(REPO, data, f'test-orchestrator-job-new{n}', *args)
        old_s, old_c, _ = drive(old, data, f'test-orchestrator-job-old{n}', *args)
        if new_s is None or old_s is None:
            check(f'{label}: both drivers ran', False, f'{new_c} | {old_c}')
            continue
        orch = {k: new_s['slurm'].pop(k) for k in es.ORCHESTRATOR_KEYS}
        keep = new_s.pop('keep_calibration_data', None)
        check(f'{label}: keep_calibration_data (v2.7.7) recorded at its default', keep is False, str(keep))
        check(f'{label}: recorded settings == v2.6.23 (orchestrator keys, keep_calibration_data aside)', new_s == old_s,
              str({k for k in new_s if new_s[k] != old_s.get(k)}))
        check(f'{label}: orchestrator keys recorded at their defaults',
              orch == {'orchestrator_cpus': 4, 'orchestrator_mem': '8G', 'orchestrator_time': '3-00:00:00'},
              str(orch))
        check(f'{label}: cal_1 command == v2.6.23', new_c == old_c, f'{new_c} | {old_c}')

    s, c, res = drive(REPO, data, 'test-orchestrator-job-newp', '--pack-results', '--resume')
    check('--resume into the same run: accepted, SIMPLICITY_RESUME=1 in the stages', res == '1', str(c))
    s, c, res = drive(REPO, data, 'test-orchestrator-job-newp', '--pack-results', '--cal-seeds', '3', '--resume')
    check('--resume with other settings: refused', s is None and 'records different settings' in c, str(c))


def test_resume_launch():
    print('-- the launcher: --stamp S of an existing run resumes --')
    stamp = 'test-orchestrator-job-20'
    data = os.path.join(CLONE, 'Data')
    s, c, _ = drive(CLONE, data, stamp, '--cal-seeds', '3', '--pack-results')
    check('a first launch recorded (cal_1 stubbed)', s is not None, str(c))

    rc, out, calls = launch('--stamp', stamp, '--cal-seeds', '3', '--yes',
                            queue=f'5001 impact_long_shedders_#{stamp}\n5002 sanity_plot\n')
    check('a job of #S still queued: refused, scancel offered',
          rc == 1 and calls == [] and 'scancel 5001' in out and 'scancel 5001 5002' not in out,
          out[-800:])

    rc, out, calls = launch('--stamp', stamp, '--yes')
    check('other overrides than the recorded run: refused', rc == 1 and calls == []
          and 'settings differ' in out and 'seeds' in out, out[-800:])

    rc, out, calls = launch('--stamp', stamp, '--cal-seeds', '3', '--yes')
    c1 = split(calls[0])[1] if calls else []
    check('same overrides: two jobs, stage 1 ends in --resume', rc == 0 and len(calls) == 2
          and c1[-2:] == ['--pack-results', '--resume'], out[-800:])
    check('screen says RESUME', '\nRESUME ' in out and 'resuming #' + stamp in out, out[-800:])

    state = os.path.join(data, f'impact_long_shedders_#{stamp}', 'experiment_state.json')
    st = json.load(open(state))
    st['completed'] = '2026-12-04T00:00:00'
    json.dump(st, open(state, 'w'))
    rc, out, calls = launch('--stamp', stamp, '--cal-seeds', '3', '--yes')
    check('a sealed run: refused, nothing to resume', rc == 1 and calls == [] and 'sealed' in out, out[-800:])


def test_phase_resume():
    print('-- a phase already declared: resumed, not re-declared --')
    sys.path[:0] = [REPO, os.path.join(REPO, 'scripts', 'experiments_pipeline')]
    import simplicity.dir_manager as dm
    import simplicity.settings_manager as sm
    import simplicity.jobs as jobs
    import simplicity.runners.serial as serial
    import simplicity.runners.slurm as slurm
    import experiment_script_runner as esr
    data = os.path.join(SCRATCH, 'test_phase_data')
    shutil.copytree(os.path.join(CLONE, 'Data', '00_Reference_parameters'),
                    os.path.join(data, '00_Reference_parameters'))
    dm.set_data_dir(data)
    sm._data_dir = data
    os.environ.setdefault('SIMPLICITY_MAX_PARALLEL_SEEDED_SIMULATIONS_SLURM', '4')
    calls = []
    serial.run_seeded_simulations = lambda name, fn, groups=None: calls.append(list(groups))

    def phase(name, nsr):
        return lambda: ({'_scenario_groups': [{'name': name, 'nucleotide_substitution_rate': nsr}]},
                        {'population_size': 20, 'final_time': 2}, 2)

    name, num = 'test_orchestrator_job_phase', '1'
    numbered = f'{name}_#{num}'
    esr.run_experiment_phase_script('serial', num, phase('test_ga', [1e-4, 2e-4]), name, append=False)
    esr.run_experiment_phase_script('serial', num, phase('test_gb', [3e-4]), name, append=True)
    before = open(os.path.join(dm.get_experiment_settings_dir(numbered), 'settings.json')).read()
    os.environ['SIMPLICITY_RESUME'] = '1'
    try:
        calls.clear()
        g = esr.run_experiment_phase_script('serial', num, phase('test_ga', [1e-4, 2e-4]), name, append=False)
        g2 = esr.run_experiment_phase_script('serial', num, phase('test_gb', [3e-4]), name, append=True)
        after = open(os.path.join(dm.get_experiment_settings_dir(numbered), 'settings.json')).read()
        check('resume: both phases run again on their own groups, settings untouched',
              g == ['test_ga'] and g2 == ['test_gb'] and calls == [['test_ga'], ['test_gb']] and after == before,
              f'{g} {g2} {calls}')
        for label, f in (('other NSR', phase('test_ga', [1e-4, 5e-4])),
                         ('other seeds', lambda: (phase('test_ga', [1e-4, 2e-4])()[0],
                                                  phase('test_ga', [1e-4, 2e-4])()[1], 3))):
            try:
                esr.run_experiment_phase_script('serial', num, f, name, append=True)
                check(f'resume, {label}: refused', False)
            except RuntimeError as e:
                check(f'resume, {label}: refused', 'cannot resume' in str(e), str(e))
        calls.clear()
        g3 = esr.run_experiment_phase_script('serial', num, phase('test_gc', [4e-4]), name, append=True)
        check('resume, a phase not reached yet: declared and run as usual',
              g3 == ['test_gc'] and calls == [['test_gc']]
              and 'test_gc' in [x['name'] for x in sm.read_groups(numbered)], str(calls))

        print('-- slurm: a resume with nothing left submits nothing --')
        submitted = []

        class Stop(Exception):
            pass

        def fake_submit(*a, **k):
            submitted.append(a[0])
            raise Stop
        slurm.submit_simulations = fake_submit
        for g_, rec in jobs.all_repeats(numbered, ['test_gc']):
            jobs.set_state(numbered, g_, rec['index'], jobs.COMPLETED)
        slurm.run_seeded_simulations(numbered, esr.run_seeded_simulation, groups=['test_gc'])
        check('every repeat completed: no array submitted', submitted == [])
        jobs.clear_state(numbered, 'test_gc', 0)
        try:
            slurm.run_seeded_simulations(numbered, esr.run_seeded_simulation, groups=['test_gc'])
        except Stop:
            pass
        check('one repeat left: the array is submitted', submitted == [numbered])
    finally:
        os.environ.pop('SIMPLICITY_RESUME', None)


def test_job_script():
    print('-- orchestrator_job.sh --')
    stamp = 'test-orchestrator-job-30'
    queue = (f'4300 impact_long_shedders_#{stamp}\n4301 impact_long_shedders_auto_calibration_#{stamp}\n'
             f'4302 orchestrator_#{stamp}\n4303 sanity_plot\n4304 impact_long_shedders_#test-other\n'
             f'4305 prepare_#{stamp}\n')
    env = dict(ENV, SIMPLICITY_ROOT=SCRATCH, SLURM_JOB_ID='4302')
    for v in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS'):
        env.pop(v, None)
    job = os.path.join(REPO, 'scripts', 'launchers', 'orchestrator_job.sh')

    def run(code, *pre):
        reset_fakes(queue)
        return subprocess.run(['bash', job, *pre, '--', PY, '-c', code], env=env,
                              capture_output=True, text=True)

    def cancelled():
        p = os.path.join(FAKE, 'scancel.log')
        return open(p).read().split() if os.path.exists(p) else []

    r = run('import os; print("BLAS", os.environ["OPENBLAS_NUM_THREADS"], os.environ["OMP_NUM_THREADS"], '
            'os.environ["MKL_NUM_THREADS"], os.environ["PYTHONUNBUFFERED"])', '--cancel-stamp', stamp)
    check('success: one BLAS thread, unbuffered, exit 0, nothing cancelled',
          r.returncode == 0 and 'BLAS 1 1 1 1' in r.stdout and cancelled() == [], r.stdout + r.stderr)
    r = run('raise SystemExit(3)', '--cancel-stamp', stamp)
    check('failure: exit 3 passed through, only the arrays of #S cancelled',
          r.returncode == 3 and sorted(cancelled()) == ['4300', '4301'], str(cancelled()))
    r = run('raise SystemExit(3)')
    check('without --cancel-stamp (the prepare job): nothing cancelled', r.returncode == 3 and cancelled() == [])

    reset_fakes(queue)
    p = subprocess.Popen(['bash', job, '--cancel-stamp', stamp, '--', PY, '-c', 'import time; time.sleep(60)'],
                         env=env, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    time.sleep(1.5)
    p.send_signal(signal.SIGTERM)
    try:
        out, _ = p.communicate(timeout=20)
    except subprocess.TimeoutExpired:
        p.kill()
        out = 'timeout'
    check('SIGTERM (scancel, time limit): exit 143, the arrays of #S cancelled',
          p.returncode == 143 and sorted(cancelled()) == ['4300', '4301'], out + str(cancelled()))


def test_smoke_launch():
    print('-- --smoke: the shrunk run, every name test_smoke_* --')
    import experiment_settings as es
    base = es.load(os.path.join(REPO, F))
    sm_ = es.smoke(base)
    keep = lambda x: {k: v for k, v in x.items() if k not in ('R_long_switch_threshold',)}
    check('smoke settings: population, threshold scaled, windows, seeds, one loop of 5, short walltimes',
          sm_['population']['population_size'] == 1000 and sm_['population']['R_switch_threshold'] == 900
          and sm_['population']['final_time'] == 365 and sm_['cal_1']['min_cycles'] == 1
          and sm_['seeds'] == {'cal': 2, 'exp': 2}
          and (sm_['auto_calibration']['max_loops'], sm_['auto_calibration']['steps'],
               sm_['auto_calibration']['seeds']) == (1, 5, 2)
          and sm_['cal_1']['nsr_long']['steps'] == 4 and sm_['cal_2']['nsr_std']['steps'] == 4
          and sm_['slurm']['time'] == '00:30:00' and sm_['slurm']['orchestrator_time'] == '02:00:00',
          json.dumps(sm_)[:400])
    check('smoke settings: scenarios, R switch, onset, targets, consensus, qos, mem kept',
          [keep(x) for x in sm_['scenarios']] == [keep(x) for x in base['scenarios']]
          and sm_['population']['R_after_switch'] == base['population']['R_after_switch']
          and sm_['targets'] == base['targets'] and sm_['consensus'] == base['consensus']
          and sm_['slurm']['qos'] == base['slurm']['qos'] and sm_['slurm']['mem'] == base['slurm']['mem'])

    stamp = 'test-orchestrator-job-40'
    rc, out, calls = launch('--smoke', '--stamp', stamp, '--yes')
    check('--smoke: exit 0, two sbatch calls', rc == 0 and len(calls) == 2, out[-1500:])
    if len(calls) != 2:
        return
    o1, o2 = opts(calls[0]), opts(calls[1])
    c1, c2 = split(calls[0])[1], split(calls[1])[1]
    print(f"       job 1: sbatch {' '.join(split(calls[0])[0])}\n              -- {' '.join(c1)}")
    print(f"       job 2: sbatch {' '.join(split(calls[1])[0])}\n              -- {' '.join(c2)}")
    derived = f'Data/logs/pipeline/test_smoke_settings_Test_R_switch_#{stamp}.json'
    check('the shrunk copy written, equal to experiment_settings.smoke(F)',
          os.path.isfile(os.path.join(CLONE, derived)) and es.load(os.path.join(CLONE, derived)) == sm_)
    check('job 1: test_smoke_orchestrator, 2 h, the stage-1 command on the shrunk copy',
          o1.get('--job-name') == f'test_smoke_orchestrator_#{stamp}' and o1.get('--time') == '02:00:00'
          and o1.get('--qos') == 'standard'
          and o1.get('--output', '').endswith(f'test_smoke_impact_long_shedders_orchestrator_#{stamp}.out')
          and c1 == ['env', 'SIMPLICITY_SMOKE=1', 'python', PIPELINE, '--settings', derived, '--stamp', stamp,
                     '--runner', 'slurm', '--pack-results'], f'{o1} {c1}')
    log = os.path.join(CLONE, 'Data', 'logs', 'pipeline', f'test_smoke_impact_long_shedders_pipeline_#{stamp}.log')
    check('job 2: test_smoke_prepare after job 1, stage2_check.sh around prepare.py on the test store',
          o2.get('--job-name') == f'test_smoke_prepare_#{stamp}' and o2.get('--dependency') == 'afterok:4242'
          and c2 == ['env', 'SIMPLICITY_SLURM_QOS=standard', 'SIMPLICITY_SMOKE=1', 'bash',
                     'scripts/launchers/stage2_check.sh', stamp, log, '--finalize', '--consensus', 'distribution',
                     '--store', os.path.join(CLONE, 'Data', 'test_smoke_figures'), '--', 'python', '-I',
                     'figures_data_processing/prepare.py', '--slurm', '--yes', '--stamp', stamp,
                     '--exp-name', 'test_smoke_impact_long_shedders', '--seeds', '2', '--store',
                     os.path.join(CLONE, 'Data', 'test_smoke_figures'), '--pack', '--', '--warm-shards', '4'],
          str(c2))
    made = [n for n in os.listdir(os.path.join(CLONE, 'Data', 'logs', 'pipeline')) if f'#{stamp}' in n]
    check('launcher log test_smoke_impact_long_shedders_pipeline_and_grid_#S_<time>.log',
          any(n.startswith('test_smoke_impact_long_shedders_pipeline_and_grid_') for n in made), str(made))
    names = [o1['--job-name'], o2['--job-name'], o1['--output'], o2['--output'], derived, log,
             c2[c2.index('--store') + 1], *made]
    check('every name it creates carries test', all('test' in os.path.basename(n) for n in names), str(names))
    check('screen: the check job is test_smoke_check_#S', f"then stage 2's from test_smoke_check_#{stamp}" in out,
          out[-600:])
    check('screen: SMOKE line and the verdict command',
          '\nSMOKE ' in out and f"sed -n '/===== run summary/,$p' Data/logs/pipeline/"
          f"test_smoke_impact_long_shedders_pipeline_#{stamp}.log" in out, out[-900:])
    rc, out, calls = launch('--smoke', '--check-only', '--stamp', 'test-orchestrator-job-41')
    check('--smoke --check-only: passes, submits nothing', rc == 0 and calls == [], out[-600:])


_SUMMARY = r"""
import json, os, sys
repo, data, argv, fail = sys.argv[1], sys.argv[2], json.loads(sys.argv[3]), sys.argv[4]
sys.path[:0] = [repo, os.path.join(repo, "scripts", "experiments_pipeline")]
import experiment_settings as es
es.activate_from_argv(argv)
import simplicity.dir_manager as dm
dm.set_data_dir(data)
import run_impact_long_shedders_pipeline as p
n = [0]
def stage(cmd, log_fh):
    n[0] += 1
    if fail == "cal_2" and "impact_long_shedders_cal_2.py" in cmd[1]:
        raise SystemExit("[FAILED] stage exited 1: test cal_2")
    os.makedirs(p.calibration_dir(a_stamp), exist_ok=True)
def health(experiment, groups, log_fh, label, skip_outputs=()):
    p.step(f"health, {label.split(' (')[0]}", True, "2/2 simulations valid")
p.run_stage = stage
p.dm.get_groups = lambda name: []
p.report_simulation_health = health
p.submit_sanity_plots = lambda *a, **k: []
p.wait_for_sanity_plots = lambda *a, **k: None
p.sanity_plot_path = lambda *a, **k: p.__file__
p.compress_results = lambda *a, **k: "Submitted batch job 777"
a_stamp = argv[argv.index("--stamp") + 1]
sys.argv = ["test_orchestrator_job"] + argv
p.main()
"""


def test_run_summary():
    print('-- the pipeline: a run summary at the end of its log --')
    data = os.path.join(SCRATCH, 'test_summary_data')
    shutil.copytree(os.path.join(CLONE, 'Data', '00_Reference_parameters'),
                    os.path.join(data, '00_Reference_parameters'))
    for fail, stamp in (('', 'test-orchestrator-job-50'), ('cal_2', 'test-orchestrator-job-51')):
        log = os.path.join(SCRATCH, f'test_orchestrator_job_summary_{stamp}.log')
        argv = ['--settings', os.path.join(REPO, F), '--stamp', stamp, '--runner', 'slurm',
                '--pack-results', '--log-file', log]
        r = subprocess.run([PY, '-c', _SUMMARY, REPO, data, json.dumps(argv), fail], cwd=SCRATCH,
                           env=dict(ENV, SIMPLICITY_SMOKE='1'), capture_output=True, text=True)
        text = open(log).read() if os.path.exists(log) else ''
        block = text[text.rfind('===== run summary'):]
        if not fail:
            check('every stage ok: PASS, the stage-1 pack job named', r.returncode == 0
                  and f'===== run summary test_smoke_impact_long_shedders #{stamp}: PASS' in block
                  and all(k in block for k in ('cal_1', 'cal_2', 'experiment (distribution)', 'health, stage 3',
                                               'sanity plots', 'seal', 'artifacts archive', 'pack_job=777')),
                  block + r.stderr[-600:])
            print('       ' + block.replace('\n', '\n       ').rstrip())
        else:
            check('cal_2 fails: FAIL, cal_2 FAILED with the reason, nothing after it',
                  r.returncode != 0 and ': FAIL =====' in block and 'test cal_2' in block
                  and 'experiment (' not in block and 'cal_1' in block, block + r.stderr[-600:])
    shutil.rmtree(os.path.join(SCRATCH, 'Data'), ignore_errors=True)


_SANITY = r"""
import io, json, os, sys
repo, data = sys.argv[1], sys.argv[2]
sys.path[:0] = [repo, os.path.join(repo, "scripts", "experiments_pipeline")]
import simplicity.dir_manager as dm
dm.set_data_dir(data)
import run_impact_long_shedders_pipeline as p
calls = []
class R:
    returncode, stdout, stderr = 0, "Submitted batch job 1", ""
p.subprocess.run = lambda cmd, **k: (calls.append(cmd), R())[1]
p.submit_sanity_plots("test-orchestrator-job-70", 0.0013, 0.00205, io.StringIO(), ["distribution"])
print(json.dumps(calls[0]))
"""


def test_sanity_job_name():
    print('-- sanity-plot job: test_smoke_sanity_plot under --smoke, unchanged otherwise --')
    data = os.path.join(SCRATCH, 'test_sanity_data')
    os.makedirs(data, exist_ok=True)
    got = {}
    for smoke in ('', '1'):
        r = subprocess.run([PY, '-c', _SANITY, REPO, data], cwd=SCRATCH, capture_output=True, text=True,
                           env=dict(ENV, SIMPLICITY_SMOKE=smoke, SIMPLICITY_SLURM_QOS='standard'))
        got[smoke] = json.loads(r.stdout.splitlines()[-1]) if r.returncode == 0 else r.stderr[-400:]
    check('production: no --job-name (the script\'s own #SBATCH sanity_plot)',
          isinstance(got[''], list) and not any(a.startswith('--job-name') for a in got['']), str(got['']))
    check('--smoke: --job-name=test_smoke_sanity_plot, otherwise the same line',
          isinstance(got['1'], list) and '--job-name=test_smoke_sanity_plot' in got['1']
          and [a for a in got['1'] if a != '--job-name=test_smoke_sanity_plot'] ==
          [a.replace('impact_long_shedders', 'test_smoke_impact_long_shedders') for a in got['']], str(got['1']))


def test_stage2_check():
    print('-- stage2_check.sh: the check job and its verdict, smoke and production --')
    stamp = 'test-orchestrator-job-60'
    log = os.path.join(SCRATCH, f'test_orchestrator_job_stage2_{stamp}.log')
    with open(log, 'w') as fh:
        fh.write('  pack job submitted   ok   pack_job=777\n')
    printed = ('print("  array      5001   (0-20)"); print("  tx         5002   (transmission table)"); '
               'print("  explore    5003 / 5004   (detection inputs)"); print("  runs       5005   (x)"); '
               'print("  warm       5006   (4 shards)"); print("  fig1_model 5007   (x)"); '
               'print("  pack       5008  (afterany)")')
    script = os.path.join(REPO, 'scripts', 'launchers', 'stage2_check.sh')
    reset_fakes()
    r = subprocess.run(['bash', script, stamp, log, '--', PY, '-c', printed], cwd=REPO,
                       env=dict(ENV, SIMPLICITY_SLURM_QOS='standard'), capture_output=True, text=True)
    calls = sbatch_calls()
    o = {a.split('=', 1)[0]: a.split('=', 1)[1] for a in (calls[0] if calls else []) if a.startswith('--') and '=' in a}
    check('production: the same check job, named check_#S, output next to the pipeline log',
          r.returncode == 0 and len(calls) == 1 and o.get('--job-name') == f'check_#{stamp}'
          and o.get('--dependency') == 'afterany:5001:5002:5003:5004:5005:5006:5007:5008:777'
          and o.get('--output') == log[:-4] + '_check.out'
          and o.get('--wrap', '').startswith('bash scripts/launchers/stage2_check.sh --check'),
          f'{calls} {r.stderr[-300:]}')
    env = dict(ENV, SIMPLICITY_SLURM_QOS='standard', SIMPLICITY_SMOKE='1')
    reset_fakes()
    r = subprocess.run(['bash', script, stamp, log, '--', PY, '-c', printed], cwd=REPO, env=env,
                       capture_output=True, text=True)
    calls = sbatch_calls()
    o = {a.split('=', 1)[0]: a.split('=', 1)[1] for a in (calls[0] if calls else []) if a.startswith('--') and '=' in a}
    check('check job after every stage-2 job and the stage-1 pack job, --qos, test name',
          r.returncode == 0 and len(calls) == 1
          and o.get('--dependency') == 'afterany:5001:5002:5003:5004:5005:5006:5007:5008:777'
          and o.get('--qos') == 'standard' and o.get('--job-name') == f'test_smoke_check_#{stamp}',
          f'{calls} {r.stderr[-300:]}')
    wrap = o.get('--wrap', '')

    def verdict(rows):
        with open(os.path.join(FAKE, 'sacct'), 'w') as fh:
            fh.write(rows)
        return subprocess.run(['bash', '-c', wrap], cwd=REPO, env=env, capture_output=True, text=True)
    ok = '5001_0|fig2_precompute|COMPLETED|0:0\n5002|fig2_tx|COMPLETED|0:0\n777|simp_pkg|COMPLETED|0:0\n'
    r = verdict(ok)
    check('all COMPLETED: PASS appended to the pipeline log, exit 0',
          r.returncode == 0 and f'===== stage 2 summary #{stamp}: PASS' in open(log).read(), r.stdout + r.stderr)
    r = verdict(ok + '5008|fig2_pack|FAILED|3:0\n')
    text = open(log).read()
    check('one FAILED: FAIL, the job named, exit 1', r.returncode == 1
          and f'===== stage 2 summary #{stamp}: FAIL' in text and 'not completed: 5008|fig2_pack|FAILED' in text,
          text[-500:])
    reset_fakes()
    r = subprocess.run(['bash', script, stamp, log, '--', PY, '-c', 'raise SystemExit(4)'], cwd=REPO,
                       env=env, capture_output=True, text=True)
    check('prepare.py fails: FAIL, its exit code, no check job', r.returncode == 4 and sbatch_calls() == []
          and 'prepare.py exited 4' in open(log).read(), r.stdout + r.stderr)


if __name__ == '__main__':
    make_clone()
    make_fakes()
    test_launch()
    test_settings_keys()
    test_effective_settings()
    test_resume_launch()
    test_phase_resume()
    test_job_script()
    test_smoke_launch()
    test_run_summary()
    test_sanity_job_name()
    test_stage2_check()
    print(f"\n{'ALL PASSED' if not fails else f'{len(fails)} FAILED: ' + '; '.join(fails)}")
    sys.exit(1 if fails else 0)
