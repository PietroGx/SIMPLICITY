#!/usr/bin/env python3
'''scripts/launchers/run_pipeline_and_grid.sh: argument handling and what it
hands the two stages, without Slurm or simulations.

    python tests/test_launcher_args.py

The launcher runs with --check-only --verbose, a fake sbatch on PATH (a
scratch script) and TMUX/CONDA_DEFAULT_ENV set, and its printed plan is
parsed. Its checks may fail (a modified tree); only the plan is read.
Checked:

  the settings file positional and as --settings give the same plan;
  stage 1 is --settings F --stamp S --runner slurm --pack-results and nothing
  the file already says; --seeds N expands to --cal-seeds/--exp-seeds/
  --auto-seeds N and the grid gate's --seeds N; a single flag wins over it;
  --seeds 1 with auto calibration on is refused; typed overrides reach the
  stage that takes them, and only those;
  the pipeline records the same effective settings (setup_data/) and hands
  cal_1 the same command for the v2.6.22 long stage-1 command and the new
  short one, plain and with --seeds 2 (run_stage stubbed: nothing runs);
  the pipeline's run_stage shows a stage's milestones on the console and
  keeps everything in the log (a scratch child process stands in for a stage);
  --smoke hands stage 1 the shrunk settings copy and stage 2 the test_smoke_
  experiment, 2 seeds and the test store;
  job 2 runs prepare.py under scripts/launchers/stage2_check.sh, production
  and --smoke alike, with the run's pipeline log (v2.6.30).

Scratch lives in a temporary directory named test_launcher_args_*.
'''
import atexit
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile

REPO = os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), os.pardir))
PIPE = os.path.join(REPO, 'scripts', 'experiments_pipeline')
LAUNCHER = os.path.join(REPO, 'scripts', 'launchers', 'run_pipeline_and_grid.sh')
F = 'scripts/experiments_settings/Test_R_switch.json'
PIPELINE = 'scripts/experiments_pipeline/run_impact_long_shedders_pipeline.py'
SCRATCH = tempfile.mkdtemp(prefix='test_launcher_args_')
atexit.register(shutil.rmtree, SCRATCH, True)

BIN = os.path.join(SCRATCH, 'bin')
os.makedirs(BIN)
with open(os.path.join(BIN, 'sbatch'), 'w') as fh:
    fh.write('#!/bin/sh\necho "test_launcher_args fake sbatch: $*"\nexit 1\n')
os.chmod(os.path.join(BIN, 'sbatch'), 0o755)

ENV = {k: v for k, v in os.environ.items()
       if k not in ('SBATCH_QOS', 'SIMPLICITY_SLURM_QOS', 'SIMPLICITY_EXPERIMENT_SETTINGS', 'STORE')}
ENV.update(TMUX='test', CONDA_DEFAULT_ENV='simplicity',
           PATH=os.pathsep.join([BIN, os.path.dirname(sys.executable), ENV.get('PATH', '')]))

fails = []


def check(label, ok, detail=''):
    print(f"  [{'ok' if ok else 'FAIL'}] {label}" + (f"  ({detail})" if detail and not ok else ''))
    if not ok:
        fails.append(label)


_n = [0]


def launch(*args):
    """(exit code, stage 1 argv, stage 2 argv, screen) of a --check-only run."""
    _n[0] += 1
    stamp = f'test-launcher-args-{_n[0]}'
    r = subprocess.run(['bash', LAUNCHER, *args, '--stamp', stamp, '--check-only', '--verbose'],
                       cwd=REPO, env=ENV, capture_output=True, text=True)
    plan = {}
    for line in r.stdout.splitlines():
        for k in ('stage 1', 'stage 2'):
            if line.strip().startswith(k + '  '):
                words = line.split('  (only if')[0].split()[2:]
                plan[k] = [w for w in words if '=' not in w or w.startswith('-')]
    return r.returncode, plan.get('stage 1'), plan.get('stage 2'), r.stdout + r.stderr, stamp


def job2(out):
    """job 2's printed plan line: sbatch options, then what the prepare job runs."""
    line = next((l for l in out.splitlines() if l.strip().startswith('job 2  ')), '')
    return line.split()[2:]


def opt(cmd, flag):
    return cmd[cmd.index(flag) + 1] if cmd and flag in cmd else None


def test_launcher():
    print('-- the launcher --')
    rc, s1, s2, out, stamp = launch(F)
    base = ['python', PIPELINE, '--settings', F, '--stamp', stamp, '--runner', 'slurm']
    check('positional file: stage 1 is the short command', s1 == base + ['--pack-results'], str(s1))
    check('stage 2: stamp, experiment, gate seeds and --pack only',
          s2 == ['python', '-I', 'figures_data_processing/prepare.py', '--slurm', '--yes',
                 '--stamp', stamp, '--exp-name', 'impact_long_shedders', '--seeds', '10', '--pack'],
          str(s2))
    j2 = job2(out)
    log = os.path.join(REPO, 'Data', 'logs', 'pipeline', f'impact_long_shedders_pipeline_#{stamp}.log')
    fin = ['--finalize', '--consensus', 'distribution', '--store', os.path.join(REPO, 'Data', 'figures')]
    check('job 2: prepare_#S runs prepare.py under stage2_check.sh with the pipeline log, then finalize',
          f'--job-name=prepare_#{stamp}' in j2
          and j2[j2.index('bash'):j2.index('bash') + 10] == ['bash', 'scripts/launchers/stage2_check.sh', stamp, log, *fin, '--']
          and j2[j2.index('bash') + 10:] == s2 and 'SIMPLICITY_SMOKE=1' not in j2, str(j2))
    check('screen: Data/ deleted once verified', 'Data/ deleted once verified' in out, out[-600:])
    _, _, _, out_k, _ = launch(F, '--keep-data')
    j = job2(out_k)
    check('--keep-data reaches the finalize job', j[j.index('--', j.index('scripts/launchers/stage2_check.sh')) - 1]
          == '--keep-data' and 'Data/ kept (--keep-data)' in out_k, str(j))
    check('screen: compact lines', all(f'\n{k} ' in out for k in ('run', 'calib', 'slurm', 'figures', 'checks'))
          and '\noverrides' not in out, out[-600:])

    rc2, s1b, s2b, _, stamp2 = launch('--settings', F)
    check('--settings F: the same plan', [w.replace(stamp2, stamp) for w in s1b] == s1
          and [w.replace(stamp2, stamp) for w in s2b] == s2, str(s1b))

    _, s1, s2, out, stamp = launch(F, '--seeds', '2')
    check('--seeds 2 -> --cal-seeds 2 --exp-seeds 2 --auto-seeds 2',
          s1 == ['python', PIPELINE, '--settings', F, '--stamp', stamp, '--runner', 'slurm',
                 '--cal-seeds', '2', '--exp-seeds', '2', '--auto-seeds', '2', '--pack-results'], str(s1))
    check('--seeds 2 -> grid gate --seeds 2', opt(s2, '--seeds') == '2', str(s2))
    check('--seeds 2 on the overrides line', '\noverrides  --seeds 2' in out)

    _, s1, s2, _, _ = launch(F, '--seeds', '2', '--exp-seeds', '5')
    check('--exp-seeds 5 wins over --seeds 2', opt(s1, '--exp-seeds') == '5'
          and opt(s1, '--cal-seeds') == '2' and opt(s2, '--seeds') == '5', str(s1))

    _, s1, _, _, _ = launch(F, '--seeds', '2', '--no-auto')
    check('--seeds 2 --no-auto: no --auto-seeds, --no-auto passed',
          '--auto-seeds' not in s1 and '--no-auto' in s1, str(s1))

    rc, s1, _, out, _ = launch(F, '--seeds', '1')
    check('--seeds 1 with auto on: refused (exit 2)', rc == 2 and s1 is None, out[-300:])

    _, s1, s2, _, _ = launch(F, '--slurm-qos', 'test', '--slurm-mem', '2G', '--consensus', 'argmax')
    check('typed slurm/consensus overrides reach stage 1',
          opt(s1, '--slurm-qos') == 'test' and opt(s1, '--slurm-mem') == '2G'
          and opt(s1, '--consensus') == 'argmax', str(s1))
    check('typed --slurm-qos reaches stage 2, the argmax experiment is built',
          opt(s2, '--slurm-qos') == 'test' and opt(s2, '--exp-name') == 'impact_long_shedders_amx', str(s2))

    _, s1, s2, _, _ = launch(F, '--no-compress', '--limit', '4', '--store', os.path.join(SCRATCH, 'test_store'))
    check('--no-compress: neither --pack-results nor --pack, no finalize', '--pack-results' not in s1
          and '--pack' not in s2 and '--finalize' not in s2)
    check('--store/--limit reach stage 2 only', opt(s2, '--store') == os.path.join(SCRATCH, 'test_store')
          and s2[-2:] == ['--limit', '4'] and '--store' not in s1, str(s2))

    _, s1, s2, out, stamp = launch(F, '--smoke')
    check('--smoke: stage 1 on the shrunk copy, stage 2 on test_smoke_* at 2 seeds, test store',
          s1 == ['python', PIPELINE, '--settings',
                 f'Data/logs/pipeline/test_smoke_settings_Test_R_switch_#{stamp}.json',
                 '--stamp', stamp, '--runner', 'slurm', '--pack-results']
          and opt(s2, '--exp-name') == 'test_smoke_impact_long_shedders' and opt(s2, '--seeds') == '2'
          and opt(s2, '--store') == os.path.join(REPO, 'Data', 'test_smoke_figures')
          and s2[-3:] == ['--', '--warm-shards', '4'], f'{s1} {s2}')
    j2 = job2(out)
    log = os.path.join(REPO, 'Data', 'logs', 'pipeline', f'test_smoke_impact_long_shedders_pipeline_#{stamp}.log')
    check('--smoke job 2: test_smoke_prepare_#S, stage2_check.sh under SIMPLICITY_SMOKE=1, the test pipeline log',
          f'--job-name=test_smoke_prepare_#{stamp}' in j2 and 'SIMPLICITY_SMOKE=1' in j2
          and j2[j2.index('bash'):j2.index('bash') + 10] == ['bash', 'scripts/launchers/stage2_check.sh', stamp, log,
                                                             '--finalize', '--consensus', 'distribution', '--store',
                                                             os.path.join(REPO, 'Data', 'test_smoke_figures'), '--'],
          str(j2))
    os.remove(os.path.join(REPO, 'Data', 'logs', 'pipeline', f'test_smoke_settings_Test_R_switch_#{stamp}.json'))

    for args, what in (((F, F), 'two settings files'), ((), 'no settings file'),
                       ((F, '--auto-seeds', '1'), '--auto-seeds 1')):
        r = subprocess.run(['bash', LAUNCHER, *args, '--check-only'], cwd=REPO, env=ENV,
                           capture_output=True, text=True)
        check(f'{what}: refused (exit 2)', r.returncode == 2, r.stderr[-200:])


_DRIVER = r'''
import json, os, sys
repo, pipe, data, argv = sys.argv[1], sys.argv[2], sys.argv[3], json.loads(sys.argv[4])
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
    raise Stop
p.run_stage = stage
sys.argv = ["test_launcher_args"] + argv
try:
    p.main()
except Stop:
    pass
'''


def recorded(stage1, stamp):
    """Effective settings the pipeline records, and its cal_1 command, for a
    stage-1 argv (python and script dropped, the file made absolute)."""
    argv = list(stage1[2:])
    argv[argv.index('--settings') + 1] = os.path.join(REPO, F)
    argv += ['--log-file', os.path.join(SCRATCH, f'test_launcher_args_{stamp}.log')]
    r = subprocess.run([sys.executable, '-c', _DRIVER, REPO, PIPE, DATA, json.dumps(argv)],
                       cwd=SCRATCH, env=ENV, capture_output=True, text=True)
    cal1 = [json.loads(l[5:]) for l in r.stdout.splitlines() if l.startswith('CAL1 ')]
    path = [os.path.join(d, f) for d, _, fs in os.walk(DATA) for f in fs
            if f == 'experiment_settings.json' and f'#{stamp}' in d]
    if r.returncode != 0 or len(path) != 1 or len(cal1) != 1:
        return None, (r.stderr[-600:], path)
    with open(path[0]) as fh:
        s = json.load(fh)
    c = cal1[0]
    c[c.index('--stamp') + 1] = 'S'
    return s, c


DATA = os.path.join(SCRATCH, 'test_data')


def test_effective_settings():
    print('-- effective settings: v2.6.22 long stage-1 command vs the new short one --')
    sys.path[:0] = [REPO, PIPE]
    import simplicity.dir_manager as dm
    shutil.copytree(os.path.join(dm.get_data_dir(), '00_Reference_parameters'),
                    os.path.join(DATA, '00_Reference_parameters'))
    # v2.6.22's launcher printed exactly these for Test_R_switch.json (auto on in the file;
    # mem_cal2 4G since v2.6.32)
    old_long = ['--cal-seeds', '10', '--exp-seeds', '10', '--consensus', 'distribution',
                '--slurm-mem', '3G', '--slurm-mem-cal2', '4G', '--slurm-qos', 'standard',
                '--pack-results', '--auto']
    old_seeds2 = ['--cal-seeds', '2', '--exp-seeds', '2', '--consensus', 'distribution',
                  '--slurm-mem', '3G', '--slurm-mem-cal2', '4G', '--slurm-qos', 'standard',
                  '--pack-results', '--auto', '--auto-seeds', '2']
    for label, new_args, old_tail in (('plain', (), old_long), ('--seeds 2', ('--seeds', '2'), old_seeds2)):
        _, s1, _, out, stamp = launch(F, *new_args)
        old = ['python', PIPELINE, '--settings', F, '--stamp', stamp + '-old', '--runner', 'slurm', *old_tail]
        new_s, new_c = recorded(s1, stamp)
        old_s, old_c = recorded(old, stamp + '-old')
        check(f'{label}: recorded effective settings identical',
              new_s is not None and new_s == old_s, f'{new_c} | {old_c}')
        check(f'{label}: cal_1 command identical', new_s is not None and new_c == old_c,
              f'{new_c} | {old_c}')
        if new_s is not None:
            print(f"       seeds {new_s['seeds']}, auto {new_s['auto_calibration']['enabled']}/"
                  f"{new_s['auto_calibration']['seeds']}, slurm {new_s['slurm']}")


_CHILD = r'''
import time
print("[progress] cal_1 range-finder loop 1/3: SOT, edge_case")
print("Submitted batch job 4242")
print("[12:00:00] test_exp: queued 36 repeats as one held Slurm array (submission 1); at most 500 released")
for i in range(5):
    print(f"[12:00:0{i}] test_exp SimulationsStatus(total=36, completed={i})")
print("WARNING: edge_case: no OSR tuning window")
'''

_CONSOLE = r'''
import io, json, os, sys, contextlib
repo, pipe, log, child, fail = sys.argv[1:6]
sys.path[:0] = [repo, pipe]
import run_impact_long_shedders_pipeline as p
cmd = [sys.executable, "-c", child + ("raise SystemExit(3)" if fail == "1" else "")]
out = io.StringIO()
with open(log, "w") as fh, contextlib.redirect_stdout(out):
    try:
        p.run_stage(cmd, fh)
    except SystemExit as e:
        print("EXIT", str(e)[:20])
sys.__stdout__.write(out.getvalue())
'''


def test_console():
    print('-- run_stage: milestones on the console, everything in the log --')
    for fail in ('0', '1'):
        log = os.path.join(SCRATCH, f'test_launcher_args_console_{fail}.log')
        r = subprocess.run([sys.executable, '-c', _CONSOLE, REPO, PIPE, log, _CHILD, fail],
                           cwd=SCRATCH, env=ENV, capture_output=True, text=True)
        con, full = r.stdout, open(log).read()
        status = con.count('SimulationsStatus')
        if fail == '0':
            check('console: the loop line, the submission with its job, the warning',
                  'cal_1 range-finder loop 1/3' in con and '36 tasks submitted (job 4242)' in con
                  and 'WARNING: edge_case' in con, con)
            check('console: no per-task status lines', status == 0, con)
        else:
            check('a failing stage: its last lines on the console', status == 5 and 'EXIT' in con, con)
        check('log: every line', len(re.findall(r'(?m)^\[12:00:0\d\] test_exp SimulationsStatus', full)) == 5
              and '\nSubmitted batch job 4242' in full, full[-400:])


if __name__ == '__main__':
    test_launcher()
    test_effective_settings()
    test_console()
    print(f"\n{'ALL PASSED' if not fails else f'{len(fails)} FAILED: ' + '; '.join(fails)}")
    sys.exit(1 if fails else 0)
