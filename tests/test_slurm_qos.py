#!/usr/bin/env python3
"""Every sbatch SIMPLICITY makes names its QOS (--qos=) when one is set, and
nothing otherwise. Curta's job_submit.lua refuses a job whose QOS is not on the
command line, SBATCH_QOS or not (v2.6.20).

subprocess.run is stubbed: nothing reaches Slurm. Run from the repo root:
    python -I tests/test_slurm_qos.py
"""
import argparse
import atexit
import contextlib
import io
import os
import shutil
import sys
import tempfile

ROOT = os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), os.pardir))
sys.path[:0] = [ROOT, os.path.join(ROOT, 'scripts', 'experiments_pipeline')]
for k in ('SIMPLICITY_SLURM_QOS', 'SBATCH_QOS', 'SIMPLICITY_EXPERIMENT_SETTINGS'):
    os.environ.pop(k, None)

import simplicity.dir_manager as dm

_SCRATCH = tempfile.mkdtemp(prefix='test_slurm_qos_')
shutil.copytree(os.path.join(dm.get_data_dir(), '00_Reference_parameters'),
                os.path.join(_SCRATCH, '00_Reference_parameters'))
dm.set_data_dir(_SCRATCH)
atexit.register(shutil.rmtree, _SCRATCH, True)

import experiment_settings as es
import impact_long_shedders_config as cfg
import run_impact_long_shedders_pipeline as pipeline
import simplicity.runners.slurm as slurm

_fails = []


def check(label, got, want):
    ok = got == want
    if not ok:
        _fails.append(label)
    print(f"  {'ok  ' if ok else 'FAIL'} {label:60s} got={got!r}")


@contextlib.contextmanager
def env(**kv):
    old = {k: os.environ.get(k) for k in kv}
    os.environ.update({k: v for k, v in kv.items() if v is not None})
    for k, v in kv.items():
        if v is None:
            os.environ.pop(k, None)
    try:
        yield
    finally:
        for k, v in old.items():
            if v is None:
                os.environ.pop(k, None)
            else:
                os.environ[k] = v


class _Stop(Exception):
    pass


def test_precedence():
    print('-- dir_manager.slurm_qos: SIMPLICITY_SLURM_QOS, else SBATCH_QOS, else none --')
    for simp, sb, want in (('', None, []), ('standard', None, ['--qos=standard']),
                           ('', 'standard', ['--qos=standard']),
                           ('a', 'b', ['--qos=a'])):
        with env(SIMPLICITY_SLURM_QOS=simp, SBATCH_QOS=sb):
            check(f'SIMPLICITY_SLURM_QOS={simp!r} SBATCH_QOS={sb!r}', dm.slurm_qos_args(), want)


def submit_args():
    """The args simplicity.runners.slurm.submit_simulations hands to sbatch."""
    got = []

    def fake(args, **k):
        got.append(list(args))
        raise _Stop

    real_run, real_logs = slurm.subprocess.run, slurm.dm.get_slurm_logs_dir
    slurm.subprocess.run, slurm.dm.get_slurm_logs_dir = fake, lambda name: '/logs'
    try:
        slurm.submit_simulations('test_slurm_qos_#1', cfg.phase_offset, 'sub1',
                                 [('g', 0), ('g', 1)])
    except _Stop:
        pass
    finally:
        slurm.subprocess.run, slurm.dm.get_slurm_logs_dir = real_run, real_logs
    return got[0]


def test_simulation_array():
    print('-- simulation arrays (simplicity/runners/slurm.py) --')
    # the argument list as it was before v2.6.20, spelt out
    # v2.6.31 added --parsable, for the job id the phase releases by
    before = ['sbatch' + slurm.get_platform_executable_extension(), '--array=1-2', '--hold',
              '--parsable', '--time=05:00:00', '--mem=1G', '--job-name=test_slurm_qos_#1',
              '--output=/logs/test_slurm_qos_#1-%A_%a.out',
              '--error=/logs/test_slurm_qos_#1-%A_%a.err']
    with env(SIMPLICITY_SLURM_QOS='', SBATCH_QOS=None,
             SIMPLICITY_SLURM_MEM='1G', SIMPLICITY_SLURM_TIME='05:00:00'):
        check('no QOS: byte-identical to before', submit_args(), before)
        with env(SIMPLICITY_SLURM_QOS='standard'):
            got = submit_args()
            check('SIMPLICITY_SLURM_QOS=standard: --qos=standard',
                  got, before[:6] + ['--qos=standard'] + before[6:])
        with env(SBATCH_QOS='standard'):
            check('SBATCH_QOS alone: --qos=standard', '--qos=standard' in submit_args(), True)


def sanity_cmds():
    calls = []

    class R:
        returncode, stdout, stderr = 0, 'Submitted batch job 1', ''

    real = pipeline.subprocess.run
    pipeline.subprocess.run = lambda cmd, **k: (calls.append(cmd), R())[1]
    try:
        with contextlib.redirect_stdout(io.StringIO()):
            pipeline.submit_sanity_plots(7, 0.0013, 0.00205, io.StringIO(), ['distribution'])
    finally:
        pipeline.subprocess.run = real
    return calls[0]


def test_sanity_plot():
    print('-- sanity-plot jobs (run_impact_long_shedders_pipeline.py) --')
    with env(SIMPLICITY_SLURM_QOS='', SBATCH_QOS=None):
        bare = sanity_cmds()
        check('no QOS: no --qos at all', [a for a in bare if a.startswith('--qos')], [])
        with env(SIMPLICITY_SLURM_QOS='standard'):
            check('QOS: --qos=standard right after sbatch, rest unchanged',
                  sanity_cmds(), [bare[0], '--qos=standard'] + bare[1:])


def test_settings():
    print('-- slurm.qos in the settings file --')
    s = es.load(os.path.join(es.SETTINGS_DIR, 'Test_R_switch.json'))
    check('Test_R_switch.json: slurm.qos', s['slurm']['qos'], 'standard')
    raw = es.with_defaults(dict(s, slurm={'mem': '3G', 'mem_cal2': None, 'time': None}))
    check('a file without slurm.qos loads, qos None', raw['slurm']['qos'], None)
    check('...and validates', es.validate(raw), [])
    for bad in ('', 'two words', 'std\n', 3):
        bs = dict(raw, slurm=dict(raw['slurm'], qos=bad))
        check(f'qos {bad!r} refused', any('slurm.qos' in e for e in es.validate(bs)), True)
    base = dict(stamp='9', r_cal1=1.0, r_cal2=1.05, ih_virus_emergence_rate=0.1,
                target_osr_std=0.0013, target_osr_long=0.00205, cal_seeds=30,
                exp_seeds=50, slurm_mem='3G', slurm_mem_cal2='1G', slurm_time='05:00:00')
    for flag, want in (('standard', 'standard'), ('', None)):
        eff = pipeline.effective_settings(argparse.Namespace(**base, slurm_qos=flag),
                                          'distribution')
        check(f'--slurm-qos {flag!r} recorded as {want!r}', eff['slurm']['qos'], want)


if __name__ == '__main__':
    test_precedence()
    test_simulation_array()
    test_sanity_plot()
    test_settings()
    print(f"\n{'FAILED: ' + ', '.join(_fails) if _fails else 'all passed'}")
    sys.exit(1 if _fails else 0)
