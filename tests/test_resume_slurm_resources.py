#!/usr/bin/env python3
"""A resume may change slurm.mem, slurm.mem_cal2 and slurm.qos, not slurm.time.

Test_R_switch #20261205-0731 OOMed in cal_2 at mem_cal2=1G, and a resume with
more memory was refused: _identity exempted only the orchestrator keys.
settings_conflict is what the launcher's resume check calls
(scripts/launchers/run_pipeline_and_grid.sh), record_settings what the
pipeline calls. The record must show each invocation's memory.

    python tests/test_resume_slurm_resources.py
"""
import argparse
import atexit
import contextlib
import io
import json
import os
import shutil
import sys
import tempfile

REPO = os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), os.pardir))
sys.path[:0] = [REPO, os.path.join(REPO, 'scripts', 'experiments_pipeline')]

import simplicity.dir_manager as dm                               # noqa: E402
import experiment_settings as es                                  # noqa: E402
import run_impact_long_shedders_pipeline as runner                # noqa: E402

SCRATCH = tempfile.mkdtemp(prefix='test_resume_slurm_resources_')
atexit.register(shutil.rmtree, SCRATCH, True)
dm.set_data_dir(os.path.join(SCRATCH, 'Data'))
STAMP, MODE = 'test_resume_slurm_resources_1', 'distribution'
fails = []


def check(label, got, want):
    ok = got == want
    if not ok:
        fails.append(label)
    print(f"  {'ok  ' if ok else 'FAIL'} {label:66s} got={got!r}")


def eff(**kw):
    a = dict(stamp=STAMP, r_cal1=1.0, r_cal2=1.05, ih_virus_emergence_rate=0.1,
             target_osr_std=0.0013, target_osr_long=0.00205, cal_seeds=30, exp_seeds=50,
             slurm_mem='3G', slurm_mem_cal2='1G', slurm_time='05:00:00', slurm_qos='')
    a.update(kw)
    return runner.effective_settings(argparse.Namespace(**a), MODE)


def record(s):
    try:
        with contextlib.redirect_stdout(io.StringIO()):
            runner.record_settings(s, STAMP, MODE)
        return 'accepted'
    except SystemExit as e:
        return f'refused: {e}'


if __name__ == '__main__':
    saved = os.environ.get(es.SETTINGS_ENV)
    try:
        first = eff()
        path = runner.record_settings(first, STAMP, MODE)
        try:
            runner.record_code_version(STAMP, MODE, first['slurm'])
        except TypeError:
            pass                                            # v2.6.31: no slurm argument

        more = eff(slurm_mem='4G', slurm_mem_cal2='4G', slurm_qos='standard')
        check('launcher check: mem, mem_cal2, qos changed -> no conflict',
              runner.settings_conflict(more, STAMP, MODE), [])
        check('pipeline: resume with them changed is accepted', record(more), 'accepted')
        rec = es.load(path)['slurm']
        check('the record shows this invocation\'s mem, mem_cal2, qos',
              (rec['mem'], rec['mem_cal2'], rec['qos']), ('4G', '4G', 'standard'))
        try:
            with open(runner.record_code_version(STAMP, MODE, more['slurm'])) as fh:
                hist = [(r['slurm']['mem'], r['slurm']['mem_cal2']) for r in json.load(fh)]
        except (TypeError, KeyError, OSError) as e:
            hist = f'{type(e).__name__}: {e}'
        check('code_version.json has every invocation\'s memory', hist,
              [('3G', '1G'), ('4G', '4G')])

        longer = eff(slurm_mem='4G', slurm_mem_cal2='4G', slurm_qos='standard',
                     slurm_time='10:00:00')
        check('launcher check: time changed -> conflict in slurm',
              runner.settings_conflict(longer, STAMP, MODE), ['slurm'])
        check('pipeline: resume with time changed is refused',
              record(longer).startswith('refused') and 'slurm' in record(longer), True)
        check('a refused resume leaves the record alone', es.load(path)['slurm']['time'], '05:00:00')

        seeds = eff(slurm_mem='8G', exp_seeds=7)
        check('another identity key still conflicts', runner.settings_conflict(seeds, STAMP, MODE),
              ['seeds'])

        orch = json.loads(json.dumps(more))
        orch['slurm']['orchestrator_mem'] = '32G'
        check('orchestrator keys: accepted, the record keeps the first launch\'s',
              (record(orch), es.load(path)['slurm']['orchestrator_mem']), ('accepted', '8G'))
    finally:
        if saved is None:
            os.environ.pop(es.SETTINGS_ENV, None)
        else:
            os.environ[es.SETTINGS_ENV] = saved
    print('\nall passed' if not fails else f'\nFAILED: {fails}')
    raise SystemExit(1 if fails else 0)
