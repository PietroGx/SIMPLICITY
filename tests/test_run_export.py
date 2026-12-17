#!/usr/bin/env python3
'''The run export (scripts/run_export.py, GLOSSARY.md) end to end on fixture runs:
pack -> MANIFEST -> verify -> delete -> restore, and every refusal.

    python tests/test_run_export.py

Each fixture is a small fake run in a scratch root named test_run_export_*,
under SIMPLICITY_SMOKE=1 so every experiment, store and log it makes is named
test_smoke_*, with stamps test-run-export-N. Checked:

  pack, then finalize: MANIFEST.txt lists three folders with checksums, the
  run's directories and figure store are deleted, Data/logs/ and a sibling
  experiment whose stamp only starts the same (-2 vs -20) are not, the smoke
  restore of calibration/ is identical;
  restore of calibration/, experiment/, figures/ alone and of all: byte-identical
  to the run before packing; a second restore over it is refused and changes
  nothing; a shared file that differs is refused; calibration/ after
  experiment/ is accepted (the shared files are identical);
  deletion refused (Data/ kept, the reason in the log) when the stage 1 summary
  is FAIL, the stage 2 summary is FAIL or missing, an archive is corrupt, the
  source changed after the pack, --keep-data, or the store resolves outside Data/;
  a patient file in a run is refused by the pack; fig1/ in the store is not
  deleted; a consensus=argmax run splits and restores too;
  repack (pack_cache.sh --here --no-warm on a fake complete grid) packs, deletes
  with --delete-data and restores, and leaves an old-layout export alone;
  restore_run.sh and repack_run.sh submit themselves with --qos where sbatch is;
  stage2_check.sh --finalize submits the finalize job after the check job;
  after calibration_data.py deleted both calibration phases' seed directories,
  pack and finalize PASS, MANIFEST notes each phase, restore all is identical.
'''
import glob
import hashlib
import json
import os
import shutil
import subprocess
import sys
import tempfile

REPO = os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), os.pardir))
sys.path.insert(0, os.path.join(REPO, 'figures_data_processing'))
import storefile as sf                                            # noqa: E402
PY = sys.executable
EXPORT = os.path.join(REPO, 'scripts', 'run_export.py')
N = 'test_smoke_impact_long_shedders'
STORE = os.path.join('Data', 'test_smoke_figures')
GROUPS = ['calib_long__SOT', 'calib_std__standard_only', 'exp__control', 'exp__SOT']
SCRATCH = tempfile.mkdtemp(prefix='test_run_export_')
ENV = dict(os.environ, SIMPLICITY_SMOKE='1', SIMPLICITY_PYTHON=PY)
for k in ('SIMPLICITY_EXPERIMENT_SETTINGS', 'SBATCH_QOS', 'SIMPLICITY_SLURM_QOS', 'STORE', 'STAMP', 'EXP_NAME'):
    ENV.pop(k, None)
fails = []
_n = [0]


def check(label, ok, detail=''):
    print(f"  [{'ok' if ok else 'FAIL'}] {label}" + (f"  ({str(detail)[-900:]})" if detail and not ok else ''))
    if not ok:
        fails.append(label)


def put(path, text='x'):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, 'w') as fh:
        fh.write(text)


def code_hash():
    """The clade build's version token, and the version of the record kind p2."""
    return subprocess.run([PY, '-I', '-c', 'import sys; sys.path[:0]=[sys.argv[1], sys.argv[2]]; '
                           'import compute, kinds; print(compute.code_hash(), kinds.version("p2"))',
                           os.path.join(REPO, 'figures_data_processing'), REPO],
                          capture_output=True, text=True, check=True).stdout.split()


H, P2 = code_hash()


def make_run(stamp, mode='distribution', s1='PASS', s2='PASS', grid=False):
    """A fake run in a new scratch root: (root, run directory names)."""
    _n[0] += 1
    root = os.path.join(SCRATCH, f'test_run_export_{_n[0]}')
    os.makedirs(os.path.join(root, 'Data'))
    # without it, importing the model fetches the reference genome from NCBI
    shutil.copy(os.path.join(REPO, 'Data', 'reference.txt'), os.path.join(root, 'Data', 'reference.txt'))
    D = lambda *p: os.path.join(root, 'Data', *p)
    cal, run = f'{N}_#{stamp}', f'{N}{"_amx" if mode == "argmax" else ""}_#{stamp}'
    sims = []
    for i, g in enumerate(GROUPS):
        d = cal if g.startswith('calib') else run
        sims.append({'id': i, 'group': g, 'parameters': {}})
        put(D(d, '02_Simulations', f'sim_{i:03d}__test.json'), json.dumps({'g': g}))
        put(D(d, '03_Repeats', g, 'repeats.json'), g)
        for s in range(2):
            put(D(d, '04_Output', g, f'sim_{i:03d}__test', f'seed_{s:04d}', 'final_time.csv'), f'{g}{s}')
    for d in dict.fromkeys([cal, run]):
        mine = [x for x in sims if (x['group'].startswith('calib')) == (d == cal) or cal == run]
        put(D(d, '01_Settings', 'settings.json'),
            json.dumps({'groups': [{'name': x['group'], 'n_seeds': 2} for x in mine], 'simulations': mine}))
        put(D(d, 'experiment_state.json'), '{"completed": "test"}')
        put(D(d, 'slurm', 'slurm_logs', 'test.out'), d)
        put(D(d, 'Fit_results', 'test_fit.csv'), d)
    put(D(cal, '05_Plots', f'{cal}_long_nsr_calibration_fit.png'), 'png')
    for f in ('experiment_settings.json', 'code_version.json', 'nsr_calibration_table.csv'):
        put(D(run, 'setup_data', f), json.dumps({'seeds': {'exp': 2}}))
    put(D(run, 'sanity', '05_Plots', f'{N}{"_amx" if mode == "argmax" else ""}_sanity_#{stamp}'
          '_all_scenarios_global_vs_intrahost.png'), 'sanity')
    put(D(f'{N}_auto_calibration_#{stamp}', '04_Output', 'loop1__calib_long__SOT', 'x.csv'), 'loop')
    tag = f'{N}{"_amx" if mode == "argmax" else ""}_{stamp}'
    st = os.path.join(root, STORE, tag)
    put(os.path.join(st, 'exploration', 'cache', f'b1__{H}', 'index.json'), '{"b": 1}')
    put(os.path.join(st, 'exploration', 'tx', 'index.json'), '{"tx": 1}')
    put(os.path.join(st, 'fig3', 'cache', 'p2_a.rec'), json.dumps(dict(kind='p2', version=P2, inputs={})) + '\n{}\n')
    if grid:
        code = ('import sys, os, json; sys.path[:0]=[sys.argv[1], sys.argv[2]]; import sweep, compute\n'
                'for p in sweep.grid():\n'
                '    d = os.path.join(sys.argv[3], compute.params_key(p)); os.makedirs(d, exist_ok=True)\n'
                '    json.dump({"code": compute.code_hash(), "params": p, "counts": {s: 2 for s in compute.SCEN_ORDER}},'
                ' open(os.path.join(d, "index.json"), "w"))\n')
        subprocess.run([PY, '-I', '-c', code, os.path.join(REPO, 'figures_data_processing'), REPO,
                        os.path.join(st, 'exploration', 'cache')], check=True)
    # siblings whose stamp only starts the same, and an unrelated store
    put(D(f'{N}_#{stamp}0', '04_Output', 'calib_long__SOT', 'keep.csv'), 'sibling')
    put(os.path.join(root, STORE, f'{tag}0', 'exploration', 'tx', 'index.json'), 'sibling')
    log = D('logs', 'pipeline', f'{N}_pipeline_#{stamp}.log')
    put(log, ''.join([f'===== run summary {N} #{stamp}: {s1} =====\n' if s1 else '',
                      f'===== stage 2 summary #{stamp}: {s2} =====\n' if s2 else '']))
    return root, [cal, run, f'{N}_auto_calibration_#{stamp}']


def files(root, *tops):
    out = {}
    for t in tops:
        a = os.path.join(root, t)
        for d, _, fs in os.walk(a):
            for f in fs:
                p = os.path.join(d, f)
                r = os.path.relpath(p, root)
                # the studio store by content: unpack compresses a plain record (storefile.py)
                out[r] = sf.digest(p)[1] if r.startswith(STORE) else hashlib.sha256(open(p, 'rb').read()).hexdigest()
    return out


def offline(out):
    if 'from NCBI' in out:
        fails.append('a subprocess fetched the reference genome')
    return out


def run(root, *args, env=None):
    r = subprocess.run([PY, '-I', EXPORT, *args], cwd=root, env=env or ENV, capture_output=True, text=True)
    return r.returncode, offline(r.stdout + r.stderr)


def studio_pack(root, stamp, mode='distribution'):
    exp = f'{N}{"_amx" if mode == "argmax" else ""}'
    r = subprocess.run([PY, '-I', os.path.join(REPO, 'figures_data_processing', 'layout.py'), 'pack',
                        '--base', os.path.join(root, STORE), '--stamp', stamp, '--exp-name', exp,
                        '--dest', os.path.join(root, 'Data_Export', f'{exp}_#{stamp}', 'figures')],
                       cwd=root, env=ENV, capture_output=True, text=True)
    return r.returncode, offline(r.stdout + r.stderr)


def packed(stamp, mode='distribution', **kw):
    root, dirs = make_run(stamp, mode, **kw)
    snap = {k: v for k, v in files(root, *[os.path.join('Data', d) for d in dirs], STORE).items()
            if f'{stamp}0' not in k}
    rc, out = run(root, 'pack', '--stamp', stamp, '--consensus', mode)
    rc2, out2 = studio_pack(root, stamp, mode)
    check(f'{stamp}: pack and studio pack exit 0', rc == 0 and rc2 == 0, out + out2)
    return root, dirs, snap


def finalize(root, stamp, *extra, mode='distribution'):
    return run(root, 'finalize', '--stamp', stamp, '--consensus', mode, '--store', STORE, *extra)


def log_of(root, stamp):
    return open(os.path.join(root, 'Data', 'logs', 'pipeline', f'{N}_pipeline_#{stamp}.log')).read()


def clean(root, dirs, tag):
    for d in dirs:
        shutil.rmtree(os.path.join(root, 'Data', d), ignore_errors=True)
    shutil.rmtree(os.path.join(root, STORE, tag), ignore_errors=True)


def test_chain():
    print('-- pack, finalize, delete, restore --')
    s = 'test-run-export-2'
    root, dirs, snap = packed(s)
    sib = files(root, os.path.join('Data', f'{N}_#{s}0'), os.path.join(STORE, f'{N}_{s}0'))
    ex = os.path.join(root, 'Data_Export', f'{N}_#{s}')
    rc, out = run(root, 'plan', '--stamp', s)
    cal_out, exp_out = out.split('experiment/')
    check('plan: calibration owns the calib groups and the auto experiment, experiment the exp groups and sanity',
          rc == 0 and f'owned   Data/{N}_auto_calibration_#{s}' in cal_out
          and '04_Output/calib_long__SOT' in cal_out and '04_Output/exp__SOT' not in cal_out
          and '04_Output/exp__SOT' in exp_out and f'owned   Data/{N}_#{s}/sanity' in exp_out
          and '02_Simulations/sim_000__test.json' in cal_out and '02_Simulations/sim_003__test.json' in exp_out
          and sorted(l for l in cal_out.splitlines() if 'shared' in l)
          == sorted(l for l in exp_out.splitlines() if 'shared' in l), out)
    rc, out = finalize(root, s)
    man = open(os.path.join(ex, 'MANIFEST.txt')).read() if os.path.isfile(os.path.join(ex, 'MANIFEST.txt')) else ''
    check('finalize exit 0, export summary PASS', rc == 0 and f'export summary #{s}: PASS' in out, out)
    check('MANIFEST: three folders, sha256 per archive, the restore command',
          all(f'\n{p}/\t' in man for p in ('calibration', 'experiment', 'figures'))
          and man.count('\tfile\t') == 0 and man.count('  file\t') >= 4 and 'restore_run.sh' in man
          and 'verified\tyes' in man, man[:1500])
    check('run directories and store deleted (the smoke restore then brings calibration/ back)',
          all(f'[export] deleted Data/{d}\n' in out for d in dirs) and f'deleted {STORE}/{N}_{s}\n' in out
          and not os.path.exists(os.path.join(root, 'Data', dirs[1], '04_Output', 'exp__SOT'))
          and not os.path.exists(os.path.join(root, STORE, f'{N}_{s}')), out)
    check('Data/logs kept', os.path.isfile(os.path.join(root, 'Data', 'logs', 'pipeline', f'{N}_pipeline_#{s}.log')))
    check('sibling _#...-20 and its store untouched',
          files(root, os.path.join('Data', f'{N}_#{s}0'), os.path.join(STORE, f'{N}_{s}0')) == sib)
    check('smoke restore of calibration/ identical', 'smoke restore of calibration/: identical' in out, out)
    calp = [l.split('\t')[1] for l in open(os.path.join(ex, 'calibration', 'calibration.paths'))]
    expp = [l.split('\t')[1].strip() for l in open(os.path.join(ex, 'experiment', 'experiment.paths'))]
    calp = [p.strip() for p in calp]
    sub = lambda keys: {k: v for k, v in snap.items() if any(k == p or k.startswith(p + '/') for p in keys)}
    check('the smoke restore brought back exactly calibration/', files(root, *[os.path.join('Data', d) for d in dirs])
          == sub(calp))
    check('records: settings, table, Fit_results, logs, plots',
          all(glob.glob(os.path.join(ex, 'figures', 'records', 'Data', '**', f), recursive=True) for f in
              ('experiment_settings.json', 'nsr_calibration_table.csv', 'test_fit.csv',
               f'{N}_pipeline_#{s}.log', '*calibration_fit.png', '*global_vs_intrahost.png')))

    tag = f'{N}_{s}'
    for which, keys in (('calibration', calp), ('experiment', expp)):
        clean(root, dirs, tag)
        rc, out = run(root, 'restore', ex, which)
        got = files(root, *[os.path.join('Data', d) for d in dirs], STORE)
        got = {k: v for k, v in got.items() if f'{s}0' not in k}
        check(f'restore {which} alone: byte-identical', rc == 0 and got == sub(keys), out)
    clean(root, dirs, tag)
    rc, out = run(root, 'restore', ex, 'figures')
    got = {k: v for k, v in files(root, STORE).items() if f'{s}0' not in k}
    check('restore figures alone: the store byte-identical', rc == 0 and got == {k: v for k, v in snap.items()
                                                                                    if k.startswith(STORE)}, out)
    clean(root, dirs, tag)
    rc, out = run(root, 'restore', ex, 'all')
    got = {k: v for k, v in files(root, *[os.path.join('Data', d) for d in dirs], STORE).items() if f'{s}0' not in k}
    check('restore all: byte-identical to the run before packing', rc == 0 and got == snap, out)
    before = files(root, 'Data')
    for which in ('all', 'calibration', 'figures'):
        rc, out = run(root, 'restore', ex, which)
        check(f'restore {which} over the restored run: refused, nothing changed',
              rc != 0 and 'REFUSING' in out and files(root, 'Data') == before, out)
    clean(root, dirs, tag)
    rc1, _ = run(root, 'restore', ex, 'experiment')
    rc2, out = run(root, 'restore', ex, 'calibration')
    check('calibration after experiment: accepted, shared files identical', rc1 == 0 and rc2 == 0, out)
    clean(root, dirs, tag)
    run(root, 'restore', ex, 'calibration')
    put(os.path.join(root, 'Data', f'{N}_#{s}', 'Fit_results', 'test_fit.csv'), 'changed')
    before = files(root, 'Data')
    rc, out = run(root, 'restore', ex, 'experiment')
    check('a shared file that differs: refused, nothing changed',
          rc != 0 and 'would overwrite' in out and files(root, 'Data') == before, out)
    with open(os.path.join(ex, 'experiment', 'experiment_part1.tar.xz'), 'r+b') as fh:
        fh.seek(100)
        fh.write(b'\0' * 32)
    clean(root, dirs, tag)
    rc, out = run(root, 'restore', ex, 'experiment')
    check('a corrupt archive: refused by its checksum', rc != 0 and 'checksum differs' in out
          and not os.path.exists(os.path.join(root, 'Data', f'{N}_#{s}')), out)


def kept(label, stamp, why, setup=None, extra=(), **kw):
    root, dirs, snap = packed(stamp, **kw)
    if setup:
        setup(root, stamp)
    rc, out = finalize(root, stamp, *extra)
    still = files(root, *[os.path.join('Data', d) for d in dirs], STORE)
    check(f'{label}: Data/ kept, the reason in the log', all(k in still for k in snap)
          and why in log_of(root, stamp) and 'Data/ kept' in log_of(root, stamp), out)
    return rc, out


def test_refusals():
    print('-- deletion refused --')
    kept('stage 1 FAIL', 'test-run-export-3', 'stage 1 summary FAIL', s1='FAIL')
    kept('stage 2 FAIL', 'test-run-export-4', 'stage 2 summary FAIL', s2='FAIL')
    kept('stage 2 summary missing', 'test-run-export-5', 'stage 2 summary not in the log', s2=None)

    def corrupt(root, s):
        with open(os.path.join(root, 'Data_Export', f'{N}_#{s}', 'calibration', 'calibration_part1.tar.xz'), 'r+b') as fh:
            fh.seek(64)
            fh.write(b'\0' * 32)
    rc, out = kept('a corrupt archive', 'test-run-export-6', 'did not verify', corrupt)
    check('a corrupt archive: export summary FAIL', rc != 0 and 'export summary' in out and ': FAIL' in out, out)
    kept('the source changed after the pack', 'test-run-export-7', 'entries now',
         lambda root, s: put(os.path.join(root, 'Data', f'{N}_#{s}', '04_Output', 'exp__SOT', 'late.csv')))
    kept('--keep-data', 'test-run-export-8', '--keep-data', extra=('--keep-data',))

    def outside(root, s):
        base = os.path.join(root, STORE)
        os.rename(base, os.path.join(root, 'test_outside_store'))
        os.symlink(os.path.join(root, 'test_outside_store'), base)
    kept('a store that resolves outside Data/', 'test-run-export-9', 'resolves outside', outside)

    print('-- patient data, fig1/ --')
    root, dirs = make_run('test-run-export-10')
    put(os.path.join(root, 'Data', dirs[0], 'RealWorldData', 'patient_global_clock.csv'))
    rc, out = run(root, 'pack', '--stamp', 'test-run-export-10')
    check('a patient file in the run: the pack refuses', rc != 0 and 'REFUSING' in out
          and not glob.glob(os.path.join(root, 'Data_Export', '*', 'calibration', '*.verified')), out)
    root, dirs = make_run('test-run-export-11')
    fig1 = os.path.join(root, STORE, f'{N}_test-run-export-11', 'fig1', 'fig1.json')
    put(fig1, 'local')
    run(root, 'pack', '--stamp', 'test-run-export-11')
    studio_pack(root, 'test-run-export-11')
    rc, out = finalize(root, 'test-run-export-11')
    check('fig1/ in the store: not packed, not deleted; the rest is',
          rc == 0 and os.path.isfile(fig1) and not os.path.exists(os.path.join(os.path.dirname(os.path.dirname(fig1)), 'exploration'))
          and 'except' in out, out)
    put(os.path.join(root, 'Data', 'test_patient_run', 'a', 'patient_global_clock.csv'), 'patient')
    put(os.path.join(root, 'Data', 'test_patient_run', 'b', 'other.csv'))
    subprocess.run([PY, '-c', f'import sys; sys.path.insert(0, {os.path.dirname(EXPORT)!r}); '
                    'import run_export as r; r.delete_run(["Data/test_patient_run"])'], cwd=root, env=ENV, capture_output=True)
    check('delete_run keeps a patient file, deletes the rest',
          os.path.isfile(os.path.join(root, 'Data', 'test_patient_run', 'a', 'patient_global_clock.csv'))
          and not os.path.exists(os.path.join(root, 'Data', 'test_patient_run', 'b')))


def test_argmax():
    print('-- consensus argmax --')
    s = 'test-run-export-12'
    root, dirs, snap = packed(s, mode='argmax')
    rc, out = finalize(root, s, mode='argmax')
    check('argmax: finalize PASS and deletes both directories', rc == 0 and 'Data/ deleted' in out
          and all(f'[export] deleted Data/{d}\n' in out for d in dirs)
          and not os.path.exists(os.path.join(root, 'Data', f'{N}_amx_#{s}', '04_Output')), out)
    ex = os.path.join(root, 'Data_Export', f'{N}_amx_#{s}')
    man = open(os.path.join(ex, 'MANIFEST.txt')).read()
    check('argmax: setup_data is shared, the exp groups are experiment\'s',
          f'shared\tData/{N}_amx_#{s}/setup_data' in man and f'owned\tData/{N}_amx_#{s}/04_Output/exp__SOT' in man, man[:2000])
    clean(root, dirs, f'{N}_amx_{s}')
    rc, out = run(root, 'restore', ex, 'all')
    got = {k: v for k, v in files(root, *[os.path.join('Data', d) for d in dirs], STORE).items() if f'{s}0' not in k}
    check('argmax: restore all byte-identical', rc == 0 and got == snap, out)


def test_repack():
    print('-- repack --')
    s = 'test-run-export-13'
    root, dirs = make_run(s, s2='FAIL', grid=True)
    old = [os.path.join(root, 'Data_Export', f'simplicity_export_{N}_#{s}_test_part1.tar.xz'),
           os.path.join(root, 'Data_Export', 'figures', f'{N}_{s}', 'test_old.tar.gz')]
    for p in old:
        put(p, 'old layout')
    snap = files(root, *[os.path.join('Data', d) for d in dirs], STORE)
    env = dict(ENV, PATH=os.pathsep.join([os.path.dirname(PY), ENV['PATH']]), SIMPLICITY_ROOT=root)
    r = subprocess.run(['bash', os.path.join(REPO, 'scripts', 'repack_run.sh'), '--stamp', s, '--store', STORE,
                        '--delete-data', '--no-warm', '--here'], cwd=root, env=env, capture_output=True, text=True)
    out = offline(r.stdout + r.stderr)
    ex = os.path.join(root, 'Data_Export', f'{N}_#{s}')
    check('repack: exit 0, export summary PASS, Data/ deleted (stage 2 FAIL does not gate a repack)',
          r.returncode == 0 and f'export summary #{s}: PASS' in out and 'Data/ deleted' in out, out)
    check('repack: the old-layout copies untouched', all(open(p).read() == 'old layout' for p in old))
    clean(root, dirs, f'{N}_{s}')
    rc, out = run(root, 'restore', ex, 'all')
    got = {k: v for k, v in files(root, *[os.path.join('Data', d) for d in dirs], STORE).items() if f'{s}0' not in k}
    want = {k: v for k, v in snap.items() if f'{s}0' not in k}
    check('repack: restore all byte-identical', rc == 0 and got == want,
          sorted(set(got) ^ set(want))[:6] or out)


def fake_sbatch():
    b = os.path.join(SCRATCH, 'test_bin')
    os.makedirs(b, exist_ok=True)
    with open(os.path.join(b, 'sbatch'), 'w') as fh:
        fh.write('#!/bin/bash\nn=$(( $(cat "$TEST_SBATCH_LOG" 2>/dev/null | grep -c "^CALL") + 500 ))\n'
                 'echo "CALL $*" >> "$TEST_SBATCH_LOG"\necho "$n"\n')
    os.chmod(os.path.join(b, 'sbatch'), 0o755)
    return b


def test_wrappers():
    print('-- the wrappers on a login node, stage2_check.sh --finalize --')
    b, log = fake_sbatch(), os.path.join(SCRATCH, 'test_sbatch.log')
    env = dict(ENV, PATH=os.pathsep.join([b, ENV['PATH']]), TEST_SBATCH_LOG=log, SIMPLICITY_SLURM_QOS='test_qos')
    env.pop('SLURM_JOB_ID', None)
    root, _ = make_run('test-run-export-14')
    env['SIMPLICITY_ROOT'] = root
    ex = os.path.join('Data_Export', f'{N}_#test-run-export-14')
    put(os.path.join(root, ex, 'MANIFEST.txt'), 'test')
    for script, args in (('restore_run.sh', [ex, 'calibration']), ('repack_run.sh', ['--stamp', 'test-run-export-14'])):
        open(log, 'w').close()
        r = subprocess.run(['bash', os.path.join(REPO, 'scripts', script), *args], cwd=root, env=env,
                           capture_output=True, text=True)
        call = open(log).read()
        check(f'{script}: submits itself with --qos and its arguments, runs nothing here',
              r.returncode == 0 and '--qos=test_qos' in call and f'scripts/{script} {" ".join(args)}' in call
              and 'submitted job 500' in r.stdout and not os.path.isdir(os.path.join(root, 'Data_Export', f'{N}_#test-run-export-14', 'calibration')),
              r.stdout + r.stderr + call)
    open(log, 'w').close()
    plog = os.path.join(root, 'Data', 'logs', 'pipeline', f'{N}_pipeline_#test-run-export-14.log')
    r = subprocess.run(['bash', 'scripts/launchers/stage2_check.sh', 'test-run-export-14', plog,
                        '--finalize', '--consensus', 'distribution', '--store', STORE, '--keep-data', '--',
                        'bash', '-c', 'echo "  array      101   (0-20)"; echo "  pack       102  (x)"'],
                       cwd=REPO, env=env, capture_output=True, text=True)
    calls = [l for l in open(log).read().splitlines() if l.startswith('CALL')]
    fin = calls[-1] if len(calls) == 2 else ''
    check('stage2_check.sh: check job, then finalize_#S afterany on it with the run\'s arguments',
          r.returncode == 0 and len(calls) == 2 and 'test_smoke_check_#test-run-export-14' in calls[0]
          and '--job-name=test_smoke_finalize_#test-run-export-14' in fin and '--dependency=afterany:500' in fin
          and '--qos=test_qos' in fin and 'run_export.py finalize --stamp test-run-export-14' in fin
          and '--keep-data' in fin and plog in fin, r.stdout + r.stderr + '\n'.join(calls))


def test_calibration_deleted():
    """The run export after calibration_data.py deleted both phases' seed directories."""
    print('-- calibration data deleted after its phases --')
    s = 'test-run-export-15'
    root, dirs = make_run(s)
    cal, run_d, auto = dirs
    D = lambda *p: os.path.join(root, 'Data', *p)
    for d in (cal, auto):
        put(D(d, 'experiment_state.json'), '{}')
    shutil.copytree(os.path.join(REPO, 'Data', '00_Reference_parameters'), D('00_Reference_parameters'))
    put(D(auto, '01_Settings', 'settings.json'),
        json.dumps({'groups': [{'name': 'loop1__calib_long__SOT', 'n_seeds': 2}], 'simulations': []}))
    put(D(auto, '04_Output', 'loop1__calib_long__SOT', 'sim_000__test', 'seed_0000', 'x.csv'), 'loop')
    code = ('import sys; sys.path[:0] = sys.argv[1:3]; import calibration_data as c\n'
            'import impact_long_shedders_config as cfg, long_nsr_calibration_plot as lp, pandas as pd\n'
            'import simplicity.settings_manager as sm\n'
            'sp = sm.read_standard_parameters_values()\n'
            'lp.write_calibrated_long_nsr(c.os.path.basename(cfg.calibration_dir(sys.argv[3])),\n'
            '    {k: 1e-3 for k in cfg.unique_long_tau_r_long_pairs(sp)}, cfg.SETTINGS["targets"]["osr_long"], "exp")\n'
            'pd.DataFrame([dict(scenario_name=s["name"], tau_3_long=0.0, long_shedders_ratio=s["long_shedders_ratio"],\n'
            '    susceptibility_long=1.0, R=1.0, IH_virus_emergence_rate=0.1, R_long=0.0,\n'
            '    nucleotide_substitution_rate=1e-4, nucleotide_substitution_rate_long=1e-3) for s in cfg.SCENARIOS]\n'
            '    ).to_csv(cfg.table_path(sys.argv[3], "distribution"), index=False)\n'
            'for p in ("cal_1", "cal_2"): c.delete_phase(p, sys.argv[3], "distribution")')
    r = subprocess.run([PY, '-I', '-c', code, REPO, os.path.join(REPO, 'scripts', 'experiments_pipeline'), s],
                       cwd=root, env=ENV, capture_output=True, text=True)
    seeds = lambda d: [os.path.relpath(a, D(d)) for a, ds, _ in os.walk(D(d, '04_Output')) if os.path.basename(a).startswith('seed_')]
    check('both phases deleted: no calibration seed directory left, the exp groups\' kept',
          r.returncode == 0 and not [x for x in seeds(cal) if '/calib_' in '/' + x]
          and not seeds(auto) and len([x for x in seeds(run_d) if 'exp__' in x]) == 4, offline(r.stdout + r.stderr))
    snap = {k: v for k, v in files(root, *[os.path.join('Data', d) for d in dirs], STORE).items() if f'{s}0' not in k}
    rc, out = run(root, 'pack', '--stamp', s)
    rc2, out2 = studio_pack(root, s)
    rc3, out3 = finalize(root, s)
    ex = os.path.join(root, 'Data_Export', f'{N}_#{s}')
    man = open(os.path.join(ex, 'MANIFEST.txt')).read() if os.path.isfile(os.path.join(ex, 'MANIFEST.txt')) else ''
    check('pack, studio pack, finalize: PASS, Data/ deleted',
          rc == rc2 == rc3 == 0 and f'export summary #{s}: PASS' in out3 and 'Data/ deleted' in out3, out + out2 + out3)
    check('MANIFEST notes each deleted phase under calibration/',
          all(f'  note\t{p}: seed directories under 04_Output deleted' in man.split('\nexperiment/')[0]
              for p in ('cal_1', 'cal_2')) and 'verified\tyes' in man, man[:2500])
    check('records/ holds the deletion record',
          bool(glob.glob(os.path.join(ex, 'figures', 'records', 'Data', '**', 'calibration_data_deleted.json'),
                         recursive=True)))
    clean(root, dirs, f'{N}_{s}')
    rc, out = run(root, 'restore', ex, 'all')
    got = {k: v for k, v in files(root, *[os.path.join('Data', d) for d in dirs], STORE).items() if f'{s}0' not in k}
    check('restore all: byte-identical to the run after the deletion', rc == 0 and got == snap, out)


if __name__ == '__main__':
    try:
        test_chain()
        test_refusals()
        test_argmax()
        test_repack()
        test_wrappers()
        test_calibration_deleted()
    finally:
        shutil.rmtree(SCRATCH, ignore_errors=True)
    print(f"\n{'FAILED: ' + ', '.join(fails) if fails else 'all passed'}")
    sys.exit(1 if fails else 0)
