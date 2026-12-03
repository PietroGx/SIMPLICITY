#!/usr/bin/env python3
'''What a run exports must be what that run produced -- nothing else.

    python tests/test_export_packaging.py

WHY

Two bugs of the same shape, both visible on run #2.

1. The artifacts zip walked CONSENSUS_MODES and looked for a sanity grid per
   mode, while the orchestrator has refused to run more than one mode since
   v2.4.93. Every distribution run therefore printed

       [skip] artifact not found: Data/impact_long_shedders_amx_sanity_#2/...

   for a file nothing had been asked to write. Cosmetic, but it trains the eye
   to read skip lines as normal -- and a skip line is how a genuinely missing
   figure would announce itself.

2. The export handed package_simplicity_data.sh `Data` + `_#<n>` and let it
   glob. `Data/*_#2` also matches `nsr_range_finder_test_s1_#2`, so a probe
   directory rode along inside the run's tarball. A run's directories are
   knowable; run_export_dirs names them.

Both are the same mistake: deriving a set by matching when it could be stated.
So the checks here are about the SET -- what goes in and what stays out -- not
about whether the packer compresses.

The last section runs the real shell script over a tree that contains a decoy,
then runs the old glob over the same tree to show the decoy really would have
been swept in. It needs pixz; without it that section reports SKIP and the
rest still runs.
'''
import io
import os
import shutil
import subprocess
import sys
import tempfile
import zipfile

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(HERE)
sys.path.insert(0, REPO)
sys.path.insert(0, os.path.join(REPO, 'scripts'))
sys.path.insert(0, os.path.join(REPO, 'scripts', 'experiments_pipeline'))

import simplicity.dir_manager as dm

import impact_long_shedders_config as cfg
import run_impact_long_shedders_pipeline as pipeline

PKG_SCRIPT = os.path.join(REPO, 'scripts', 'package_simplicity_data.sh')
failures = []


def check(label, got, want):
    ok = got == want
    print(f"  [{'ok ' if ok else 'FAIL'}] {label}: {got!r}")
    if not ok:
        failures.append(f'{label}: got {got!r}, want {want!r}')


def plant(root, name, *files):
    d = os.path.join(root, 'Data', name)
    os.makedirs(d, exist_ok=True)
    for f in files or ('marker.txt',):
        p = os.path.join(d, f)
        os.makedirs(os.path.dirname(p), exist_ok=True)
        with open(p, 'w') as fh:
            fh.write('x')
    return d


# ===========================================================================
def test_export_dirs():
    print('\n=== run_export_dirs names the directories a run writes')
    data = dm.get_data_dir()
    cal = os.path.join(data, 'impact_long_shedders_#7')
    for mode, root in (
            ('distribution', cal),
            ('argmax', os.path.join(data, 'impact_long_shedders_amx_#7'))):
        dirs = cfg.run_export_dirs(7, mode)
        # cal_1 and cal_2 write the bare-EXP_NAME experiment in every mode;
        # argmax production writes _amx. It used to name only the latter.
        check(f'{mode}: calibration then production', dirs, list(dict.fromkeys([cal, root])))
        check(f'{mode}: setup data is inside it',
              cfg.setup_dir(7, mode).startswith(root + os.sep), True)
        check(f'{mode}: so is the sanity grid',
              cfg.sanity_plot_path(7, mode).startswith(root + os.sep), True)
    # the whole point: nothing in the list is a pattern
    globby = [d for d in cfg.run_export_dirs(7) if set('*?[') & set(d)]
    check('no wildcards anywhere in the list', globby, [])
    check('default mode is the default consensus',
          cfg.run_export_dirs(7), cfg.run_export_dirs(7, cfg.DEFAULT_CONSENSUS))


# ===========================================================================
def test_artifacts_archive():
    print('\n=== the artifacts zip collects the mode that ran, and only that')
    root = tempfile.mkdtemp(prefix='test_export_packaging_')
    # dm.set_data_dir, not os.chdir: dm.DEFAULT_DATA_DIR is the cwd's Data/ as
    # captured at import and does not follow a later chdir, so the config's
    # helpers would still name the LIVE Data/impact_long_shedders_#3 -- the
    # distribution half of this section then passes on that run's plots, and
    # plant() writes into it through the ../ that relpath produces.
    saved_data = dm.get_data_dir()
    dm.set_data_dir(os.path.join(root, 'Data'))
    try:
        num = 3
        exp = cfg.run_exp_name(num)
        # BOTH modes fully on disk, so the mode asked for is the only thing
        # that can decide which artifacts are picked up. Each mode's sanity
        # grid nests inside that mode's own run directory; the calibration
        # fits are where cal_1 and cal_2 write them, the bare-EXP_NAME
        # experiment, in every mode.
        plant(root, exp,
              f'05_Plots/{exp}_long_nsr_calibration_fit.png',
              f'05_Plots/{exp}_std_nsr_calibration_fit.png')
        for mode in cfg.CONSENSUS_MODES:
            run = cfg.run_exp_name(num, mode)
            plant(root, run,
                  f'setup_data/{pipeline.es.RUN_SETTINGS_FILENAME}',
                  f'setup_data/{pipeline.CODE_VERSION_FILENAME}')
            rel = os.path.relpath(cfg.sanity_plot_path(num, mode),
                                  dm.get_data_dir())
            plant(root, os.path.dirname(rel), os.path.basename(rel))
        log = os.path.join(root, 'pipeline.log')
        with open(log, 'w') as fh:
            fh.write('log')

        for mode in cfg.CONSENSUS_MODES:
            other = [m for m in cfg.CONSENSUS_MODES if m != mode][0]
            zpath = os.path.join(root, f'artifacts_{mode}.zip')
            pipeline.write_artifacts_archive(zpath, num, log, [mode])
            names = sorted(zipfile.ZipFile(zpath).namelist())
            check(f'{mode}: six artifacts', len(names), 6)
            check(f'{mode}: the run\'s settings file is in',
                  pipeline.es.RUN_SETTINGS_FILENAME in names, True)
            check(f'{mode}: its own grid is in',
                  os.path.basename(cfg.sanity_plot_path(num, mode)) in names,
                  True)
            check(f'{mode}: the other grid is NOT in',
                  os.path.basename(cfg.sanity_plot_path(num, other)) in names,
                  False)
            check(f'{mode}: both calibration fits are in',
                  sum(1 for n in names if n.endswith('_calibration_fit.png')), 2)

        print('\n=== a genuinely missing figure is still reported')
        os.remove(os.path.join(root, 'Data', exp, '05_Plots',
                               f'{exp}_std_nsr_calibration_fit.png'))
        zpath = os.path.join(root, 'artifacts_missing.zip')
        code = ('import sys\n'
                'sys.path[:0] = %r\n'
                'import simplicity.dir_manager as dm\n'
                'import run_impact_long_shedders_pipeline as p\n'
                'dm.set_data_dir(%r)\n'
                'p.write_artifacts_archive(%r, %d, %r, ["distribution"])\n'
                % (sys.path[:3], dm.get_data_dir(), zpath, num, log))
        r = subprocess.run([sys.executable, '-c', code],
                           capture_output=True, text=True)
        skips = [l for l in r.stdout.splitlines() if 'artifact not found' in l]
        check('one skip line, for the file really missing', len(skips), 1)
        check('and it names the std fit',
              'std_nsr_calibration_fit' in (skips[0] if skips else ''), True)
    finally:
        dm.set_data_dir(saved_data)
        shutil.rmtree(root, ignore_errors=True)


# ===========================================================================
def test_compress_command():
    print('\n=== the export command names directories; no SOURCE_DIR/SUFFIX')
    captured = {}

    class FakeResult:
        returncode = 0
        stdout = 'Submitted batch job 1'

    def fake_run(cmd, **kw):
        captured['cmd'] = cmd
        captured['env'] = kw.get('env')
        return FakeResult()

    log = io.StringIO()
    real_run = pipeline.subprocess.run
    pipeline.subprocess.run = fake_run
    try:
        for mode in cfg.CONSENSUS_MODES:
            pipeline.compress_results(4, log, mode, keep_slurm_logs=True)
            cmd = captured['cmd']
            check(f'{mode}: calls the packer',
                  os.path.basename(cmd[0]), 'package_simplicity_data.sh')
            dirs = [cmd[i + 1] for i, a in enumerate(cmd) if a == '--dir']
            check(f'{mode}: --dir list is run_export_dirs',
                  dirs, cfg.run_export_dirs(4, mode))
            check(f'{mode}: tagged with the experiment',
                  cmd[cmd.index('--tag') + 1], f'{cfg.exp_name(mode)}_#4')
            check(f'{mode}: submitted to slurm', '--slurm' in cmd, True)
            # the old call was [script, "Data", "_#4", "--slurm"]
            check(f'{mode}: no bare suffix argument', '_#4' in cmd, False)
            check(f'{mode}: no bare source directory', 'Data' in cmd, False)
        check('slurm logs kept when asked',
              captured['env']['SIMPLICITY_KEEP_SLURM_LOGS'], '1')
        pipeline.compress_results(4, log, cfg.DEFAULT_CONSENSUS,
                                  keep_slurm_logs=False)
        check('and dropped when not',
              captured['env']['SIMPLICITY_KEEP_SLURM_LOGS'], '0')

        # carried over from tests/test_parallel_dispatch.py, retired with the
        # per-scenario threading it was written for: the data is on disk and
        # intact whatever the packer does, so a packing failure is reported
        # rather than raised -- it must not read as a failed run.
        class Failed:
            returncode = 1
            stdout = 'pixz not found'

        pipeline.subprocess.run = lambda cmd, **kw: Failed()
        out = pipeline.compress_results(4, log, cfg.DEFAULT_CONSENSUS)
        check('a packing failure is reported, not raised', out, None)
        check('and the log says how to pack it by hand',
              '--dir' in log.getvalue() and 'packaging exited 1' in log.getvalue(),
              True)
        check('with the slurm logs kept',
              'SIMPLICITY_KEEP_SLURM_LOGS=1 ' in log.getvalue(), True)
    finally:
        pipeline.subprocess.run = real_run


# ===========================================================================
def _top_level(archive):
    '''The run directories inside the archive, and the archive layout pinned.

    run_export_dirs is absolute whenever the data directory is -- which in a
    run it always is -- and tar stores whatever path it is handed, so an
    absolute --dir used to prefix every member with home/pietro/... . The
    packer now passes tar a -C base plus a Data/<experiment> member name, so
    the prefix is the same either way. Accepting both spellings here is what
    let that through.'''
    out = subprocess.run(['tar', '-I', 'pixz', '-tf', archive],
                         capture_output=True, text=True)
    data = os.path.basename(dm.get_data_dir())
    members = [m.strip('/').split('/') for m in out.stdout.split() if m.strip('/')]
    stray = sorted({'/'.join(p) for p in members
                    if len(p) < 2 or p[0] != data})
    check(f'{len(members)} members, all under {data}/<experiment>/', stray, [])
    return sorted({p[1] for p in members if len(p) > 1 and p[0] == data})


def test_packer_end_to_end():
    print('\n=== the real packer over a tree holding a decoy')
    if shutil.which('pixz') is None:
        print('  [SKIP] pixz not installed; the shell packer cannot run here')
        return
    root = tempfile.mkdtemp(prefix='test_export_packaging_pack_')
    cwd = os.getcwd()
    saved_data = dm.get_data_dir()
    try:
        # the packer writes Data_Export/ into the cwd, so this one moves both
        os.chdir(root)
        dm.set_data_dir(os.path.join(root, 'Data'))
        os.makedirs('scripts', exist_ok=True)
        shutil.copy(PKG_SCRIPT, 'scripts/')
        wanted = sorted(os.path.basename(d) for d in cfg.run_export_dirs(2))
        # the decoy is real: tests/run_nsr_range_finder.sh writes this name
        decoy = 'nsr_range_finder_test_s1_#2'
        for name in wanted + [decoy, f'{cfg.EXP_NAME}_#20']:
            plant(root, name, '05_Plots/a.png')

        cmd = ['bash', 'scripts/package_simplicity_data.sh']
        for d in cfg.run_export_dirs(2):
            cmd += ['--dir', d]
        cmd += ['--tag', f'{cfg.EXP_NAME}_#2']
        env = dict(os.environ, SIMPLICITY_KEEP_SLURM_LOGS='1')
        r = subprocess.run(cmd, capture_output=True, text=True, env=env)
        check('packer succeeded', r.returncode, 0)
        archives = sorted(os.listdir('Data_Export'))
        check('one archive', len(archives), 1)
        check('named for the experiment, not just the date',
              f'{cfg.EXP_NAME}_#2' in archives[0], True)
        packed = _top_level(os.path.join('Data_Export', archives[0]))
        check('packed exactly the run directories', packed, wanted)
        check('the probe directory stayed out', decoy in packed, False)
        check('and so did _#20', f'{cfg.EXP_NAME}_#20' in packed, False)

        print('\n  -- negative control: the glob this replaced --')
        shutil.rmtree('Data_Export')
        subprocess.run(['bash', 'scripts/package_simplicity_data.sh',
                        'Data', '_#2'], capture_output=True, text=True, env=env)
        globbed = _top_level(os.path.join(
            'Data_Export', sorted(os.listdir('Data_Export'))[0]))
        check('the old glob DID sweep the probe in', decoy in globbed, True)
        check('which is the bug this test exists for', globbed != packed, True)
    finally:
        os.chdir(cwd)
        dm.set_data_dir(saved_data)
        shutil.rmtree(root, ignore_errors=True)


# ===========================================================================
RECON_SCRIPT = os.path.join(REPO, 'scripts', 'reconstruct_simplicity_data.sh')


def _pack(cmd, **env):
    return subprocess.run(['bash', 'scripts/package_simplicity_data.sh'] + cmd,
                          capture_output=True, text=True,
                          env=dict(os.environ, **env))


def test_packer_checks():
    print('\n=== the packer fails loudly, splits a large directory, and round-trips')
    if shutil.which('pixz') is None:
        print('  [SKIP] pixz not installed; the shell packer cannot run here')
        return
    root = tempfile.mkdtemp(prefix='test_export_packaging_checks_')
    cwd = os.getcwd()
    try:
        os.chdir(root)
        os.makedirs('scripts')
        shutil.copy(PKG_SCRIPT, 'scripts/')
        shutil.copy(RECON_SCRIPT, 'scripts/')
        big = plant(root, 'test_pack_big_#1', 'slurm/task_1.out',
                    *[f'g{i}/f{j}.csv' for i in range(4) for j in range(5)])
        for d, _, fs in os.walk(big):
            for f in fs:
                with open(os.path.join(d, f), 'w') as fh:
                    fh.write(os.urandom(600).hex())
        n_src = sum(1 + len(fs) for _, _, fs in os.walk(big))

        print('  -- an unreadable file fails the pack, and slurm/ survives it')
        bad = os.path.join(big, 'g0', 'f0.csv')
        os.chmod(bad, 0)
        r = _pack(['--dir', big, '--tag', 'test_unreadable'])
        check('exit nonzero', r.returncode != 0, True)
        check('no SUCCESS line', 'SUCCESS' in r.stdout, False)
        check('slurm/ kept: its archive failed', os.path.isdir(os.path.join(big, 'slurm')), True)
        check('no .tar.xz left for it', [n for n in os.listdir('Data_Export')
                                         if n.endswith('.tar.xz')], [])
        os.chmod(bad, 0o644)
        shutil.rmtree('Data_Export')

        print('  -- patient data or Figure 1 output in the selection is refused')
        for leak in ('RealWorldData/patient_global_clock.csv', 'fig1/fig1.json',
                     'Figure_1_x_#1.png', 'storyline/fig1.png'):
            d = plant(root, 'test_pack_leak_#1', leak)
            r = _pack(['--dir', d, '--tag', 'test_leak'])
            check(f'{leak}: refused', (r.returncode != 0, 'REFUSING' in r.stdout,
                                       os.path.isdir('Data_Export')), (True, True, False))
            shutil.rmtree(d)

        print('  -- one directory over the part size splits; each part verifies')
        want = {os.path.relpath(os.path.join(d, f), root): open(os.path.join(d, f)).read()
                for d, _, fs in os.walk(big) for f in fs}
        r = _pack(['--dir', big, '--tag', 'test_split'],
                  SIMPLICITY_PACK_PART_BYTES='8000')
        check('exit 0', r.returncode, 0)
        parts = sorted(n for n in os.listdir('Data_Export') if n.endswith('.tar.xz'))
        check('several parts', len(parts) > 2, True)
        members = []
        for a in parts:
            out = subprocess.run(['tar', '-I', 'pixz', '-tf', os.path.join('Data_Export', a)],
                                 capture_output=True, text=True).stdout.split()
            members += out
        check('every source entry in exactly one part', len(members), n_src)
        check('slurm/ archived, then removed once verified',
              (any('/slurm/task_1.out' in m for m in members),
               os.path.isdir(os.path.join(big, 'slurm'))), (True, False))

        print('  -- reconstruct restores the split set, slurm/ included')
        shutil.rmtree(os.path.join(root, 'Data'))
        stale = os.path.join('Data_Export', 'simplicity_export_test_old_20000101_part1.tar.xz')
        shutil.copy(os.path.join('Data_Export', parts[0]), stale)
        r = subprocess.run(['bash', 'scripts/reconstruct_simplicity_data.sh'],
                           capture_output=True, text=True)
        check('two sets present: refused without naming one', r.returncode != 0
              and not os.path.exists('Data'), True)
        os.remove(stale)
        r = subprocess.run(['bash', 'scripts/reconstruct_simplicity_data.sh', 'test_split'],
                           capture_output=True, text=True)
        check('reconstruct exit 0', r.returncode, 0)
        got = {os.path.relpath(os.path.join(d, f), root): open(os.path.join(d, f)).read()
               for d, _, fs in os.walk(os.path.join(root, 'Data')) for f in fs}
        check('every file back, byte for byte', got == want, True)
        with open(os.path.join('Data_Export', parts[0]), 'r+b') as fh:
            fh.seek(200)
            fh.write(b'\0' * 64)
        r = subprocess.run(['bash', 'scripts/reconstruct_simplicity_data.sh', 'test_split'],
                           capture_output=True, text=True)
        check('a corrupt part fails reconstruct', r.returncode != 0, True)

        print('  -- --slurm: absolute paths, and a failed sbatch is a failure')
        fake = os.path.join(root, 'test_bin')
        os.makedirs(fake)
        with open(os.path.join(fake, 'sbatch'), 'w') as fh:
            fh.write('#!/bin/bash\nprintf "%s\\n" "$@" > "$TEST_SBATCH_ARGS"\nexit ${TEST_SBATCH_RC:-0}\n')
        os.chmod(os.path.join(fake, 'sbatch'), 0o755)
        env = dict(PATH=f"{fake}:{os.environ['PATH']}",
                   TEST_SBATCH_ARGS=os.path.join(root, 'test_sbatch_args.txt'))
        r = _pack(['--dir', big, '--slurm'], **env)
        args = open(env['TEST_SBATCH_ARGS']).read()
        check('submitted: exit 0', r.returncode, 0)
        check('log paths absolute', all(l.split('=', 1)[1].startswith('/') for l in
                                        args.splitlines() if l.startswith(('--output', '--error'))), True)
        check('wrapped script absolute', os.path.join(root, 'scripts', 'package_simplicity_data.sh')
              in args, True)
        r = _pack(['--dir', big, '--slurm'], TEST_SBATCH_RC='1', **env)
        check('sbatch failing: exit nonzero', r.returncode != 0, True)
    finally:
        os.chdir(cwd)
        shutil.rmtree(root, ignore_errors=True)


# ===========================================================================
if __name__ == '__main__':
    test_export_dirs()
    test_artifacts_archive()
    test_compress_command()
    test_packer_end_to_end()
    test_packer_checks()
    print('\n' + '=' * 70)
    if failures:
        print(f'{len(failures)} FAILED')
        for f in failures:
            print(f'  - {f}')
        sys.exit(1)
    print('all checks passed')
