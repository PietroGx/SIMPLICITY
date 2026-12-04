#!/usr/bin/env python3
"""simplicity/tuning/ih_clock_store.py (v2.6.24): the intra-host clock written
by each simulation task as ih_clock_points.npz, and the readers' loader.

Real cal_1-style seeds (build_cal1_settings, population and window shrunk),
each run through simplicity.runners.unit_run.run_seeded_simulation in a forked
child that records the task's peak RSS and time before and after the store is
written. Then, per seed:
  identity   the stored DataFrame equals a fresh extract_ih_regression_data
             (assert_frame_equal, dtypes and index); nsr_range_finder.
             measure_stage1 and long_nsr_calibration_plot._seed_osr_row give
             the same OSR (==) with and without the file
  staleness  interval, code hash, reference, an input file's size, a corrupt
             or missing file -> recomputed; a raising extraction writes nothing
  timing     reading all seeds stored vs recomputed
  fit        the weighted through-origin slope over runs equals v2.6.23's
             lstsq over every repeated row (local seeds and 200 synthetic
             cases); weighted median and max equal pandas'
  pools      long_nsr_calibration_plot.seed_task_mapper leaves no worker or
             thread behind across repeated pools

Optional --timing-dirs D [D ...]: seeded output dirs whose three input files
are copied to scratch, to time recompute vs write vs stored reads and the
store's peak RSS on real seeds (the originals are only read).

Local limits: run under
  systemd-run --user --scope -q -p MemoryMax=2G -p MemorySwapMax=0 \
      <python> tests/test_ih_clock_store.py
"""
import argparse
import multiprocessing as mp
import os
import resource
import shutil
import sys
import tempfile
import time

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path[:0] = [ROOT, os.path.join(ROOT, 'scripts', 'experiments_pipeline')]

import numpy as np
import pandas as pd

import experiment_settings as es
es.activate(os.path.join(ROOT, 'scripts', 'experiments_settings', 'Test_R_switch.json'))

import simplicity.dir_manager as dm
import simplicity.jobs as jobs
import simplicity.settings_manager as sm
import simplicity.tuning.evolutionary_rate as er
import simplicity.tuning.ih_clock_store as ics
import simplicity.runners.unit_run as unit_run
import impact_long_shedders_config as cfg
import nsr_range_finder as rf
import long_nsr_calibration_plot as lp

EXP = 'test_ih_clock_store_#1'
RESULTS = []


def check(name, ok, detail=''):
    RESULTS.append(bool(ok))
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f' -- {detail}' if detail else ''))


def settings():
    varying, fixed, _ = cfg.build_cal1_settings(1, {'min': 2e-4, 'max': 5e-3, 'steps': 3})()
    g = dict(varying['_scenario_groups'][0], final_time=365)
    short = dict(g, name=cfg.calib_long_group('test_short'),
                 nucleotide_substitution_rate_long=[1e-3], final_time=40)
    fixed = dict(fixed, population_size=300, infected_individuals_at_start=10, final_time=365)
    return {'_scenario_groups': [g, short]}, fixed, 1


def run_child(group, index, q):
    rss = lambda: resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024
    real, rec = ics.write, {}

    def timed(ssod):
        rec['rss_sim'], t = rss(), time.time()
        rec['n'] = real(ssod)
        rec['t_write'], rec['rss_all'] = time.time() - t, rss()
    ics.write = timed
    t0 = time.time()
    unit_run.run_seeded_simulation(EXP, group, index)
    rec['t_task'] = time.time() - t0
    q.put(rec)


def ssods():
    return [s for g in dm.get_groups(EXP) for sod in dm.get_simulation_output_dirs(EXP, group=g)
            for s in dm.get_seeded_simulation_output_dirs(sod)]


def osr_both(ssod):
    """measure_stage1's OSR and _seed_osr_row's (OSR, n_points, muts_median, muts_max)."""
    a = rf.measure_stage1(ssod, 0, 0)[0]
    kind, row = lp._seed_osr_row((ssod, 'g', 1e-3, 'sim', 0, 0))
    return a, (tuple(row[k] for k in ('observed_substitution_rate', 'n_points', 'muts_median',
                                      'muts_max')) if kind == 'row' else None)


def old_path(df):
    """v2.6.23's cal_1 row: tempest_regression (lstsq) over every repeated row."""
    L = len(ics.dis.reference)
    return (float(er.tempest_regression(df).coef_[0]), len(df),
            float(df['Distance_from_root'].median()) * L, float(df['Distance_from_root'].max()) * L)


def close(a, b, rtol=1e-12):
    return abs(a - b) <= rtol * max(abs(a), abs(b), 1e-300)


def synthetic():
    rng = np.random.default_rng(7)
    for case in range(200):
        k = int(rng.integers(1, 40))
        x = np.round(rng.integers(0, 60, k) * 10 / 365.25, 12)
        y = rng.integers(0, 30, k) / 4967
        w = rng.integers(1, 2000, k)
        if case % 10 == 0:
            x[:] = 0.0
        df = pd.DataFrame({'Sequencing_time': np.repeat(x, w), 'Distance_from_root': np.repeat(y, w)})
        ref, med = float(er.tempest_regression(df).coef_[0]), float(df['Distance_from_root'].median())
        rx, ry, rn = ics._encode(df)
        ok = (close(ics.slope(x, y, w), ref) and close(ics.slope(rx, ry, rn), ref)
              and ics.weighted_median(y, w) == med and ics.weighted_median(ry, rn) == med
              and ics._decode(rx, ry, rn).equals(df))
        if not ok:
            check(f'synthetic case {case}', False, f'{ics.slope(x, y, w)} vs {ref}, '
                  f'{ics.weighted_median(y, w)} vs {med}')
            return
    check('synthetic: weighted slope == lstsq over repeated rows (rtol 1e-12), weighted '
          'median == pandas median, runs decode to the same frame (200 cases, 20 all-x=0)', True)


def _lstsq_task(i):
    a = np.random.default_rng(i).random((400, 50))
    return float(np.linalg.lstsq(a, a[:, 0], rcond=None)[0][0])


def counts():
    with open('/proc/self/status') as fh:
        th = int(next(l for l in fh if l.startswith('Threads:')).split()[1])
    return th, len(mp.active_children())


def pool_bound():
    base = counts()
    seen = []
    for _ in range(6):
        with lp.seed_task_mapper(4, 12) as mapper:
            list(mapper(_lstsq_task, range(12)))
        seen.append(counts())
    print(f'  threads/children before {base}, after each of 6 pools {seen}')
    check('seed_task_mapper: no thread or worker left after 6 pools', all(c == base for c in seen))


def write_child(ssod, q):
    base = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024
    t = time.time()
    ics.write(ssod)
    q.put((time.time() - t, base, resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024))


def timed_reads(dirs):
    t = time.time()
    tally = {}
    for s in dirs:
        ics.ih_regression_data(s, tally)
    return time.time() - t, tally


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--timing-dirs', nargs='+', default=None)
    a = ap.parse_args()
    root = tempfile.mkdtemp(prefix='test_ih_clock_store_')
    dm.set_data_dir(root)
    sm._data_dir = root
    cfg.set_calibration_output_env()
    try:
        dm.create_directories(EXP)
        v, f, n = settings()
        sm.write_experiment_settings(EXP, sm.generate_experiment_settings(v, f), n)
        sm.read_settings_and_write_simulation_parameters(EXP)
        jobs.write_repeats(EXP)
        ctx = mp.get_context('fork')
        for group, record in jobs.all_repeats(EXP):
            q = ctx.Queue()
            p = ctx.Process(target=run_child, args=(group, record['index'], q))
            p.start()
            rec = q.get()
            p.join()
            print(f"  task {group}#{record['index']}: {rec['t_task']:.1f} s, store "
                  f"{rec['t_write']:.2f} s ({rec['n']} points), peak RSS "
                  f"{rec['rss_sim']:.0f} MB before store, {rec['rss_all']:.0f} MB after")
            check(f"store adds no peak RSS above 5% ({group}#{record['index']})",
                  rec['rss_all'] <= 1.05 * rec['rss_sim'])

        dirs = ssods()
        npts = []
        for s in dirs:
            name = os.path.relpath(s, root)
            check(f'file written: {name}', os.path.isfile(os.path.join(s, ics.FILENAME)))
            fresh = er.extract_ih_regression_data(s)
            stored = ics.load(s)
            npts.append(len(fresh))
            try:
                pd.testing.assert_frame_equal(stored, fresh, check_exact=True)
                same = stored.equals(fresh) and list(stored.dtypes) == list(fresh.dtypes)
            except Exception as exc:
                same = False
                print('   ', exc)
            check(f'stored == fresh ({len(fresh)} points)', same)
            with_f = osr_both(s)
            os.rename(os.path.join(s, ics.FILENAME), os.path.join(s, 'test_moved.npz'))
            without = osr_both(s)
            os.rename(os.path.join(s, 'test_moved.npz'), os.path.join(s, ics.FILENAME))
            check(f'cal_1 row identical with/without file {with_f}', with_f == without,
                  f'{with_f} vs {without}')
            if len(fresh):
                o, r = old_path(fresh), with_f[1]
                check('  weighted path == v2.6.23 path (OSR rtol 1e-12; n, median, max exact)',
                      close(r[0], o[0]) and close(with_f[0], o[0]) and r[1:] == o[1:], f'{r} vs {o}')
        check('a seed with few points (< 200) among the cases', min(npts) < 200, str(npts))
        check('a seed with many points among the cases', max(npts) > 1000, str(npts))

        s = max(dirs, key=lambda d: len(er.extract_ih_regression_data(d)))
        path = os.path.join(s, ics.FILENAME)
        backup = open(path, 'rb').read()

        def stale(label, mutate, restore):
            mutate()
            tally = {}
            df = ics.ih_regression_data(s, tally)
            check(f'stale {label} -> recomputed', ics.load(s) is None and tally == {'computed': 1}
                  and df.equals(er.extract_ih_regression_data(s)))
            restore()
            check(f'  restored {label} -> stored', ics.load(s) is not None)

        iv = er.IH_SAMPLING_INTERVAL_DAYS
        stale('interval', lambda: setattr(er, 'IH_SAMPLING_INTERVAL_DAYS', 7.0),
              lambda: setattr(er, 'IH_SAMPLING_INTERVAL_DAYS', iv))
        ch = ics.code_hash
        stale('code hash', lambda: setattr(ics, 'code_hash', lambda: 'test0000hash'),
              lambda: setattr(ics, 'code_hash', ch))
        ref = ics.dis.reference
        stale('reference', lambda: setattr(ics.dis, 'reference', ref[:-1] + ('A' if ref[-1] != 'A' else 'C')),
              lambda: setattr(ics.dis, 'reference', ref))
        orig = er.extract_ih_regression_data
        stale('extraction code (monkeypatched)', lambda: setattr(er, 'extract_ih_regression_data',
                                                                 lambda ssod: orig(ssod)),
              lambda: setattr(er, 'extract_ih_regression_data', orig))
        ft = os.path.join(s, 'final_time.csv')
        ft_bytes = open(ft, 'rb').read()
        stale('input size (final_time.csv)', lambda: open(ft, 'ab').write(b'\n'),
              lambda: open(ft, 'wb').write(ft_bytes))
        stale('corrupt file', lambda: open(path, 'wb').write(backup[:len(backup) // 2]),
              lambda: open(path, 'wb').write(backup))
        stale('missing file', lambda: os.remove(path), lambda: open(path, 'wb').write(backup))

        def boom(ssod):
            raise RuntimeError('test failure')
        er.extract_ih_regression_data = boom
        os.remove(path)
        r = ics.write(s)
        er.extract_ih_regression_data = orig
        check('raising extraction -> write returns None, no file, no .partial',
              r is None and not os.path.exists(path) and not os.path.exists(path + '.partial'))
        open(path, 'wb').write(backup)

        synthetic()
        pool_bound()

        t_s, ta = timed_reads(dirs)
        moved = [os.path.join(d, ics.FILENAME) for d in dirs]
        for m in moved:
            os.rename(m, m + '.test_off')
        t_c, tb = timed_reads(dirs)
        for m in moved:
            os.rename(m + '.test_off', m)
        print(f'  read {len(dirs)} seeds: {t_s:.2f} s stored {ta}, {t_c:.2f} s recomputed {tb}')
        check('tallies', ta == {'stored': len(dirs)} and tb == {'computed': len(dirs)})

        if a.timing_dirs:
            src = a.timing_dirs
            cp = []
            for i, d in enumerate(src):
                dst = os.path.join(root, 'test_timing', f'seed_{i:04d}')
                os.makedirs(dst)
                for fn in ics.INPUTS:
                    if os.path.isfile(os.path.join(d, fn)):
                        shutil.copy2(os.path.join(d, fn), dst)
                cp.append(dst)
            t_c, _ = timed_reads(cp)
            ctx, t_w, peak = mp.get_context('fork'), 0.0, []
            for d in cp:
                q = ctx.Queue()
                p = ctx.Process(target=write_child, args=(d, q))
                p.start()
                dt, base, top = q.get()
                p.join()
                t_w += dt
                peak.append((top - base, top, os.path.getsize(os.path.join(d, 'individuals_data.csv')) / 2**20))
            for extra, top, mb_in in peak:
                print(f'    write: +{extra:.0f} MB over the parent (peak {top:.0f} MB), '
                      f'individuals_data.csv {mb_in:.1f} MB')
            t_s, ta = timed_reads(cp)
            same = all(ics.load(d).equals(er.extract_ih_regression_data(d)) for d in cp)
            big = max(cp, key=lambda d: os.path.getsize(os.path.join(d, 'individuals_data.csv')))
            df = er.extract_ih_regression_data(big)
            t = time.time()
            o = old_path(df)
            t_old = time.time() - t
            t = time.time()
            x, y, n = ics.ih_clock_runs(big)
            r = (ics.slope(x, y, n), int(n.sum()), ics.weighted_median(y, n) * len(ics.dis.reference),
                 float(y.max()) * len(ics.dis.reference))
            t_new = time.time() - t
            print(f'  fit on the biggest copied seed ({len(df)} rows, {len(n)} runs): '
                  f'lstsq over rows {t_old * 1000:.1f} ms, weighted over stored runs {t_new * 1000:.1f} ms')
            check('  biggest seed: weighted == lstsq', close(r[0], o[0]) and r[1:] == o[1:], f'{r} vs {o}')
            mb = sum(os.path.getsize(os.path.join(d, fn)) for d in cp for fn in ics.INPUTS
                     if os.path.isfile(os.path.join(d, fn))) / 2**20
            kb = sum(os.path.getsize(os.path.join(d, ics.FILENAME)) for d in cp) / 2**10
            print(f'  timing on {len(cp)} copied seeds ({mb:.0f} MB of inputs): '
                  f'recompute {t_c:.1f} s, write {t_w:.1f} s, stored {t_s:.2f} s '
                  f'({kb:.0f} KB of {ics.FILENAME})')
            check('copied seeds: stored == fresh and all served', same and ta == {'stored': len(cp)})
    finally:
        shutil.rmtree(root, ignore_errors=True)
    print(f'\n{sum(RESULTS)}/{len(RESULTS)} passed')
    sys.exit(0 if all(RESULTS) else 1)


if __name__ == '__main__':
    main()
