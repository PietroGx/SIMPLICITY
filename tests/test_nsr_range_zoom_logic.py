#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# Auto-calibration logic of scripts/experiments_pipeline/nsr_range_finder.py
# (what the pipeline's --auto and tests/test_nsr_range_finder.py both run) on
# synthetic sweep-point tables: no simulation runs. Each case builds the table
# a loop would measure and checks what the finder does next. Run from the repo
# root:
#   python tests/test_nsr_range_zoom_logic.py

import os
import sys

import numpy as np
import pandas as pd

REPO = os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), os.pardir))
sys.path[:0] = [REPO, os.path.join(REPO, 'scripts', 'experiments_pipeline')]
import nsr_range_finder as f

TARGET = 1e-3
WINDOW_D = 365.25          # d == mean OSR, so saturation sits at OSR 0.1
STEPS = 6
FAILS = []


def check(name, cond, detail=""):
    print(f"  {'PASS' if cond else 'FAIL'}  {name}" + (f"  ({detail})" if detail else ""))
    if not cond:
        FAILS.append(name)


def model(nsr, rng=None, noise=0.0):
    """OSR = 2 * NSR, multiplicative noise."""
    osr = 2.0 * np.asarray(nsr)
    if rng is not None and noise:
        osr = osr * np.exp(rng.normal(0, noise, len(osr)))
    return osr


def nodes(nsr, osr, n_ok=10, n_seeds=10):
    nsr = np.asarray(nsr, float)
    n_ok = np.broadcast_to(n_ok, nsr.shape)
    return pd.DataFrame({'nsr': nsr, 'mean_osr': np.where(n_ok > 0, osr, np.nan),
                         'n_ok': n_ok, 'n_seeds': n_seeds,
                         'reasons': [{}] * len(nsr)})


def table(nsr, osr, **kw):
    return f.annotate(nodes(nsr, osr, **kw), WINDOW_D, 0.25)


def run_zoom(start, osr_fn, max_loops=4, low_sims=lambda n: False):
    st = f.zoom_state(start)
    rows = []
    for p in range(1, max_loops + 1):
        if not st['active']:
            break
        grid = np.geomspace(*st['window'], STEPS)
        n_ok = np.array([0 if low_sims(n) else 10 for n in grid])
        rows.append(f.zoom_advance(st, table(grid, osr_fn(grid), n_ok=n_ok),
                                   TARGET, STEPS, WINDOW_D, p))
    return st, rows, f.zoom_finish(st)


def case_monotone_noise():
    print("monotone OSR with noise, wide start")
    rng = np.random.default_rng(1)
    st, rows, fin = run_zoom(f.initial_window((1e-5, 1e-4), 3),
                             lambda n: model(n, rng, 0.05))
    for r in rows:
        w = r['window']
        print(f"    loop {r['loop']} {w[0]:.3g}..{w[1]:.3g} -> {r['action']}")
    widths = [r['window'][1] / r['window'][0] for r in rows]
    check("each loop narrower than the last",
          all(b < a for a, b in zip(widths, widths[1:])), str(widths))
    check("converged", st['status'] == 'converged', st['status'])
    check("stops early (< max loops)", len(rows) < 4, f"{len(rows)} loops")
    truth = TARGET / 2
    check("final range spans exactly one order",
          abs(fin['span'] - 1) < 1e-9, f"{fin['span']:.4f}")
    check("final range contains the true crossing",
          fin['min'] < truth < fin['max'], f"{fin['min']:.3g}..{fin['max']:.3g}")
    b = st['tuning_window']
    c = np.sqrt(fin['min'] * fin['max'])
    check("final range centred on the OSR tuning window",
          np.isclose(c, np.sqrt(b['lo'] * b['hi'])))


def case_saturated_tail():
    print("saturated tail just above the target")
    grid = np.geomspace(1e-4, 1e-1, STEPS)
    osr = np.minimum(model(grid), 1.0)
    df = table(grid, osr)
    sat = df.loc[df['saturated'], 'nsr']
    check("tail flagged saturated", len(sat) >= 1, f"{list(sat)}")
    dec = f.next_window(df, TARGET, (grid[0], grid[-1]), STEPS, WINDOW_D)
    check("OSR tuning window found below saturation", dec['action'] == 'zoom'
          and dec['tuning_window']['hi'] < sat.min())
    check("next window stops short of the lowest saturated OSR point",
          dec['window'][1] < sat.min(), f"{dec['window'][1]:.3g} < {sat.min():.3g}")
    # a saturated OSR point one spacing above the OSR tuning window: the final
    # range clips
    near = np.array([1e-4, 3e-4, 1e-3, 1.5e-3])
    h = table(near, np.array([2e-4, 6e-4, 2e-3, 0.2]))
    fin = f.final_range({'lo': 3e-4, 'hi': 1e-3}, h)
    check("final max clipped to the last usable sweep point below the saturated OSR point",
          fin['max'] == 1e-3 and fin['notes'],
          f"max {fin['max']:.3g}, notes {fin['notes']}")


def case_low_sims_point():
    print("low-sims OSR point next to the OSR tuning window")
    grid = np.array([1e-4, 2e-4, 4e-4, 8e-4, 1.6e-3, 3.2e-3])
    n_ok = np.array([10, 10, 10, 10, 1, 10])          # 1.6e-3 low-sims
    df = table(grid, model(grid), n_ok=n_ok)
    check("low-sims OSR point flagged", bool(df.loc[4, 'low_sims']))
    b, side = f.find_tuning_window(df, TARGET)
    check("OSR tuning window skips the low-sims OSR point",
          side == 'ok' and b['lo'] == 4e-4 and b['hi'] == 8e-4, f"{b}")
    fin = f.final_range(b, df)
    check("final range excludes the low-sims OSR point",
          not (fin['min'] <= 1.6e-3 <= fin['max']),
          f"{fin['min']:.3g}..{fin['max']:.3g}, notes {fin['notes']}")
    check("and still contains the OSR tuning window",
          fin['min'] <= 4e-4 and fin['max'] >= 8e-4)


def case_target_outside():
    print("target above / below every sweep point")
    grid = np.geomspace(1e-7, 1e-6, STEPS)
    dec = f.next_window(table(grid, model(grid)), TARGET, (1e-7, 1e-6), STEPS, WINDOW_D)
    check("all below target -> shift up by the window width",
          dec['action'] == 'shift_up' and np.allclose(dec['window'], (1e-6, 1e-5)),
          f"{dec['action']} {dec['window']}")
    grid = np.geomspace(1e-3, 1e-2, STEPS)
    dec = f.next_window(table(grid, model(grid)), TARGET, (1e-3, 1e-2),
                        STEPS, WINDOW_D)
    check("all above target -> shift down by the window width",
          dec['action'] == 'shift_down' and np.allclose(dec['window'], (1e-4, 1e-3)),
          f"{dec['action']} {dec['window']}")
    st, rows, fin = run_zoom((1e-7, 1e-6), model, max_loops=6)
    check("shifts, then finds an OSR tuning window and converges",
          rows[0]['action'] == 'shift_up' and st['status'] == 'converged',
          " -> ".join(r['action'] for r in rows))
    check("a shift loop is never counted as confirmation",
          all(r['action'] != 'converged' for r in rows[:2]))


def case_shift_anchor():
    print("shift anchored on the extreme usable sweep point")
    grid = np.geomspace(1e-3, 1e-2, STEPS)
    n_ok = np.array([0, 0, 10, 10, 10, 10])
    dec = f.next_window(table(grid, model(grid), n_ok=n_ok), TARGET,
                        (1e-3, 1e-2), STEPS, WINDOW_D)
    check("low-sims OSR points at the bottom are re-probed, not skipped",
          dec['action'] == 'shift_down' and np.isclose(dec['window'][1], grid[2])
          and dec['window'][0] < grid[0], f"{dec['window']}")
    df = table([1e-6, 1e-5, 1e-4], [-1e-5, 0.0, 2e-3])
    b, side = f.find_tuning_window(df, TARGET)
    check("a non-positive OSR counts as below target",
          side == 'ok' and b['lo'] == 1e-5 and b['hi'] == 1e-4, f"{b}")


def case_gap_below_saturation():
    print("usable sweep points below target, saturated OSR points above")
    grid = np.geomspace(1e-5, 1e-1, STEPS)
    osr = np.where(grid < 1e-3, model(grid) / 10, 0.5)   # jumps past target
    df = table(grid, osr)
    dec = f.next_window(df, TARGET, (grid[0], grid[-1]), STEPS, WINDOW_D)
    top = df.loc[df['usable'], 'nsr'].max()
    sat = df.loc[df['saturated'], 'nsr'].min()
    check("zooms into the gap instead of shifting",
          dec['action'] == 'zoom' and top < dec['window'][0] < dec['window'][1] < sat,
          f"{dec['action']} {dec['window']}")


def case_all_unusable():
    print("every sweep point a low-sims or saturated OSR point")
    grid = np.geomspace(1e-4, 1e-2, STEPS)
    df = table(grid, model(grid), n_ok=0)
    dec = f.next_window(df, TARGET, (1e-4, 1e-2), STEPS, WINDOW_D)
    check("all low-sims -> stop", dec['action'] == 'stop', dec['reason'])
    st, rows, fin = run_zoom((1e-4, 1e-2), model, low_sims=lambda n: True)
    check("group stops after one loop, no recommendation",
          len(rows) == 1 and fin is None and st['status'].startswith('stopped'),
          st['status'])
    dec = f.next_window(table(grid, model(grid)), 0.2, (1e-4, 1e-2), STEPS, WINDOW_D)
    check("target that itself saturates -> stop", dec['action'] == 'stop',
          dec['reason'])


def case_max_loops():
    print("max loops before confirmation")
    st, rows, fin = run_zoom((1e-7, 1e-6), model, max_loops=1)
    check("unconfirmed status, no recommendation without an OSR tuning window",
          'NOT confirmed' in st['status'] and fin is None, st['status'])
    st, rows, fin = run_zoom(f.initial_window((1e-4, 1e-3), 3), model, max_loops=1)
    check("one loop with an OSR tuning window: recommendation, flagged unconfirmed",
          fin is not None and 'NOT confirmed' in st['status'])


def case_confirmed():
    print("confirmation rule")
    check("overlapping, < 1 order", f.confirmed({'lo': 2, 'hi': 4}, {'lo': 3, 'hi': 9}))
    check("disjoint", not f.confirmed({'lo': 2, 'hi': 4}, {'lo': 5, 'hi': 9}))
    check("wider than one order", not f.confirmed({'lo': 1, 'hi': 11}, {'lo': 2, 'hi': 3}))
    check("no previous loop", not f.confirmed({'lo': 2, 'hi': 4}, None))


def case_groups_independent():
    print("groups loop on their own ranges and stop on their own")
    truth = {'near': 3e-4, 'far': 3e-6}            # crossing NSR = TARGET / slope
    slope = {k: TARGET / v for k, v in truth.items()}
    starts = {'near': f.initial_window((1e-4, 1e-3), 3), 'far': f.initial_window((1e-4, 1e-3), 3)}
    seen = []

    def dispatch(p, windows):
        seen.append((p, dict(windows)))
        return 'test_zoom_logic', {l: l for l in windows}

    def collect(experiment, stage, groups, min_seq, min_len):
        pts, att = [], []
        for l in groups:
            for n in np.geomspace(*seen[-1][1][l], STEPS):
                att.append({'group': l, 'nsr': n, 'n_seeds': 10, 'reasons': {}, 'gated_osr': []})
                pts += [{'group': l, 'nsr': n, 'observed_substitution_rate': slope[l] * n}] * 10
        return pd.DataFrame(pts), pd.DataFrame(att)

    real = f.collect_points
    f.collect_points = collect
    try:
        res = f.run_loops(1, starts, {'near': WINDOW_D, 'far': WINDOW_D}, TARGET, dispatch,
                          STEPS, 5, 30, 100, model='lin')
    finally:
        f.collect_points = real
    check("each loop is given only the groups still looping",
          all(set(w) == {l for l in starts if any(r['group'] == l and r['loop'] == p
                                                 for r in res['rows'])}
              for p, w in seen), str([(p, sorted(w)) for p, w in seen]))
    check("loop 1: both groups start from their own range", set(seen[0][1]) == {'near', 'far'})
    for l in starts:
        fin = res['finals'].get(l)
        check(f"{l}: converged", res['state'][l]['status'] == 'converged',
              res['state'][l]['status'])
        check(f"{l}: final range contains its own crossing",
              fin is not None and fin['min'] < truth[l] < fin['max'],
              f"{fin and (round(fin['min'], 9), round(fin['max'], 9))}")
    loops = {l: max(r['loop'] for r in res['rows'] if r['group'] == l) for l in starts}
    check("the far group needs more loops than the near one", loops['far'] > loops['near'],
          str(loops))
    rec = f.recommended(res['finals'], {'near': 10, 'far': 7})
    check("each recommended range keeps its own steps",
          (rec['near']['steps'], rec['far']['steps']) == (10, 7))


if __name__ == "__main__":
    for case in (case_monotone_noise, case_saturated_tail, case_low_sims_point,
                 case_target_outside, case_shift_anchor, case_gap_below_saturation,
                 case_all_unusable, case_max_loops, case_confirmed, case_groups_independent):
        case()
    print(f"\n{'FAILED: ' + ', '.join(FAILS) if FAILS else 'all passed'}")
    sys.exit(1 if FAILS else 0)
