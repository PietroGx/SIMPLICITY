#!/usr/bin/env python3
"""evolutionary_rate.extract_ih_regression_data (fixed-time intra-host clock,
v2.6.18) on a synthetic seeded output dir whose points are known exactly.

Cases: founder present until its ih_death; a lineage born exactly on a
sampling day (present) and one dying exactly on one (absent); a host still
infected at the end (ih_death None, end = final_time.csv); a host infected
under 10 days (day 0 only); a standard individual and a long shedder with no
inherited genome (skipped). Each with and without the 'copies' history: with
it every slot is a point (duplicates repeat, same-time entries: last wins);
without it the estimator falls back to one point per distinct lineage and
says so. Also weight="distinct", interval_days, ih_points_by_host, and the
old extract_ih_birth_points.

Run from the repo root:
    python tests/test_ih_fixed_time_points.py
"""
import os
import shutil
import sys
import tempfile
import contextlib
import io

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), os.pardir))
import simplicity.phenotype.distance as dis
import simplicity.tuning.evolutionary_rate as er

L = len(dis.reference)
Y = 365.25
RESULTS = []


def check(name, ok, detail=""):
    RESULTS.append(ok)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}" + (f" -- {detail}" if detail and not ok else ""))


def alt(pos):
    return next(b for b in "ACGT" if b != dis.reference[pos])


G = {"wt": {}, "wt.0": {10: alt(10)}, "wt.1": {11: alt(11)},
     "wt.0.0": {10: alt(10), 20: alt(20)}, "wt.0.1": {10: alt(10), 30: alt(30)},
     "wt.2": {40: alt(40)}}


def host(t_inf, t_end, inherited, traj, slots, kind="long_shedder"):
    return dict(t_infection=t_inf, t_not_infected=t_end, type=kind,
                inherited_lineage=inherited, new_infections=[], IH_lineages=slots,
                IH_lineages_fitness_score=[0.1] * len(slots), IH_lineages_trajectory=traj)


COPIES = {0: {"wt": [(5.0, 3), (12.0, 2), (22.0, 0)],
              "wt.0": [(12.0, 1), (22.0, 3), (25.0, 2), (40.0, 0)],
              "wt.0.0": [(25.0, 1), (40.0, 0)],
              "wt.1": [(13.0, 1), (15.0, 0)]},
          1: {"wt.0": [(100.0, 2), (118.0, 1)], "wt.0.1": [(118.0, 1)]},
          2: {"wt": [(50.0, 2), (50.0, 1), (51.0, 1), (57.0, 0)], "wt.2": [(51.0, 1), (57.0, 0)]},
          3: {"wt": [(0.0, 1), (60.0, 0)]},
          4: {"wt.9": [(0.0, 1), (60.0, 0)]}}

HOSTS = [
    # 0: t 5..40 -> days 0,10,20,30 (t 5,15,25,35)
    host(5.0, 40.0, "wt", {"wt": {"ih_birth": 5.0, "ih_death": 22.0},
                           "wt.0": {"ih_birth": 12.0, "ih_death": 40.0},
                           "wt.0.0": {"ih_birth": 25.0, "ih_death": 40.0},
                           "wt.1": {"ih_birth": 13.0, "ih_death": 15.0}},
         ["wt.0", "wt.0.0", "wt.0.0"]),
    # 1: still infected, final_time 135 -> days 0,10,20,30 (t 100..130)
    host(100.0, None, "wt.0", {"wt.0": {"ih_birth": 100.0, "ih_death": None},
                               "wt.0.1": {"ih_birth": 118.0, "ih_death": None}},
         ["wt.0", "wt.0", "wt.0.1"]),
    # 2: 7 days infected -> day 0 only
    host(50.0, 57.0, "wt", {"wt": {"ih_birth": 50.0, "ih_death": 57.0},
                            "wt.2": {"ih_birth": 51.0, "ih_death": 57.0}}, ["wt", "wt.2"]),
    # 3: standard individual -> ignored
    host(0.0, 60.0, "wt", {"wt": {"ih_birth": 0.0, "ih_death": 60.0}}, ["wt"], kind="standard"),
    # 4: inherited lineage missing from phylogenetic_data -> skipped
    host(0.0, 60.0, "wt.9", {"wt.9": {"ih_birth": 0.0, "ih_death": 60.0}}, ["wt.9"]),
]

EXPECTED_COPIES = {0: [(0, 0)] * 3 + [(10, 0)] * 2 + [(10, 1), (20, 1), (20, 1), (20, 2),
                         (30, 1), (30, 1), (30, 2)],
                   1: [(0, 0), (0, 0), (10, 0), (10, 0), (20, 0), (20, 1), (30, 0), (30, 1)],
                   2: [(0, 0)]}

EXPECTED = {0: [(0, 0), (10, 0), (10, 1), (20, 1), (20, 2), (30, 1), (30, 2)],
            1: [(0, 0), (10, 0), (20, 0), (30, 0), (20, 1), (30, 1)],
            2: [(0, 0)]}


def as_set(points):
    return sorted((round(x * Y, 6), round(y * L, 6)) for x, y in points)


def expected(hosts=EXPECTED):
    return sorted((float(d), float(n)) for h in hosts for d, n in hosts[h])


def write_ssod(root, copies=False):
    ssod = os.path.join(root, f"test_ih_fixed_time_points_seed_{2 if copies else 1}")
    os.makedirs(ssod)
    hosts = [dict(h) for h in HOSTS]
    if copies:
        for i, h in enumerate(hosts):
            h["IH_lineages_trajectory"] = {k: dict(v, copies=COPIES[i][k])
                                           for k, v in h["IH_lineages_trajectory"].items()}
    pd.DataFrame(hosts).to_csv(os.path.join(ssod, "individuals_data.csv"))
    pd.DataFrame({"Lineage_name": list(G), "Genome": [str(g) for g in G.values()]}
                 ).to_csv(os.path.join(ssod, "phylogenetic_data.csv"))
    with open(os.path.join(ssod, "final_time.csv"), "w") as fh:
        fh.write("135.0\n")
    return ssod


def main():
    root = tempfile.mkdtemp(prefix="test_ih_fixed_time_points_")
    try:
        ssod = write_ssod(root)
        buf = io.StringIO()
        with contextlib.redirect_stdout(buf):
            df = er.extract_ih_regression_data(ssod)
        check("no 'copies' history: falls back to distinct lineages and says so",
              "no 'copies' history" in buf.getvalue(), buf.getvalue())
        check("columns are exactly Sequencing_time, Distance_from_root",
              list(df.columns) == ["Sequencing_time", "Distance_from_root"], list(df.columns))
        got = as_set(df.to_numpy())
        check("points match the hand-derived set", got == expected(), f"{got} != {expected()}")
        check("no point after a host's end (host 2 has day 0 only)",
              (df["Sequencing_time"] * Y).max() < 35.0 + 1e-9)

        by_host = dict(er.ih_points_by_host(ssod, weight="distinct"))
        check("ih_points_by_host: hosts 0, 1, 2 only", sorted(by_host) == [0, 1, 2], sorted(by_host))
        for h in EXPECTED:
            check(f"ih_points_by_host host {h}",
                  as_set(by_host.get(h, [])) == expected({h: EXPECTED[h]}))
        check("ih_points_by_host concatenates to extract_ih_regression_data",
              np.array_equal(np.concatenate(list(by_host.values())), df.to_numpy()))

        x, y = df["Sequencing_time"].to_numpy(), df["Distance_from_root"].to_numpy()
        slope = float(er.tempest_regression(df).coef_[0])
        check("through-origin slope = sum(xy)/sum(x^2)",
              np.isclose(slope, (x * y).sum() / (x * x).sum()))

        ssod_c = write_ssod(root, copies=True)
        buf = io.StringIO()
        with contextlib.redirect_stdout(buf):
            dfc = er.extract_ih_regression_data(ssod_c)
        check("with 'copies': no fallback message", buf.getvalue() == "", buf.getvalue())
        got_c = as_set(dfc.to_numpy())
        check("with 'copies': one point per slot", got_c == expected(EXPECTED_COPIES),
              f"{got_c} != {expected(EXPECTED_COPIES)}")
        byc = dict(er.ih_points_by_host(ssod_c))
        for h in EXPECTED_COPIES:
            check(f"with 'copies': host {h}",
                  as_set(byc.get(h, [])) == expected({h: EXPECTED_COPIES[h]}))
        check("with 'copies', weight='distinct' = the distinct-lineage points",
              as_set(er.extract_ih_regression_data(ssod_c, weight="distinct").to_numpy()) == expected())
        try:
            er.extract_ih_regression_data(ssod_c, weight="slots")
            check("unknown weight raises", False)
        except ValueError:
            check("unknown weight raises", True)

        df5 = er.extract_ih_regression_data(ssod, interval_days=5.0, weight="distinct")
        d5 = sorted({round(v * Y, 6) for v in df5["Sequencing_time"]})
        check("interval_days=5 samples every 5 days", d5 == [0, 5, 10, 15, 20, 25, 30],
              d5)

        os.remove(os.path.join(ssod, "final_time.csv"))
        with contextlib.redirect_stdout(io.StringIO()):
            dfn = er.extract_ih_regression_data(ssod)
        check("no final_time.csv: the still-infected host is skipped",
              as_set(dfn.to_numpy()) == expected({0: EXPECTED[0], 2: EXPECTED[2]}))

        old = er.extract_ih_birth_points(ssod)
        exp_old = sorted([(0, 0), (7, 1), (20, 2), (8, 1), (0, 0), (18, 1), (0, 0), (1, 1)])
        check("extract_ih_birth_points keeps the pre-v2.6.18 birth points",
              as_set(old.to_numpy()) == sorted((float(a), float(b)) for a, b in exp_old),
              as_set(old.to_numpy()))

        empty = os.path.join(root, "test_ih_fixed_time_points_empty")
        os.makedirs(empty)
        check("missing files -> empty frame with the two columns",
              er.extract_ih_regression_data(empty).empty
              and list(er.extract_ih_regression_data(empty).columns) == list(df.columns))
    finally:
        shutil.rmtree(root)
    print(f"\n{sum(RESULTS)}/{len(RESULTS)} passed")
    sys.exit(0 if all(RESULTS) else 1)


if __name__ == "__main__":
    main()
