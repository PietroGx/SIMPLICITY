"""explore._cross counts hosts: hidden time ends the first day at least N
infected hosts carry the clade and keep doing so for 7 days (or to the
record's end); explore._hosts_of counts each host once, from every host's
lineage record. A blip does not end hidden time; a host carrying two of the
clade's lineages, or lineages of other clades too, counts 1; and the two
callers (the Sweep tab's /api/explore and Figure 5's /api/explore_panel) pass
_hosts_of's counts.

    python -I figures_data_processing/test_raw_cross.py
"""
import inspect, os, re, sys

import numpy as np
import pandas as pd

sys.path[:0] = [os.path.dirname(os.path.abspath(__file__)), os.path.dirname(os.path.dirname(os.path.abspath(__file__)))]
import explore
import views

ok = fail = 0


def check(cond, what):
    global ok, fail
    ok, fail = ok + bool(cond), fail + (not cond)
    print(f"  {'ok  ' if cond else 'FAIL'} {what}")


def main():
    t = np.arange(0.0, 200.0)
    N = 5
    X = lambda n, tem, nmin=N: explore._cross(n, t, tem, nmin)
    n = np.zeros(200); n[100:] = 6
    check(X(n, 10) == 100.0, "step to 6 hosts: crossing on the step day")
    nb = n.copy(); nb[50:52] = 6
    check(X(nb, 10) == 100.0, "a 2-day blip at day 50 does not end hidden time")
    nb[50:57] = 6
    check(X(nb, 10) == 50.0, "a 7-day run at day 50 does")
    nb[50:56] = 6; nb[56] = 4
    check(X(nb, 10) == 100.0, "a 6-day run does not")
    check(X(n, 120) == 120.0, "already N hosts at the anchor: the anchor day")
    check(X(np.full(200, 4.0), 10) is None, "never N hosts: None")
    ne = np.zeros(200); ne[196:] = 5
    check(X(ne, 10) == 196.0, "exactly N for the record's last 4 days: counts (censored)")
    check(X(n, None) is None, "no anchor: None")
    check(X(n, 10, 7) is None, "6 hosts are not 7")

    # _hosts_of: host 0 carries a1 and a2 (clade A) overlapping, then b1 (clade B);
    # host 1 carries a1 from day 20 and is still infected at the end
    ind = pd.DataFrame({"IH_lineages_trajectory": [
        {"a1": {"ih_birth": 0.0, "ih_death": 30.0}, "a2": {"ih_birth": 10.0, "ih_death": 50.0},
         "b1": {"ih_birth": 40.0, "ih_death": 60.0}},
        {"a1": {"ih_birth": 20.0, "ih_death": None}}, None]})
    H = explore._hosts_of(ind, {"A": ["a1", "a2"], "B": ["b1"]}, ["A", "B"], t)
    check(H["A"][15] == 1, f"two of a clade's lineages in one host count once: {H['A'][15]}")
    check(H["A"][25] == 2 and H["A"][45] == 2, f"a host shared with clade B still counts 1 in A: {H['A'][25]}, {H['A'][45]}")
    check(H["B"][45] == 1 and H["B"][60] == 0, "a lineage is present over [birth, death)")
    check(H["A"][50] == 1 and H["A"][199] == 1, "no death: present to the end")
    p = [0, [int(v) for v in H["A"]]]
    check(np.array_equal(explore._hosts_arr([0, 0, 0, 0, False, p], 200), H["A"]), "packing round-trips")

    src = inspect.getsource(explore) + inspect.getsource(views)      # explore_panel's entry; views.explore
    calls = re.findall(r"= (?:dt\.)?_cross\(([^,]+), t, tem", src)
    check(len(calls) == 2 and set(calls) == {'c["n"][j0:]', "n_all[j0:]"},
          f"both callers pass _hosts_of's counts: {calls}")
    print(f"\n{ok} passed, {fail} failed")
    return 1 if fail else 0


if __name__ == "__main__":
    sys.exit(main())
