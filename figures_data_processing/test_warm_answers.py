"""warm_explore warms the answers the pages ask for at their defaults, under the
pages' own memo keys: outbreaks.outbreaks with no scenario, each scenario and
each run, and clades.run_clades for each run at the operating point. Every
compute function is stubbed; a throwaway store, never Data/.

    python -I figures_data_processing/test_warm_answers.py
"""
import contextlib, io, json, os, stat, sys, tempfile

sys.path[:0] = [os.path.dirname(os.path.abspath(__file__)), os.path.dirname(os.path.dirname(os.path.abspath(__file__)))]
import compute, panels, explore, outbreaks, clades, procpool, warm_explore, _scenarios   # noqa: E401
from experiment import Experiment                                  # noqa: E402

ok = fail = 0
NRUNS = 50
# the page's default /api/outbreaks query (seeds not sent: 50)
PAGE = dict(k="7", mt="0.01", burnin="1", mf="0", kernel="box", space="lin", win="15", prom="0.1",
            promref="peak", prom_abs="0", sep="0", nmin="5", width="0", cens="1", start="trough",
            trough="0.0001", frac="0.1", lo="0.1", anchor="emergence", gate="start", dip="low",
            brkF="0.05", brkH="60", sdPick="first")


def check(cond, what):
    global ok, fail
    ok, fail = ok + bool(cond), fail + (not cond)
    print(f"  {'ok  ' if cond else 'FAIL'} {what}")


def okey(q):
    """The parts outbreaks() hands the door for `q`; with the explore_panel record's content, its key."""
    return json.dumps([outbreaks._rules(outbreaks.read_rules(q))], sort_keys=True, default=str)


def made_up_panel(n=NRUNS):
    return {s: dict(runs=[dict(seed=f"seed_{i:04d}", phi=10, end=300, clades=[]) for i in range(n)])
            for s in panels.SCEN_ORDER}


def fixture(d, n=3):
    """runs/index.json and one file per run, n runs a scenario."""
    os.makedirs(os.path.join(d, panels.RUNS_DIR))
    seeds = []
    for s in panels.SCEN_ORDER:
        for i in range(n):
            name = f"test_seed_{i:04d}"
            seeds.append(dict(scenario=s, seed=name, phi=10, end=300))
            with open(os.path.join(d, panels.RUNS_DIR, f"{s}__{name}.json"), "w") as fh:
                json.dump({"test": [s, i]}, fh)
    with open(os.path.join(d, panels.RUNS_DIR, "index.json"), "w") as fh:
        json.dump(dict(seeds=seeds), fh)


@contextlib.contextmanager
def stubbed(mod, **kw):
    real = {k: getattr(mod, k) for k in kw}
    for k, v in kw.items():
        setattr(mod, k, v)
    try:
        yield
    finally:
        for k, v in real.items():
            setattr(mod, k, v)


def outbreak_keys():
    print("outbreaks keys:")
    base = dict(warm_explore.FIG5_Q, k="7", mt="0.01")
    qs = warm_explore.outbreak_queries(base, made_up_panel(), 50)
    page = [PAGE] + [dict(PAGE, scenario=s) for s in panels.SCEN_ORDER] + \
           [dict(PAGE, scenario=s, seed=str(i)) for s in panels.SCEN_ORDER for i in range(NRUNS)]
    check(len(qs) == len(page) == 1 + 5 + 5 * NRUNS, f"{len(qs)} queries warmed, {len(page)} the pages ask")
    same = [okey(a) == okey(b) for a, b in zip(qs, page)]
    check(all(same), f"key parts (_rules(read_rules(q))) equal for {sum(same)}/{len(same)} (S9, 5 scenarios, 250 runs)")
    print(f"    S9 key: {okey(qs[0])}")
    print(f"    run key: {okey(qs[-1])}")
    check(len({okey(q) for q in qs}) == len(qs), "every warmed query is its own memo")
    check(okey(dict(PAGE, brkF="0.1")) != okey(PAGE) and okey(dict(PAGE, win="7")) != okey(PAGE),
          "and the comparison can fail: another F or window is another key")
    few = warm_explore.outbreak_queries(base, {"SOT": dict(runs=[{}] * 3), "control": dict(runs=[{}] * 2)}, 50)
    check([(q.get("scenario"), q.get("seed")) for q in few] ==
          [(None, None), ("control", None), ("SOT", None), ("control", "0"), ("control", "1"),
           ("SOT", "0"), ("SOT", "1"), ("SOT", "2")], "the runs of explore_panel's answer, in SCEN_ORDER")


def clade_keys(d):
    print("run_clades keys:")
    parts = []
    stub = lambda store, tag, p, deps, build, memo=None: parts.append((store, tag, p, memo)) or {"clades": [], "series": []}
    with stubbed(explore, _xmemo=stub):
        for s in ("control", "edge_case"):
            for i in range(3):
                q = warm_explore.run_clades_query(d, s, f"test_seed_{i:04d}", 7, 0.01)
                clades.run_clades(d, q)
                clades.run_clades(d, dict(scenario=s, seed=str(i), k="7", mt="0.01", series="0"))
                clades.run_clades(d, dict(scenario=s, seed=str(i), k="7", mt="0.01"))
    pairs = [parts[j:j + 3] for j in range(0, len(parts), 3)]
    check(len(pairs) == 6 and all(a == b == c for a, b, c in pairs),
          "memo key parts of the warm's request = the page's, series=0 and full, 6 runs")
    print(f"    a key: {json.dumps(pairs[-1][0][2], default=str)}")
    ins = [clades._in_run(d, *p[0][2]) for p in pairs]
    check(all(len(i.get("per_seed_export") or "") == 64 for i in ins) and len({i["per_seed_export"] for i in ins}) == 6,
          "each one's input is its run file, by content")
    check(warm_explore.run_clades_query(d, "control", "no_such_seed", 7, 0.01) is None and
          warm_explore.run_clades_query(os.path.join(d, "test_none"), "control", "test_seed_0000", 7, 0.01) is None,
          "a run runs/ does not hold, or no runs/: nothing to warm")


def one(d):
    print("warm_explore._one:")
    called = []
    with stubbed(explore, pool=lambda *a: called.append(("pool",) + a)), \
            stubbed(clades, run_clades=lambda s, q, memo=None: called.append(("clades", q))):
        r8 = warm_explore._one((Experiment("test", "test", d), "SOT", "test_seed_0002", 7, 0.01, True))
        r8f = warm_explore._one((Experiment("test", "test", d), "SOT", "test_seed_0002", 5, 0.01, False))
        r7 = warm_explore._one((Experiment("test", "test", d), "SOT", "test_seed_0002", 7, 0.01))
    cl = [c[1] for c in called if c[0] == "clades"]
    check(r8[3] is None and r8f[3] is None and r7[3] is None and sum(c[0] == "pool" for c in called) == 3,
          "three runs pooled, none failed")
    check(cl == [dict(scenario="SOT", seed="2", k="7", mt="0.01")], f"run_clades only at the operating point: {cl}")
    ro = os.path.join(d, "test_ro")
    os.mkdir(ro)
    os.chmod(ro, stat.S_IRUSR | stat.S_IXUSR)
    with stubbed(explore, pool=lambda *a: None), \
            stubbed(clades, run_clades=lambda s, q, memo=None: panels.write_memo(os.path.join(ro, "test_c.json"), {})), \
            contextlib.redirect_stderr(io.StringIO()):
        r = warm_explore._one((Experiment("test", "test", d), "SOT", "test_seed_0002", 7, 0.01, True))
    os.chmod(ro, stat.S_IRWXU)
    check(r[3] and "memo write" in r[3], f"a run_clades memo not saved fails the run: {r[3]}")


def main_run(d, fail_outbreak=False, pairs="op"):
    """warm_explore.main on the fixture, every compute function stubbed."""
    log = dict(pool=[], clades=[], panel=[], grid=[], outbreaks=[])
    ro = os.path.join(d, "test_ro2")
    os.makedirs(ro, exist_ok=True)
    os.chmod(ro, stat.S_IRUSR | stat.S_IXUSR)

    def ob(store, q):
        log["outbreaks"].append(q)
        if fail_outbreak and q.get("seed") == "1":
            panels.write_memo(os.path.join(ro, "test_o.json"), {})
        return {}
    inline = lambda fn, jobs, procs, on_shrink=None: ((j, fn(j), None) for j in jobs)
    argv, out = sys.argv, io.StringIO()
    sys.argv = ["warm_explore.py", "--store", d, "--stamp", "test", "--seeds", "3", "--procs", "1", "--pairs", pairs]
    try:
        with stubbed(explore, pool=lambda *a: log["pool"].append(a),
                     _seed_names=lambda exp, sc: [f"test_seed_{i:04d}" for i in range(3)],
                     explore_panel=lambda s, q: log["panel"].append(q) or dict(scenarios=made_up_panel(3))), \
                stubbed(clades, run_clades=lambda s, q, memo=None: log["clades"].append(q)), \
                stubbed(outbreaks, outbreak_grid=lambda s, q: log["grid"].append(q), outbreaks=ob), \
                stubbed(procpool, run=inline), stubbed(_scenarios, resolve_stamp=lambda s, n: s), \
                contextlib.redirect_stdout(out), contextlib.redirect_stderr(io.StringIO()):
            rc = warm_explore.main()
    finally:
        sys.argv = argv
        os.chmod(ro, stat.S_IRWXU)
    return rc, log, out.getvalue()


def main_stubbed(d):
    print("warm_explore.main, stubbed:")
    rc, log, out = main_run(d)
    nq = len(warm_explore.panels_to_warm([(7, 0.01)], 7, 0.01))
    check(rc == 0 and len(log["pool"]) == 15 and len(log["panel"]) == len(log["grid"]) == nq,
          f"exit 0, 15 runs pooled, {nq} panels and grids")
    check(sorted((q["scenario"], q["seed"]) for q in log["clades"]) ==
          sorted((s, str(i)) for s in panels.SCEN_ORDER for i in range(3)), "run_clades for each of the 15 runs")
    page = [dict(PAGE, seeds="3")] + [dict(PAGE, seeds="3", scenario=s) for s in panels.SCEN_ORDER] + \
           [dict(PAGE, seeds="3", scenario=s, seed=str(i)) for s in panels.SCEN_ORDER for i in range(3)]
    check([okey(q) for q in log["outbreaks"]] == [okey(q) for q in page],
          f"{len(log['outbreaks'])} outbreaks requests, once, keyed as the page's (seeds=3 here)")
    first = next(i for i, l in enumerate(out.splitlines()) if "outbreaks at the default rules" in l)
    check(first < next(i for i, l in enumerate(out.splitlines()) if "panel 2/" in l),
          "warmed right after the default panel")
    rc, log, out = main_run(d, fail_outbreak=True)
    check(rc == 1 and "5 memo write(s) failed" in out, "5 outbreaks memos (seed 1 of each scenario) not saved: exit 1")
    rc, log, out = main_run(d, pairs="all")
    row = [dict(PAGE, seeds="3", mt=str(m)) for m in compute.MT_GRID if m != 0.01]
    got = [okey(q) for q in log["outbreaks"]]
    check(rc == 0 and len(got) == 21 + len(row) and all(okey(q) in got for q in row)
          and len({okey(q) for q in log["panel"]} & {okey(q) for q in row}) == len(row),
          f"--pairs all: also the m_T row of S7/S8, {len(row)} every-scenario outbreaks at k=7, "
          f"each after its own panel, keyed as the page's")


def main():
    with tempfile.TemporaryDirectory(prefix="test_warm_answers_") as d:
        fixture(d)
        outbreak_keys()
        clade_keys(d)
        one(d)
        main_stubbed(d)
    print(f"{ok} ok, {fail} failed")
    return 1 if fail else 0


if __name__ == "__main__":
    sys.exit(main())
