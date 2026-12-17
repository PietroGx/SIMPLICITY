"""Build clade builds over a grid of parameter sets, one at a time.

The studio server's job lock (SIMPLICITY-suite) refuses a second pass rather than queueing it, so a grid
cannot be driven from the Export page. This runs them sequentially:

    tmux new -s sweep
    python -I figures_data_processing/sweep.py --procs 2

A set whose directory already carries the current code hash and the full run
count is skipped, so an interrupted sweep resumes where it stopped.

The grid is 3 k x 6 m_T x 4 windows x 2 prominences = 144 builds (m_T = 0 is
not precomputed since v2.7.24; --mt-values builds other values). Clustering
depends only on (k, m_T), so the builds are run as 18 GROUPS: one compute.py
call per group clusters each run once and writes the group's 8 builds
(`--pairs`). `figures_data_processing/slurm_precompute.sh` runs one group per Slurm array
task. `--list` prints the builds, `--groups` the groups; `--only N` runs build
N, `--group N` the unfinished builds of group N.

`--missing`, `--missing-groups` and `--status` answer "which builds are
finished?" for the shell,
so that question has one implementation (`state()`) rather than one here and a
directory count in `pack_cache.sh`.

`--stamp`/`--exp-name` say which RUN OUTPUT a build reads, and are forwarded
to every compute.py call. `compute.params_key` is the clade parameters plus the
code hash and holds no experiment identity, so experiments are kept apart by
directory instead: `--print-paths` resolves the store, and `out_conflict`
refuses an `--out` belonging to another experiment.
"""
import argparse, itertools, json, os, subprocess, sys, time

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path[:0] = [HERE, ROOT]          # this checkout's simplicity/, not the installed one
import compute
import layout

K = [5, 7, 10]
WIN = [1.0, 7.0, 15.0, 21.0]
PROM = [0.10, 0.20]
# m_T is a BUILD axis since v2.5.5: rule B designation uses it, so each value is
# its own partition. The values come from compute, which the panels also read.
MT = compute.MT_GRID
LO, HI, WINDOW = 0.10, 0.90, "post"
DEFAULT_STORE = os.path.join(ROOT, "Data", "figures")


def exp_tag(stamp, exp_name):
    return layout.exp_tag(stamp, exp_name)


def store_dir(store, stamp=1, exp_name=compute.EXP_NAME):
    """The store holding ONE experiment's grid: <base>/<name>_<stamp>/exploration.

    `compute.params_key` carries no experiment identity, so two experiments
    building into one cache directory take the same directory names and
    `done()` reports the other one's finished build as this one's. Separation
    is therefore by directory (layout.py).
    """
    return layout.store_dir(store, stamp, exp_name)


def root_dir(store, stamp=1, exp_name=compute.EXP_NAME):
    return layout.root_dir(store, stamp, exp_name)


def out_conflict(out, stamp, exp_name):
    """Why `out` cannot hold this experiment's builds, or None.

    `--out` is also passed by hand and `slurm_precompute.sh` takes it
    positionally; sharing one directory would serve one experiment's builds as
    another's, and no index.json records which experiment a build read.
    """
    mine = exp_tag(stamp, exp_name)
    if mine not in os.path.abspath(os.path.expanduser(out)).split(os.sep):
        return (f"--out {out} has no {mine} component, so {exp_name} "
                f"#{stamp} would build into another experiment's cache; "
                f"pass --store STORE instead (builds go to "
                f"STORE/{mine}/{layout.EXPLORATION}/cache) or an --out under {mine}/")
    return None


def groups():
    """The (k, m_T) of each array task, in a fixed order: the partition a task
    clusters once for all of its builds. The contract with
    `slurm_precompute.sh`, as grid() is for single builds."""
    return [dict(k=k, mt=m) for k, m in itertools.product(K, MT)]


def with_mt(values):
    """Make `values` the m_T axis of grid() and groups() in this process."""
    global MT
    MT = [float(m) for m in values]


def group_of(p):
    return groups().index(dict(k=p["k"], mt=p["mt"]))


def grid():
    """Every parameter set in the grid, in a fixed order.

    The order is the contract with `slurm_precompute.sh`, which turns a Slurm
    array index into one of these rather than restating the axes in bash.
    """
    return [dict(k=k, mt=m, win=w, prom=pr, lo=LO, hi=HI, window=WINDOW)
            for k, m, w, pr in itertools.product(K, MT, WIN, PROM)]


STATES = ("ok", "absent", "no-index", "bad-index", "stale-code", "short-runs")


def state(outdir, want_runs):
    """Why a build is or is not finished. `done()` is this returning "ok".

    The single definition of a finished build. A build that died halfway leaves
    a directory with no index.json or a truncated one, so counting directories
    counts those as present; `pack_cache.sh` asks for this instead.
    """
    if not os.path.isdir(outdir):
        return "absent"
    f = os.path.join(outdir, "index.json")
    if not os.path.isfile(f):
        return "no-index"
    try:
        with open(f) as fh:
            d = json.load(fh)
        n = sum(d.get("counts", {}).values())
    except Exception:
        return "bad-index"
    if d.get("code") != compute.code_hash():
        return "stale-code"
    return "ok" if n >= want_runs else "short-runs"


def done(outdir, want_runs):
    return state(outdir, want_runs) == "ok"


def states(out, want_runs, g=None):
    return [state(os.path.join(out, compute.params_key(p)), want_runs)
            for p in (g or grid())]


def dir_count(out):
    """The OLD measure: directories carrying the current hash, built or not."""
    suffix = "__" + compute.code_hash()
    try:
        return sum(1 for e in os.scandir(out)
                   if e.is_dir() and e.name.endswith(suffix))
    except OSError:
        return 0


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--store", default=DEFAULT_STORE,
                    help="store root. One experiment's grid lives in "
                         "<store>/cache, or <store>/exp_<name>_<num>/cache "
                         "for anything but #1 of the default experiment.")
    ap.add_argument("--out", default=None,
                    help="the cache directory itself. Default: --store "
                         "resolved for --stamp/--exp-name. An --out that "
                         "belongs to another experiment is refused.")
    ap.add_argument("--stamp", default="1",
                    help="which run output a build reads; forwarded to "
                         "compute.py, which used to take its own default of 1 "
                         "whatever the shell printed.")
    ap.add_argument("--exp-name", default=compute.EXP_NAME,
                    help="experiment name, forwarded to compute.py.")
    ap.add_argument("--print-paths", action="store_true",
                    help="print `exp_name stamp rel store cache root` for "
                         "the shell scripts and exit, so the cache location "
                         "has one implementation. `rel` is the experiment's "
                         "directory under the base, `root` its full path.")
    ap.add_argument("--procs", type=int, default=2)
    ap.add_argument("--seeds", type=int, default=50)
    ap.add_argument("--dry-run", action="store_true")
    ap.add_argument("--list", action="store_true",
                    help="print the grid, one parameter set per line, and exit. "
                         "slurm_precompute.sh indexes this.")
    ap.add_argument("--only", type=int, default=None,
                    help="run just grid entry N (0-based).")
    ap.add_argument("--groups", action="store_true",
                    help="print the (k, m_T) groups, one per line, and exit. "
                         "slurm_precompute.sh indexes this.")
    ap.add_argument("--group", type=int, default=None,
                    help="run the unfinished builds of group N (0-based), "
                         "clustering each run once. One Slurm array task is "
                         "one group.")
    ap.add_argument("--missing", action="store_true",
                    help="print the grid index of every build that is not "
                         "done(), one per line, and exit 0. This is what "
                         "pack_cache.sh and --resubmit read.")
    ap.add_argument("--missing-groups", action="store_true",
                    help="print the group index of every group holding a build "
                         "that is not done(), one per line, and exit 0. "
                         "--resubmit reads this.")
    ap.add_argument("--status", action="store_true",
                    help="print the tally per state, the old directory count "
                         "beside it, and a line per unfinished build.")
    ap.add_argument("--mt-values", default=None,
                    help="comma-separated m_T values in place of the grid's "
                         "(compute.MT_GRID), e.g. 0 for the builds that are no "
                         "longer precomputed. Every index (--only, --group, "
                         "--missing) then counts within these.")
    a = ap.parse_args()
    if a.mt_values:
        with_mt(a.mt_values.split(","))
    from _scenarios import resolve_stamp
    a.stamp = resolve_stamp(a.stamp, a.exp_name)

    sd = store_dir(a.store, a.stamp, a.exp_name)
    if a.print_paths:
        print(a.exp_name, a.stamp,
              exp_tag(a.stamp, a.exp_name), sd, os.path.join(sd, "cache"),
              root_dir(a.store, a.stamp, a.exp_name))
        return 0
    if a.out is None:
        a.out = os.path.join(sd, "cache")
    clash = out_conflict(a.out, a.stamp, a.exp_name)
    if clash:
        print(f"refusing: {clash}", file=sys.stderr)
        return 2
    exp = f"{a.exp_name} #{a.stamp}"

    want = a.seeds * len(compute.SCEN_ORDER)
    g = grid()
    if a.missing or a.missing_groups or a.status:
        st = states(a.out, want, g)
        miss = [i for i, s in enumerate(st) if s != "ok"]
        if a.missing:
            for i in miss:
                print(i)
            return 0
        if a.missing_groups:
            for gi in sorted({group_of(g[i]) for i in miss}):
                print(gi)
            return 0
        print(f"grid {len(g)} builds, code {compute.code_hash()}, "
              f"want {want} runs each, out {a.out}")
        print(f"  experiment {exp}")
        print("  " + "  ".join(f"{s} {st.count(s)}" for s in STATES
                               if st.count(s)))
        print(f"  directories at this hash {dir_count(a.out)}  "
              f"(the old count; it cannot see a half-built one)")
        print(f"  finished {len(g)-len(miss)} of {len(g)}, "
              f"missing {len(miss)}")
        for i in miss:
            print(f"    {i:4d} {st[i]:10s} {compute.params_key(g[i])}  "
                  f"group {group_of(g[i])}")
        return 0
    if a.list:
        for p in g:
            print(f"{p['k']} {p['mt']:g} {p['win']:g} {p['prom']:g} "
                  f"{p['lo']:g} {p['hi']:g} {p['window']}")
        return 0
    if a.groups:
        for q in groups():
            print(f"{q['k']} {q['mt']:g}")
        return 0
    if a.only is not None:
        if not 0 <= a.only < len(g):
            print(f"--only {a.only} outside 0..{len(g)-1}")
            return 2
        g = [g[a.only]]
    if a.group is not None:
        if not 0 <= a.group < len(groups()):
            print(f"--group {a.group} outside 0..{len(groups())-1}")
            return 2
        g = [p for p in g if group_of(p) == a.group]
    todo = [p for p in g
            if not done(os.path.join(a.out, compute.params_key(p)), want)]

    print(f"experiment {exp} -> {a.out}")
    print(f"{len(g)} parameter set(s), {len(g)-len(todo)} already built, "
          f"{len(todo)} to run at {want} runs each")
    for p in g:
        mark = "  " if p in todo else "ok"
        print(f"  {mark} {compute.params_key(p)}")
    if a.dry_run:
        return 0

    # one compute.py call per (k, m_T) group: each run is clustered once and
    # every unfinished build of the group is written from it
    batches = {}
    for p in todo:
        batches.setdefault(group_of(p), []).append(p)
    t0, fails = time.time(), []
    for i, (gi, ps) in enumerate(batches.items(), 1):
        p = ps[0]
        print(f"\n=== [{i}/{len(batches)}] group {gi}: k={p['k']} m_T={p['mt']:g}, "
              f"{len(ps)} build(s)   elapsed {(time.time()-t0)/60:.0f} min", flush=True)
        argv = [sys.executable, "-I", os.path.join(HERE, "compute.py"),
                "--out", a.out, "--procs", str(a.procs), "--seeds", str(a.seeds),
                "--exp-num", str(a.stamp), "--exp-name", a.exp_name,
                "--window", p["window"], "--k", str(p["k"]),
                "--mt", str(p["mt"]),
                "--pairs", ",".join(f"{q['win']}:{q['prom']}" for q in ps),
                "--lo", str(p["lo"]), "--hi", str(p["hi"])]
        s = time.time()
        rc = subprocess.call(argv, cwd=ROOT)
        print(f"--- group {gi} rc={rc} in {(time.time()-s)/60:.1f} min", flush=True)
        if rc != 0:
            fails += [(compute.params_key(q), rc) for q in ps]

    print(f"\nsweep done in {(time.time()-t0)/60:.0f} min, "
          f"{len(todo)-len(fails)}/{len(todo)} built")
    for key, rc in fails:
        print(f"  FAILED rc={rc}  {key}")
    return 1 if fails else 0


if __name__ == "__main__":
    sys.exit(main())
