#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Precompute everything the studio memoises, so every slider answers from disk.

The clade grid is the expensive precomputation but not the whole of it. Each
endpoint memoises on its own key, and a key the page can ask for and that is
not on disk is a wait in the middle of dragging a slider.

Measured cold, run #2, 168 builds:

    panel 1     0.12 s   key [build, m_T, burn-in]        336 keys
    panel 1c  not timed  key [build, m_T, burn-in]        336 keys  (Figure 4 points)
    panel 1h  not timed  key [build, burn-in]             336 keys  (Figure 4; S2 reads it at every build)
    panel 2        ~0 s  key [burn-in]                      2 keys
    panel 3     0.18 s   key [build, m_T, m_F]           1,344 keys
    across_rows 1.0 s    key [build]                       168 keys  (per-simulation values; the across
                                                                     answer is aggregated from them on request)
    across_ci not timed  key [build, its m_T set's rows]   168 keys  (S6's band)
    across_size not timed key [build, its m_T set's rows]  168 keys  (the m_T tab's size curve and table)
    daily       0.8-3.3s key [k, scenario, seed, m_T]    one per seed the build holds
    p3b       not timed  key [build]                       168 keys  (the Paper tool's Figure 3 breakouts)
    clade_counts 0.3-2.4s key [scenario, k, m_T]           one per scenario and (k, m_T) of the builds,
                                                                     and the operating point (Clustering overview)

m_T is both a build parameter and an argument, and the two always move
together: the build is NAMED by m_T. So panels 1 and 3 are warmed at each
build's own m_T, not at the cross product.

Requests go through panels.panel() and the other server entry points, so this
cannot warm a key the page does not ask for. A key is skipped only if its
saved record exists, and the key holds the record kind's version (kinds.py), so
an edit that can change panel1's answer re-warms p1 without being told to.

    python figures_data_processing/warm_panels.py --stamp 2 --procs 4
    python figures_data_processing/warm_panels.py --stamp 2 --what p1,p3,daily
    python figures_data_processing/warm_panels.py --stamp 2 --dry-run
    python figures_data_processing/warm_panels.py --stamp 2 --shard 3/16   # 4th of 16
    python figures_data_processing/warm_panels.py --stamp 2 --shard 0/32 --list  # jobs per shard
    python figures_data_processing/warm_panels.py --stamp 2 --missing    # only jobs whose record is absent

--missing drops from the plan every job whose saved record exists (absent): a
stat per job on the record's file, from the builds' index.json files; no
record's data is read, no build is loaded and nothing is computed. Without it
a job whose record exists reads that record back.

--shard I/N takes the jobs whose key hashes to I mod N (shard_of), so no
shard gets every value of one axis; within a shard the plan's order stands.
figures_data_processing/slurm_warm.sh runs the N shards as an array; a key two shards
both reach is just computed twice.
"""
import argparse
import hashlib
import json
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path[:0] = [HERE, ROOT]          # this checkout's simplicity/, not the installed one

import clades
import compute
import layout
import panels
import procpool
import records
import sweep
from experiment import Experiment

# The read parameters the rail offers. The build axes are not listed here: they
# are read off the cache, so a build that is missing is not warmed and a build
# that is there is, whatever the grid intended.
MF_VALUES = [0.0, 0.01, 0.02, 0.05, 0.10, 0.20, 0.30, 0.50]
BURNIN = (True, False)

# panel() validates these, so send a point that exists.
BASE = {"k": "7", "win": "15", "prom": "0.1", "lo": "0.1", "hi": "0.9",
        "window": "post"}

KINDS = ("p2", "p1", "p1c", "p1h", "p3", "p3b", "across_rows", "across_ci", "across_size", "clade_counts",
         "daily")
ALIASES = {"across": "across_rows"}      # --what across, as before the across answer became a derived value


def builds_on_disk(store):
    """Each build's own params, for the builds this code can read. A build left
    by older code is skipped: _load_builds resolves by params_key, which
    carries the CURRENT hash, so it would look up a directory that is not
    there."""
    cache = os.path.join(store, "cache")
    out = []
    for d in sorted(os.listdir(cache)) if os.path.isdir(cache) else []:
        f = os.path.join(cache, d, "index.json")
        if d.startswith("_") or not os.path.exists(f):
            continue
        try:
            ix = json.load(open(f))
        except Exception:
            continue
        if ix.get("code") == compute.code_hash():
            out.append(ix["params"])
    return out


def _q(p, **extra):
    q = {k: str(v) for k, v in p.items()}
    q.update({k: str(v) for k, v in extra.items()})
    return q


def plan(store, kinds, missing=False):
    """Every job, cheapest kind first, so the studio becomes usable early.
    missing: only the jobs whose saved record is absent."""
    ps = builds_on_disk(store)
    mts = sorted({float(p["mt"]) for p in ps})
    ks = sorted({int(p["k"]) for p in ps})
    jobs = []
    if "p2" in kinds:
        jobs += [("p2", dict(n="2", burnin=int(b), **BASE)) for b in BURNIN]
    if "p1" in kinds:
        jobs += [("p1", _q(p, n=1, burnin=int(b))) for p in ps for b in BURNIN]
    if "p1c" in kinds:
        jobs += [("p1c", _q(p, n="1c", burnin=int(b))) for p in ps for b in BURNIN]
    if "p1h" in kinds:
        jobs += [("p1h", _q(p, n="1h", burnin=int(b))) for p in ps for b in BURNIN]
    if "p3" in kinds:
        jobs += [("p3", _q(p, n=3, mf=mf)) for p in ps for mf in MF_VALUES]
    if "p3b" in kinds:
        jobs += [("p3b", _q(p, n="3b")) for p in ps]
    if "across_rows" in kinds:
        jobs += [("across_rows", _q(p)) for p in ps]
    if "across_ci" in kinds:
        jobs += [("across_ci", _q(p)) for p in ps]
    if "across_size" in kinds:
        jobs += [("across_size", _q(p)) for p in ps]
    if "clade_counts" in kinds:
        jobs += [("clade_counts", dict(scenario=sc, k=str(k), mt=str(mt)))
                 for k, mt in count_pairs(ps) for sc in exported(store)]
    if "daily" in kinds and ps:
        n_seeds = {sc: len(r) for sc, r in
                   panels._build_seeds(store, panels.clean_params(ps[0])).items()}
        jobs += [("daily", dict(BASE, k=str(k), scenario=sc, seed=str(i),
                                mt=str(mt)))
                 for k in ks for mt in mts
                 for sc in panels.SCEN_ORDER for i in range(n_seeds.get(sc, 0))]
    if missing:
        jobs = [j for j in jobs if absent(store, j)]
    return ps, jobs


def count_pairs(ps):
    """The (k, m_T) pairs clade_counts is warmed at: every pair the builds hold,
    and the operating point."""
    op = (int(compute.DEFAULTS["k"]), float(compute.DEFAULTS["mt"]))
    return sorted({(int(p["k"]), float(p["mt"])) for p in ps} | {op})


def exported(store):
    """The scenarios the per-seed export (runs/) holds a simulation of; none without runs/."""
    try:
        have = panels.run_index(store)["scenarios"]
    except FileNotFoundError:
        return []
    return [sc for sc in panels.SCEN_ORDER if have.get(sc)]


def job_record(store, job):
    """(record kind, parts) of the saved record a job makes, as its door keys it."""
    kind, q = job
    if kind in ("p1", "p1c", "p1h", "p2", "p3", "p3b"):
        return panels._panel_parts(q)
    if kind == "clade_counts":
        k, mt = clades._read(q)
        return kind, [q["scenario"], k, mt]
    if kind == "daily":
        p, scen, _i, seed, mt = panels._daily_request(store, q)
        return "daily", [int(p["k"]), scen, seed, mt]
    return kind, [panels.clean_params(q)]


def absent(store, job):
    """Whether the job's saved record is missing: its key, then a stat. The key
    reads index.json files and, for a kind keyed on other records, their line 1;
    no record's data, no build's scenario file, and nothing is computed. A job
    whose inputs are missing (no build, an input record not saved) is absent."""
    try:
        with records.cached_only():
            kind, parts = job_record(store, job)
            key = records.key_of(store, kind, parts)[0]
    except (records.NotCached, FileNotFoundError):
        return True
    return not records.exists(store, kind, key)


def shard_of(job, n):
    return int(hashlib.sha1(json.dumps(job, sort_keys=True).encode()).hexdigest()[:8], 16) % n


def shard(jobs, i, n):
    """Shard i of n. Not jobs[i::n]: the plan nests axes, so a stride picks
    one value of an inner axis (with 32 shards, every m_F = 0 job landed on
    shards 2, 10, 18, 26, CHANGELOG 2.6.33)."""
    return [j for j in jobs if shard_of(j, n) == i]


STORE = None


def _one(job):
    kind, q = job
    t0 = time.time()
    n0 = _fails()
    try:
        if kind in ("p1", "p1c", "p1h", "p2", "p3", "p3b"):
            panels.panel(STORE, q)
        elif kind == "across_rows":
            panels._memo(STORE, "across_rows", [panels.clean_params(q)], None)
        elif kind == "across_ci":
            panels.across_ci(STORE, q)
        elif kind == "across_size":
            panels.across_size(STORE, q)
        elif kind == "clade_counts":
            clades.clade_counts(STORE, q)
        elif kind == "daily":
            a = panels.run_daily(STORE, q)
            return kind, q, time.time() - t0, _unsaved(n0), a["n_kept"] if a.get("capped") else 0
        return kind, q, time.time() - t0, _unsaved(n0), None
    except Exception as exc:
        return kind, q, time.time() - t0, f"{type(exc).__name__}: {exc}", None


def _fails():
    """How many saves failed so far: records' and panels.write_memo's."""
    return len(records.WRITE_FAILS) + len(panels.WRITE_FAILS)


def _unsaved(n0):
    """None, or the saves that failed since _fails() was n0: computed but not
    saved is a failure, or a full disk passes as a finished warm and the panel
    job re-clusters every lost run (BIG #20261204-2137)."""
    new = (records.WRITE_FAILS + panels.WRITE_FAILS)[-(_fails() - n0):] if _fails() > n0 else []
    return f"{len(new)} memo write(s) failed: {new[0]}" if new else None


def _init(store):
    global STORE
    STORE = store


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--stamp", default="1")
    ap.add_argument("--exp-name", type=str, default=compute.EXP_NAME)
    ap.add_argument("--store", default=None,
                    help="override; by default the experiment's own store")
    ap.add_argument("--base-store", default=os.path.join(ROOT, "Data", "figures"))
    ap.add_argument("--procs", type=int, default=4)
    ap.add_argument("--what", default=",".join(KINDS),
                    help="comma-separated: " + ", ".join(KINDS))
    ap.add_argument("--shard", default="0/1",
                    help="I/N: warm only every N-th job from I")
    ap.add_argument("--missing", action="store_true",
                    help="plan only the jobs whose saved record is absent (a stat each, nothing loaded)")
    ap.add_argument("--dry-run", action="store_true",
                    help="say what would be warmed, warm nothing")
    ap.add_argument("--list", action="store_true",
                    help="jobs per kind in each of the N shards, warm nothing")
    a = ap.parse_args()

    store = (os.path.expanduser(a.store) if a.store else
             sweep.store_dir(a.base_store, a.stamp, a.exp_name))
    if not os.path.isdir(os.path.join(store, "cache")):
        print(f"[warm] no cache at {store}/cache", file=sys.stderr)
        return 1
    kinds = [ALIASES.get(k.strip(), k.strip()) for k in a.what.split(",") if k.strip()]
    bad = [k for k in kinds if k not in KINDS]
    if bad:
        print(f"[warm] unknown kind(s): {', '.join(bad)}", file=sys.stderr)
        return 1

    try:
        si, sn = (int(x) for x in a.shard.split("/"))
        assert 0 <= si < sn
    except (ValueError, AssertionError):
        print(f"[warm] --shard wants I/N with 0 <= I < N, got {a.shard}",
              file=sys.stderr)
        return 1

    ps, jobs = plan(store, kinds, a.missing)
    if a.list:
        ks = [k for k in KINDS if any(j[0] == k for j in jobs)]
        print(f"[warm] {len(ps)} builds, {len(jobs)} jobs over {sn} shard(s)")
        print("shard " + " ".join(f"{k:>12s}" for k in ks) + "    total")
        for i in range(sn):
            sh = shard(jobs, i, sn)
            print(f"{i:5d} " + " ".join(f"{sum(j[0] == k for j in sh):12d}" for k in ks)
                  + f" {len(sh):8d}")
        print("total " + " ".join(f"{sum(j[0] == k for j in jobs):12d}" for k in ks)
              + f" {len(jobs):8d}")
        return 0
    jobs = shard(jobs, si, sn)
    print(f"[warm] store  {store}")
    print(f"[warm] builds {len(ps)} readable at code {compute.code_hash()}")
    for k in KINDS:
        n = sum(1 for j in jobs if j[0] == k)
        if n:
            print(f"[warm]   {k:12s} {n:6d} jobs")
    print(f"[warm] {len(jobs)} jobs{' whose record is absent' if a.missing else ''}, "
          f"{a.procs} processes, shard {si}/{sn}")
    if a.dry_run:
        return 0
    Experiment(a.exp_name, str(a.stamp), store).write()

    t0 = time.time()
    nbad = 0
    seen, capped, at = {}, {}, 0
    shrink = lambda n, left: print(f"[warm] a worker was killed (out of memory?): "
                                   f"{left} unfinished jobs again on {n} process(es)", flush=True)
    for i, (job, res, killed) in enumerate(procpool.run(
            _one, jobs, a.procs, _init, (store,), shrink), 1):
        kind, q, dt, err, cap = res or (job[0], job[1], 0.0, killed, None)
        seen[kind] = seen.get(kind, 0) + dt
        if cap:
            capped[q["scenario"]], at = capped.get(q["scenario"], 0) + 1, max(at, cap)
        if err:
            nbad += 1
            if nbad <= 20:
                print(f"[warm] {i}/{len(jobs)} {kind} {q}  FAILED  {err}",
                      flush=True)
        elif i % 50 == 0 or i == len(jobs):
            el = time.time() - t0
            eta = el * (len(jobs) - i) / max(i, 1)
            print(f"[warm] {i}/{len(jobs)} {kind}  {el/60:5.1f} min in, "
                  f"~{eta/60:.0f} min left, {nbad} failed", flush=True)
    size = sum(_size(os.path.join(d, f)) for d in layout.memo_dirs(store)
               if os.path.isdir(d) for f in os.listdir(d) if not f.endswith(".tmp"))
    print("[warm] core-seconds by kind: "
          + ", ".join(f"{k}={v:.0f}" for k, v in sorted(seen.items())))
    if capped:
        print(f"[warm] WARNING {sum(capped.values())} daily record(s) capped at {at} clades, the largest kept: "
              + ", ".join(f"{sc} {capped[sc]}" for sc in panels.SCEN_ORDER if capped.get(sc)))
    print(f"[warm] done in {(time.time()-t0)/60:.1f} min, "
          f"panel caches {size/1e6:.1f} MB, {nbad} failed")
    return 1 if nbad else 0



def _size(path):
    """A file's size, 0 if a concurrent shard renamed it away meanwhile."""
    try:
        return os.path.getsize(path)
    except FileNotFoundError:
        return 0

if __name__ == "__main__":
    sys.exit(main())
