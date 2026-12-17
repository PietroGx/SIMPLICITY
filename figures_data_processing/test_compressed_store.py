#!/usr/bin/env python3
"""The refactoring fixture's store, converted by compress_store.py and carried
through layout pack / unpack, answers as the plain one. On scratch copies under
Data/test_refactor_fixture_#1/test_compressed_store_scratch; the fixture store
is never written to.

  convert   same files, every content digest the same, every compressible file gzip
  keys      warm_panels' plan finds every job's saved record, before and after:
            no key moved; a fresh pass writes records of the same names on a
            bare compressed store as on a bare plain one
  answers   the 198 pinned answers, from the converted store
  unpack    a pack of the plain store unpacks compressed, member by member,
            leaving out the clade builds outside the grid; a pack of the
            compressed store unpacks to the same content
  grid      sweep's grid is 144 builds in 18 groups, none at m_T = 0
  drop      compress_store --drop-off-grid deletes the 24 builds at m_T = 0;
            layout prune then deletes their records; of the other 144 builds
            only across_ci and across_size get new keys, and they are made
            from saved across_rows records without reading a build

    systemd-run --user --scope -p MemoryMax=2G python -I figures_data_processing/test_compressed_store.py [--keep]
"""
import argparse, collections, gzip, json, os, shutil, sys, time

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path[:0] = [HERE, ROOT]
os.environ.setdefault("SIMPLICITY_SMOKE", "1")
import test_fixture_answers as tfa
os.environ.setdefault("SIMPLICITY_EXPERIMENT_SETTINGS", tfa.SETTINGS)
import compress_store
import compute
import layout
import panels
import storefile as sf
import sweep
import warm_panels

SCRATCH = os.path.join(tfa.FIXTURE, "test_compressed_store_scratch")
ok = fail = 0


def check(cond, what):
    global ok, fail
    ok, fail = ok + bool(cond), fail + (not cond)
    print(f"  {'ok  ' if cond else 'FAIL'} {what}", flush=True)


def contents(root):
    """{path under root: sha256 of the file's content}, compressed or not."""
    return {os.path.relpath(os.path.join(d, f), root): sf.digest(os.path.join(d, f))[1]
            for d, _, fs in os.walk(root) for f in fs}


def gz_state(root):
    """(compressible files that are gzip, that are plain, other files that are gzip)."""
    g = p = x = 0
    for d, _, fs in os.walk(root):
        for f in fs:
            z = sf.is_gz(os.path.join(d, f))
            if sf.compressed(f):
                g, p = g + z, p + (not z)
            else:
                x += z
    return g, p, x


def absent(store):
    return len(warm_panels.plan(store, warm_panels.KINDS, missing=True)[1])


def make_plain(root):
    """Every file of the copy as a store held it before v2.7.23."""
    for d, _, fs in os.walk(root):
        for f in fs:
            p = os.path.join(d, f)
            if sf.is_gz(p):
                with open(p, "rb") as fh:
                    b = gzip.decompress(fh.read())
                with open(p, "wb") as fh:
                    fh.write(b)


def pinned(label, store):
    r = tfa.run_pass(label, store, None)
    bad = []
    for n, ans in r["answers"].items():
        with open(os.path.join(tfa.PINS, f"{n}.json")) as fh:
            if fh.read() != ans:
                bad.append(n)
    return len(r["answers"]), bad


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--keep", action="store_true")
    a = ap.parse_args()
    if not os.path.isdir(tfa.STORE_ROOT):
        sys.exit(f"no fixture store at {tfa.STORE_ROOT}")
    os.chdir(ROOT)
    shutil.rmtree(SCRATCH, ignore_errors=True)
    os.makedirs(tfa.SCRATCH, exist_ok=True)
    try:
        base = os.path.join(SCRATCH, "test_plain")
        store = tfa.scratch_copy(base, memos=True)
        root = os.path.dirname(store)
        make_plain(root)
        plain = contents(root)
        n_jobs = len(warm_panels.plan(store, warm_panels.KINDS)[1])

        print("convert")
        miss0 = absent(store)
        r = compress_store.run(root, dry=True, out=lambda s: None)
        check(contents(root) == plain and gz_state(root)[0] == 0, f"dry run: {r['files']} files to compress, nothing changed")
        packed = layout.pack(base, tfa.STAMP, tfa.EXP_NAME, os.path.join(SCRATCH, "test_export_plain"))
        mf = layout.manifest(*packed, tfa.STAMP, tfa.EXP_NAME, [])[0]
        r = compress_store.run(root, out=lambda s: None)
        g, p, x = gz_state(root)
        check(contents(root) == plain, f"{len(plain)} files, every content digest as before")
        check(g == r["files"] and p == 0 and x == 0, f"{g} records, clades, runs and tx files gzip; no other file is")
        check(r["after"] < r["before"] / 3, f"store {r['before'] / 1e6:.1f} MB -> {r['after'] / 1e6:.1f} MB "
                                            f"({r['before'] / r['after']:.1f}x)")

        print("keys")
        check(miss0 == 0 and absent(store) == 0,
              f"all {n_jobs} warm jobs find their saved record, plain and compressed: no key moved")
        bare = tfa.scratch_copy(os.path.join(SCRATCH, "test_bare"), memos=False)
        compress_store.run(bare, out=lambda s: None)
        n, bad = pinned("compressed_bare", bare)
        check(n == 198 and not bad, f"{n} pinned answers computed from the bare compressed store" + (f"; DIFFER {bad[:5]}" if bad else ""))
        recs = lambda r_: {os.path.basename(n_) for n_ in contents(r_) if n_.endswith(".rec")}
        bare_plain = tfa.scratch_copy(os.path.join(SCRATCH, "test_bare_plain"), memos=False)
        make_plain(os.path.dirname(bare_plain))
        pinned("plain_bare", bare_plain)
        new, old, have = recs(os.path.dirname(bare)), recs(os.path.dirname(bare_plain)), recs(tfa.STORE_ROOT)
        check(new and new == old, f"its {len(new)} fresh records carry the keys a bare plain store gives"
              + (f"; DIFFER {sorted(new ^ old)[:5]}" if new ^ old else ""))
        check(len(new & have) > 50, f"{len(new & have)} of them are keys the fixture store, made before compression, holds")
        check(gz_state(os.path.dirname(bare))[1] == 0, "and every one is written gzip")

        print("answers")
        n, bad = pinned("compressed_warm", store)
        check(n == 198 and not bad, f"{n} pinned answers from the converted store" + (f"; DIFFER {bad[:5]}" if bad else ""))

        print("unpack")
        grid = layout.grid_builds()
        cache = os.path.join(store, "cache")
        off = sorted(n for n in os.listdir(cache) if layout.off_grid(n, grid))
        base2 = os.path.join(SCRATCH, "test_unpacked")
        root2, _, log = layout.unpack(mf, base2, grid_only=True)
        got = contents(root2)
        want = {n: c for n, c in plain.items() if not any(f"cache/{o}/" in n.replace(os.sep, "/") for o in off)}
        check(off and len(got) == len(plain) - sum(len(os.listdir(os.path.join(cache, o))) for o in off)
              and not any(os.path.exists(os.path.join(root2, "exploration", "cache", o)) for o in off)
              and any("skipped" in l for l in log),
              f"--grid-only: {len(off)} clade builds outside the grid left out ({off[0]}, ...)")
        check(got == want, f"the other {len(got)} files unpacked with the content packed")
        g, p, x = gz_state(root2)
        check(p == 0 and x == 0 and g, f"a plain pack unpacks compressed: {g} files gzip, none plain")
        base3 = os.path.join(SCRATCH, "test_unpacked_all")
        root3 = layout.unpack(mf, base3)[0]
        check(contents(root3) == plain and gz_state(root3)[1] == 0, "without --grid-only every build is unpacked, compressed")
        packed = layout.pack(base, tfa.STAMP, tfa.EXP_NAME, os.path.join(SCRATCH, "test_export_gz"))
        mf2 = layout.manifest(*packed, tfa.STAMP, tfa.EXP_NAME, [])[0]
        root4 = layout.unpack(mf2, os.path.join(SCRATCH, "test_unpacked_gz"))[0]
        now = contents(root)        # the answers pass saved records the warm store did not hold
        check(contents(root4) == now and plain.items() <= now.items() and gz_state(root4)[1:] == (0, 0),
              f"a pack of the compressed store unpacks to the same content ({len(now)} files)")
        du = lambda d: sum(os.path.getsize(os.path.join(d, f)) for f in os.listdir(d))
        print(f"       archives: plain store {du(os.path.dirname(mf)) / 1e6:.1f} MB, compressed store {du(os.path.dirname(mf2)) / 1e6:.1f} MB")

        print("grid")
        g = sweep.grid()
        check(len(g) == 144 and len(sweep.groups()) == 18 and all(p["mt"] > 0 for p in g) and sweep.MT == compute.MT_GRID
              and compute.MT_VALUES == [0.0] + compute.MT_GRID, "sweep.grid(): 144 builds in 18 groups, none at m_T = 0")
        check(len(off) == 24 and all("_m0_" in o for o in off), "the fixture store holds 24 builds outside it, all at m_T = 0")

        print("drop")
        on = {n: c for n, c in contents(root).items() if not any(f"cache/{o}/" in n.replace(os.sep, "/") for o in off)}
        ix0 = panels.index(store)
        log = []
        r = compress_store.run(root, dry=True, drop=True, out=log.append)
        check(sum("off the grid" in l for l in log) == 24 and all(os.path.isdir(os.path.join(cache, o)) for o in off),
              f"--drop-off-grid --dry-run lists the 24 builds ({r['dropped'] / 1e6:.1f} MB), deletes none")
        compress_store.run(root, drop=True, out=lambda s: None)
        check(not any(os.path.exists(os.path.join(cache, o)) for o in off) and contents(root) == on,
              "--drop-off-grid: their folders deleted, every other file as it was")
        log = []
        layout.prune(store, True, log)
        gone = sum(int(l.split()[1]) for l in log if "clade build that is gone" in l)
        check(gone == 24 * 15 + 1, f"layout prune: {gone} saved records keyed on those builds deleted "
                                   f"(15 a build as warmed, and the p3b the answers pass saved at m_T = 0)")
        left = warm_panels.plan(store, warm_panels.KINDS, missing=True)[1]
        by = collections.Counter(k for k, _ in left)
        check(dict(by) == {"across_ci": 144, "across_size": 144},
              f"of the other 144 builds' records only across_ci and across_size have new keys: {dict(by)}")
        loads, real = [], panels._load_builds
        panels._load_builds = lambda *a_: loads.append(a_) or real(*a_)
        warm_panels._init(store)
        t0 = time.time()
        try:
            errs = [e for e in (warm_panels._one(j)[3] for j in left) if e]
        finally:
            panels._load_builds = real
        dt = time.time() - t0
        check(not errs and not loads and absent(store) == 0,
              f"those {len(left)} made again in {dt:.1f} s from saved across_rows records: {len(loads)} builds read")
        ix = panels.index(store)
        check(len(ix["builds"]) == 144 and ix["mt_values"] == compute.MT_GRID and ix0["mt_values"] == compute.MT_VALUES,
              f"panels.index: 144 builds, mt_values {ix['mt_values']} (with the builds at 0: {ix0['mt_values']})")
        a_, sz = panels.across(store, dict(tfa.OP)), panels.across_size(store, dict(tfa.OP))
        check(a_["values"] == compute.MT_GRID == a_["values_full"] and a_["values_missing"] == [],
              "across: the six values of the grid, none reported missing")
        check(sz["ref_m"] == 0.001, "across_size: ref_m, the reference of kept_pct, is now m_T = 0.001 (it was 0)")
        try:
            panels.panel(store, dict(tfa.ALT, n="1"))
            raised = None
        except FileNotFoundError as e:
            raised = e
        check(raised is not None, f"a panel asked at m_T = 0 raises FileNotFoundError ({raised})")
    finally:
        shutil.rmtree(tfa.SCRATCH, ignore_errors=True)
        if not a.keep:
            shutil.rmtree(SCRATCH, ignore_errors=True)
    print(f"\n{ok} passed, {fail} failed")
    return 1 if fail else 0


if __name__ == "__main__":
    sys.exit(main())
