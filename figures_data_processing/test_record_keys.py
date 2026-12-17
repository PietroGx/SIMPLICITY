#!/usr/bin/env python3
"""Saved records are keyed by records.py: kind, the kind's version, the parts
and the content of what they read. On scratch copies of the refactoring fixture
(test_fixture_answers.py's store and requests), never on the fixture itself:

  refuse   records.cached_only() and a refusing gate, through both doors, on a
           store with no record: nothing computed, nothing written
  fresh    every request computed: each of the 16 kinds the doors save writes
           .rec files whose line 1 is complete and gives back the file's key;
           the three kinds the scripts write carry kind, version and the
           content digest of each file in their index
  again    the same store: no entry is called (and under cached_only)
  edits    a statement added to a function moves the keys of the kinds holding
           it in their closure and no other (the key recomputed from line 1)
  views    a statement added to any function of views.py moves no kind's digest
  same     the operating-point clade build recomputed by compute.py to the
           same content, and explore_panel recomputed under another version to
           the same content: no downstream key moves, nothing downstream computed
  changed  the transmission table, one file of the per-seed export, one clade
           build with other content: exactly the records downstream move
  tar      layout.pack then unpack: same files, same keys, nothing computed

Each pass over the requests is its own process, so no in-process cache answers
for a record.

    python -I figures_data_processing/test_record_keys.py [--keep]
"""
import argparse, collections, contextlib, hashlib, io, json, os, shutil, subprocess, sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path[:0] = [HERE, ROOT]
import test_fixture_answers as tfa                                # noqa: E402
import versions                                                   # noqa: E402
import storefile as sf                                             # noqa: E402

SCRATCH = os.path.join(tfa.FIXTURE, "test_record_keys_scratch")
os.environ.update(SIMPLICITY_SMOKE="1", SIMPLICITY_EXPERIMENT_SETTINGS=tfa.SETTINGS)
PY = sys.executable
LINE1 = ("kind", "version", "code", "parts", "inputs", "content", "experiment", "package", "git", "libs", "host", "time")
DOOR_KINDS = ("daily", "anchors", "p1", "p1c", "p1h", "p2", "p3", "p3b", "across_rows", "across_ci", "across_size",
              "explore_panel", "outbreak_grid", "outbreaks", "run_clades", "clade_counts")
BY_EXPERIMENT = ("daily", "anchors", "explore_panel")             # their entry takes the Experiment
BUILD_READERS = {"p1", "p1c", "p1h", "p3", "p3b", "across_rows"}
# (module, function) -> the kinds whose keys a statement added there moves
EDITS = {("panels", "panel2"): {"p2"}, ("clades", "clade_names"): {"run_clades"},
         ("outbreaks", "grid_of"): {"outbreak_grid"}, ("explore", "_panel_build"): {"explore_panel"},
         ("panels", "across_rows"): {"across_rows"}, ("panels", "_across_of"): {"across_ci", "across_size"},
         ("compute", "_one"): {"clade_build"}, ("compute", "tem_trunc"): {"clade_build", "daily"},
         ("detection", "detect"): {"explore_panel"}, ("panels", "across"): set(), ("panels", "run_daily"): set(),
         ("explore", "explore"): set(),
         ("panels", "_boot"): {"across_ci", "outbreak_grid", "outbreaks", "p1", "p1h", "p2", "p3"},
         ("panels", "index"): set(), ("panels", "_memo"): set(), ("explore", "_xmemo"): set(),
         ("panels", "_in_build"): set(), ("records", "fetch"): set(), ("layout", "prune"): set()}
ok = fail = 0


def check(cond, what):
    global ok, fail
    ok, fail = ok + bool(cond), fail + (not cond)
    print(f"  {'ok  ' if cond else 'FAIL'} {what}", flush=True)


def count_entries():
    """Every kind's entry counted from here on: {kind: calls}."""
    import kinds
    calls, real = collections.Counter(), kinds.entry

    def entry(kind):
        e = real(kind)

        def counted(*a, **k):
            calls[kind] += 1
            return e(*a, **k)
        return counted
    kinds.entry = entry
    return calls


# ------------------------------------------------------------------ one pass, in its own process

def one_pass(store, out, only, edit, cached_only):
    os.chdir(ROOT)
    import importlib
    import kinds, records, test_kinds as tk
    calls = count_entries()
    res = {}
    with (tk.edited(*edit.split(":"), "code") if edit else contextlib.nullcontext()), \
            (records.cached_only() if cached_only else contextlib.nullcontext()):
        kinds.code.cache_clear()
        for name, mod, fn, q in tfa.queries():
            if only and not any(name.startswith(x) for x in only):
                continue
            f = getattr(importlib.import_module(mod), fn)
            try:
                ans = json.loads(json.dumps(f(store) if q is None else f(store, dict(q))))
                if isinstance(ans, dict):
                    ans.pop("cached", None)
            except Exception as exc:                                # noqa: BLE001
                ans = {"raises": type(exc).__name__, "message": str(exc)}
            res[name] = json.dumps(ans, sort_keys=True).replace(os.path.abspath(store), "<store>")
        versions = {k: kinds.version(k) for k in kinds.KINDS}
    with open(out, "w") as fh:
        json.dump(dict(answers=res, calls=calls, versions=versions, write_fails=records.WRITE_FAILS), fh)


def run(label, store, only=(), edit=None, cached=False):
    out = os.path.join(SCRATCH, f"test_pass_{label}.json")
    cmd = [PY, "-I", os.path.abspath(__file__), "--pass", store, out] + (["--only", *only] if only else []) \
        + (["--edit", edit] if edit else []) + (["--cached-only"] if cached else [])
    subprocess.run(cmd, cwd=ROOT, check=True)
    with open(out) as fh:
        return json.load(fh)


# ------------------------------------------------------------------ the store's records

def recs(store):
    """{path relative to the store's root: line 1} of every saved record."""
    import layout
    root = layout.root_of(store)
    out = {}
    for d, _, fs in os.walk(root):
        for f in fs:
            if f.endswith(".rec"):
                with sf.reader(os.path.join(d, f)) as fh:
                    out[os.path.relpath(os.path.join(d, f), root)] = json.loads(fh.readline())
    return out


def name_key(rel):
    return os.path.basename(rel)[:-len(".rec")].rsplit("_", 1)[1]


def keys_now(store, rr):
    """{rel: the key the store gives that record's kind and parts today}."""
    import records
    from experiment import Experiment
    exp = Experiment.of(store)
    return {rel: records.key_of(exp if p["kind"] in BY_EXPERIMENT else store, p["kind"], p["parts"])[0]
            for rel, p in rr.items()}


def copy_of(src_store, name):
    """A copy of a scratch store's whole root, records included; its store path."""
    import layout
    dst = os.path.join(SCRATCH, name, tfa.TAG)
    shutil.copytree(layout.root_of(src_store), dst)
    return os.path.join(dst, "exploration")


def sha(f):
    """sha256 of the file's content, compressed on disk or not."""
    return sf.digest(f)[1]


def rewrite(f, change):
    """A JSON file changed and written as its writer writes it; the new content digest."""
    from prep.atomic_json import dump_atomic
    j = sf.load(f)
    change(j)
    return dump_atomic(j, f)


def moved(store, rr, calls):
    n0 = sum(calls.values())
    now = keys_now(store, rr)
    return {rel for rel in rr if now[rel] != name_key(rel)}, sum(calls.values()) - n0


# ------------------------------------------------------------------ the checks

def refuse(bare, calls):
    print("refuse (a store with no record):")
    import explore, panels, records

    class Refused(Exception):
        pass

    def gate():
        raise Refused()

    def raised(fn, cached_only=False):
        try:
            with (records.cached_only() if cached_only else contextlib.nullcontext()):
                fn()
        except Exception as exc:                                    # noqa: BLE001
            return type(exc)
        return None
    p2 = lambda g: panels._memo(bare, "p2", [True], g)
    cc = lambda g: explore._xmemo(bare, "clade_counts", ["SOT", 7, 0.01], (), g)
    check(raised(lambda: p2(None), True) is records.NotCached and raised(lambda: cc(None), True) is records.NotCached,
          "records.cached_only(): panels._memo and explore._xmemo raise records.NotCached on a miss")
    check(raised(lambda: p2(gate)) is Refused and raised(lambda: cc(gate)) is Refused,
          "a refusing last positional argument (the suite's wrapper): both doors raise it")
    r = run("refuse", bare, cached=True)
    nc = [n for n, a in r["answers"].items() if '"raises": "NotCached"' in a]
    doors = {n.split("__")[0] for n in nc}
    check({"panel", "across", "across_ci", "across_size", "run_daily", "explore", "explore_panel", "outbreaks",
           "outbreak_grid", "run_clades", "clade_counts"} <= doors,
          f"cached_only over the requests: {len(nc)}/{len(r['answers'])} raise NotCached ({len(doors)} functions)")
    check(not r["calls"] and not calls and not recs(bare), "no entry called, no record written")


def provenance(bare, fresh):
    print("fresh (every kind's records):")
    import kinds, records
    rr = recs(bare)
    by = collections.Counter(p["kind"] for p in rr.values())
    check(set(by) == set(DOOR_KINDS) and set(fresh["calls"]) == set(DOOR_KINDS) and not fresh["write_fails"],
          f"all 16 kinds the doors save wrote records: {dict(sorted(by.items()))}")
    check(all(fresh["calls"][k] == by[k] for k in DOOR_KINDS), "one entry call per record")
    bad = collections.Counter()
    now = keys_now(bare, rr)
    for rel, p in rr.items():
        kind, k = p["kind"], name_key(rel)
        want = set(kinds.KINDS[kind].get("inputs") or ())
        data = records.load(bare, kind, k)                          # raises unless line 2 is line 1's content
        bad["line 1 incomplete"] += not (set(LINE1) <= set(p) and all(p[x] is not None for x in LINE1)
                                         and p["experiment"] == dict(name=tfa.EXP_NAME, stamp=tfa.STAMP)
                                         and p["package"] and p["libs"] and p["host"])
        bad["file name"] += not os.path.basename(rel).startswith(kind + "_")
        bad["version or code"] += not (p["version"] == kinds.version(kind) == versions.version_of(kind, p["code"])
                                       and p["code"] == kinds.code(kind))
        bad["key from line 1"] += records.key(kind, p["version"], p["parts"], p["inputs"]) != k
        bad["key from the store"] += now[rel] != k
        bad["inputs"] += not ({n.split(":")[0] for n in p["inputs"]} == want
                              and all(isinstance(v, str) and len(v) == 64 for v in p["inputs"].values()))
        bad["cached saved"] += isinstance(data, dict) and "cached" in data
        bad["mf saved"] += kind in ("outbreaks", "outbreak_grid") and ("mf" in json.dumps(p["parts"])
                                                                        or "mf" in (data.get("rules") or {}))
    for what in ("line 1 incomplete", "file name", "version or code", "key from line 1", "key from the store",
                 "inputs", "cached saved", "mf saved"):
        check(not bad[what], f"{len(rr)} records, {what}: {bad[what]} bad")
    check('"mf"' in fresh["answers"]["outbreaks__page"] and '"mf"' in fresh["answers"]["outbreak_grid__page"],
          "mf is in the served outbreaks and outbreak_grid rules, added when served")
    ex = next(p for p in rr.values() if p["kind"] == "p1h")
    print("    a line 1:", json.dumps({k: v for k, v in ex.items() if k != "libs"})[:420])

    import glob
    idx = lambda f: json.load(open(f))
    builds = sorted(glob.glob(os.path.join(bare, "cache", "*__*", "index.json")))
    nb = sum(i.get("kind") == "clade_build" and i.get("version") == kinds.version("clade_build")
             and set(i["seeds"]) == set(i["scenarios"])
             and i["content"] == {f"clades_{s}.json": sha(os.path.join(os.path.dirname(f), f"clades_{s}.json"))
                                  for s in i["scenarios"]}
             and os.path.dirname(f).endswith("__" + kinds.token("clade_build"))
             for f, i in ((f, idx(f)) for f in builds))
    check(nb == len(builds) > 0, f"clade_build: kind, version, seeds and each scenario file's content digest "
                                 f"in index.json, the folder named by the version: {nb}/{len(builds)} builds")
    t = idx(os.path.join(bare, "tx", "index.json"))
    check(t.get("kind") == "transmission_table" and t.get("version") == kinds.version("transmission_table")
          and t["content"] == {f"tx_{s}.json": sha(os.path.join(bare, "tx", f"tx_{s}.json")) for s in t["scenarios"]}
          and set(t["seeds"]) == set(t["scenarios"]), "transmission_table: the same in tx/index.json")
    r = idx(os.path.join(bare, "runs", "index.json"))
    check(r.get("kind") == "per_seed_export" and r.get("version") == kinds.version("per_seed_export")
          and len(r["seeds"]) == 10
          and all(s["content"] == sha(os.path.join(bare, "runs", f"{s['tag']}.json")) for s in r["seeds"]),
          "per_seed_export: kind, version and each run file's content digest in runs/index.json")
    return rr


def again(bare, fresh, rr):
    print("again (the same store):")
    a = run("again", bare)
    check(not a["calls"] and a["answers"] == fresh["answers"],
          f"second pass: {sum(a['calls'].values())} entry calls, {len(a['answers'])} answers equal")
    h = run("hit", bare, cached=True)
    check(not h["calls"] and h["answers"] == fresh["answers"], "and under cached_only: every answer served")
    check(set(recs(bare)) == set(rr), "no record added")


def edits(rr):
    print("edits (a statement added, as codehash sees it; keys recomputed from line 1):")
    import kinds, records, test_kinds as tk
    base = kinds.digests()
    key = lambda p: records.key(p["kind"], kinds.version(p["kind"]), p["parts"], p["inputs"])
    for (mod, name), want in EDITS.items():
        with tk.edited(mod, name, "code"):
            kinds.code.cache_clear()
            d = kinds.digests()
            mv = {p["kind"] for rel, p in rr.items() if key(p) != name_key(rel)}
            kept = sum(key(p) == name_key(rel) for rel, p in rr.items() if p["kind"] not in want)
        kinds.code.cache_clear()
        check({k for k in base if d[k] != base[k]} == want and mv == want & set(DOOR_KINDS)
              and kept == sum(p["kind"] not in want for p in rr.values()),
              f"{mod}.{name}: moves {sorted(want) or 'no kind'}; {kept} keys of the other kinds unmoved")
    check(all(key(p) == name_key(rel) for rel, p in rr.items()), "edits undone: every key as on disk")


def views_edits():
    print("views (derived values are in no closure):")
    import ast
    import kinds, views, test_kinds as tk
    base = kinds.digests()
    with open(views.__file__) as fh:
        names = [n.name for n in ast.parse(fh.read()).body if isinstance(n, ast.FunctionDef)]
    moved = {}
    for name in names:
        with tk.edited("views", name, "code"):
            d = kinds.digests()
        mv = sorted(k for k in base if d[k] != base[k])
        if mv:
            moved[name] = mv
    check(len(names) >= 15 and not moved, f"a statement added to each of the {len(names)} functions of views.py: "
          f"no kind's digest moves" + (f"; MOVED {moved}" if moved else ""))
    held = sorted(n for k in kinds.KINDS for n in kinds.names(k) if "/views.py:" in n)
    check(not held, "no kind's closure holds a name of views.py" + (f"; HELD {held}" if held else ""))
    check(kinds.digests() == base, "digests back to the original after the edits")


def same(bare, fresh, rr):
    print("same (inputs recomputed to the same content):")
    import panels
    store = copy_of(bare, "test_same")
    p = panels.clean_params(dict(tfa.OP))
    d = panels._build_dir(store, p)
    new = os.path.join(SCRATCH, "test_rebuild_cache")
    subprocess.run([PY, "-I", os.path.join(HERE, "compute.py"), "--exp-num", tfa.STAMP, "--exp-name", tfa.EXP_NAME,
                    "--out", new, "--seeds", "2", "--procs", "1"], cwd=ROOT, check=True,
                   stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    nd = os.path.join(new, os.path.basename(d))
    check(os.path.isdir(nd), f"compute.py wrote {os.path.basename(d)} again")
    before = panels._build_content(bare, p)
    old_t = os.path.getmtime(os.path.join(d, "index.json"))
    shutil.rmtree(d)
    shutil.move(nd, d)
    check(panels._build_content(store, p) == before and os.path.getmtime(os.path.join(d, "index.json")) != old_t,
          f"the recomputed build has the same content digest {before[:12]} and another file time")
    r = run("same_build", store)
    check(not r["calls"] and r["answers"] == fresh["answers"] and set(recs(store)) == set(rr),
          f"every answer on it: {sum(r['calls'].values())} entry calls, no key moved, answers equal")

    r = run("same_panel", store, only=["outbreak"], edit="explore:_panel_build")
    r2 = recs(store)
    new_ep = {rel: q for rel, q in r2.items() if rel not in rr}
    check(set(r["calls"]) == {"explore_panel"} and {q["kind"] for q in new_ep.values()} == {"explore_panel"}
          and r["versions"]["explore_panel"] != fresh["versions"]["explore_panel"],
          f"explore_panel at another version ({r['versions']['explore_panel']}): {r['calls']['explore_panel']} "
          f"recomputed, {len(new_ep)} new records, no outbreaks or outbreak_grid entry called")
    old = {q["content"] for q in rr.values() if q["kind"] == "explore_panel"}
    check({q["content"] for q in new_ep.values()} <= old and all(r["answers"][n] == fresh["answers"][n] for n in r["answers"])
          and len(r["answers"]) > 15,
          f"their content is the old records', so the {len(r['answers'])} outbreaks answers are served from the old keys")
    shutil.rmtree(os.path.dirname(os.path.dirname(store)))
    shutil.rmtree(new, ignore_errors=True)


def changed(bare, rr, calls):
    print("changed (an input with other content):")
    import panels
    kinds_of = lambda rels: {rr[r]["kind"] for r in rels}
    reads = lambda digest: {rel for rel, p in rr.items() if digest in p["inputs"].values()}

    store = copy_of(bare, "test_changed_tx")
    old = panels._tx_content(bare)
    c = rewrite(os.path.join(store, "tx", "tx_SOT.json"), lambda j: j["runs"][0].update(n_long=j["runs"][0]["n_long"] + 1))
    rewrite(os.path.join(store, "tx", "index.json"), lambda j: j["content"].update({"tx_SOT.json": c}))
    mv, n = moved(store, rr, calls)
    check(mv == reads(old) and kinds_of(mv) == {"p2", "p1h"} and n == 0,
          f"transmission table: {len(mv)} keys move, all of p2 and p1h and no other; {len(rr) - len(mv)} unmoved")
    shutil.rmtree(os.path.dirname(os.path.dirname(store)))

    store = copy_of(bare, "test_changed_run")
    f = os.path.join(store, "runs", "SOT__seed_0000.json")
    old = sha(f)
    sf.write(f, sf.read(f) + b"\n")
    rewrite(os.path.join(store, "runs", "index.json"),
            lambda j: [s.update(content=sha(f)) for s in j["seeds"] if s["tag"] == "SOT__seed_0000"])
    mv, n = moved(store, rr, calls)
    want = {rel for rel, p in rr.items() if (p["kind"] == "run_clades" and p["parts"][:2] == ["SOT", 0])
            or (p["kind"] == "clade_counts" and p["parts"][0] == "SOT")}
    check(mv == reads(old) == want and n == 0,
          f"one run file of the per-seed export: {len(mv)} keys move, that run's run_clades and its scenario's "
          f"clade_counts; {len(rr) - len(mv)} unmoved")
    shutil.rmtree(os.path.dirname(os.path.dirname(store)))

    store = copy_of(bare, "test_changed_build")
    p = panels.clean_params(dict(tfa.OP))
    d, old = panels._build_dir(store, p), panels._build_content(bare, p)
    c = rewrite(os.path.join(d, "clades_SOT.json"), lambda j: [c.update(nlin=c["nlin"] + 1) for r in j["runs"] for c in r["clades"]])
    rewrite(os.path.join(d, "index.json"), lambda j: j["content"].update({"clades_SOT.json": c}))
    mv, n = moved(store, rr, calls)
    direct = reads(old)
    rows = {rr[r]["content"] for r in direct if rr[r]["kind"] == "across_rows"}
    second = {rel for rel, q in rr.items() if rows & set(q["inputs"].values())}
    if mv != direct | second:
        print("    moved, not expected:", sorted(mv - direct - second), "expected, not moved:", sorted((direct | second) - mv))
    check(mv == direct | second and kinds_of(direct) == BUILD_READERS
          and kinds_of(second) == {"across_ci", "across_size"},
          f"one clade build (SOT's clade sizes): {len(direct)} keys of its readers move ({sorted(kinds_of(direct))}) "
          f"and {len(second)} of across_ci and across_size, which read its across_rows record; "
          f"{len(rr) - len(mv)} unmoved; across_rows recomputed {n}x to find its new content")
    shutil.rmtree(os.path.dirname(os.path.dirname(store)))


def tar(bare, fresh, rr):
    print("tar (layout.pack, layout.unpack):")
    import kinds, layout
    base, out, base2 = os.path.dirname(layout.root_of(bare)), os.path.join(SCRATCH, "test_export"), \
        os.path.join(SCRATCH, "test_unpacked")
    with contextlib.redirect_stdout(io.StringIO()):
        h, dest, made = layout.pack(base, tfa.STAMP, tfa.EXP_NAME, out)
        mf, _ = layout.manifest(h, dest, made, tfa.STAMP, tfa.EXP_NAME, [])
        root2, _, _ = layout.unpack(mf, base2)
    store2 = os.path.join(root2, "exploration")
    r2 = recs(store2)
    check(h == kinds.token("clade_build") and all(f"_{h}_" in os.path.basename(p) for _, p, _ in made),
          f"packed at the clade build's version token {h}: {len(made)} archives")
    check(r2 == rr, f"the same {len(r2)} record files, line 1 unchanged")
    now = keys_now(store2, r2)
    check(all(now[rel] == name_key(rel) for rel in r2), "the unpacked store gives every record its key")
    r = run("unpacked", store2, cached=True)
    check(not r["calls"] and r["answers"] == fresh["answers"], "every answer served from it, nothing computed")


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--keep", action="store_true", help="keep the scratch stores")
    ap.add_argument("--pass", dest="pass_", nargs=2, help=argparse.SUPPRESS)
    ap.add_argument("--only", nargs="*", default=None, help=argparse.SUPPRESS)
    ap.add_argument("--edit", default=None, help=argparse.SUPPRESS)
    ap.add_argument("--cached-only", action="store_true", help=argparse.SUPPRESS)
    a = ap.parse_args()
    if a.pass_:
        return one_pass(*a.pass_, a.only, a.edit, a.cached_only)
    if not os.path.isdir(tfa.STORE_ROOT):
        sys.exit(f"no fixture store at {tfa.STORE_ROOT}: python -I figures_data_processing/make_test_refactor_fixture.py")
    os.chdir(ROOT)
    shutil.rmtree(SCRATCH, ignore_errors=True)
    os.makedirs(SCRATCH)
    try:
        bare = tfa.scratch_copy(os.path.join(SCRATCH, "test_bare"), memos=False)
        calls = count_entries()
        refuse(bare, calls)
        print("  pass fresh ...", flush=True)
        fresh = run("fresh", bare)
        rr = provenance(bare, fresh)
        again(bare, fresh, rr)
        edits(rr)
        views_edits()
        same(bare, fresh, rr)
        changed(bare, rr, calls)
        tar(bare, fresh, rr)
    finally:
        if not a.keep:
            shutil.rmtree(SCRATCH, ignore_errors=True)
    print(f"\n{ok} ok, {fail} failed")
    sys.exit(1 if fail else 0)


if __name__ == "__main__":
    main()
