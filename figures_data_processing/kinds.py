"""The record-kind registry: per kind of saved record, the function that
computes it (`entry`), the record kinds it reads (`inputs`), the function that
gives those by content for one request (`reads`) and the names left out of its
code digest.

    digests()            {kind: codehash.closure_digest(entry, outside(kind))}
    version(kind)        the ledgered version of that digest, else dev-<digest>
    inputs(kind, ...)    {name: content digest} of what one record reads
    fixture_run(kind)    the fixture recomputation versions.prove_with needs

An entry is a top-level function called with (store or Experiment, *parts), so
every argument that can move its result is in the key. records.py keys a
record on kind, version, parts and inputs.

Derived values (views.py) are in no closure: no entry reaches a function of
views.py, which test_record_keys.py and test_import_rules.py hold.
"""
import functools
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
for _p in (ROOT, os.path.join(HERE, "prep"), HERE):
    if _p not in sys.path:
        sys.path.insert(0, _p)

import codehash as ch
import storefile as sf
import compute
import clades
import explore
import export_clade_explorer
import export_transmissions
import outbreaks
import panels

import versions

# Outside every digest: where a record is kept, how its key is made, which
# experiment it belongs to -- never what it holds. A bare name matches a global
# of that name in any repository file, `module.name` an attribute read through it.
OUTSIDE = {
    "_memo": "panels' door to records.py",
    "_xmemo": "explore's door to records.py",
    "explore._xmemo": "the same, from outbreaks and clades",
    "records": "the reader and writer of saved records",
    "kinds": "this registry",
    "versions": "the ledger",
    "_content": "key-making: a saved record's content digest",
    "_build_content": "key-making: a clade build's content digest",
    "_tx_content": "key-making: the transmission table's content digest",
    "run_contents": "key-making: the per-seed export's content digests",
    "panel_content": "key-making: an explore_panel record's content digest",
    "_panel_content": "the same, from outbreaks",
    **{n: "key-making: a kind's inputs by content" for n in (
        "_in_build", "_in_build_tx", "_in_tx", "_in_across", "_in_runs", "_in_panel",
        "_in_run", "_in_scenario")},
    "dump_atomic": "atomic file write (exports)",
    "sf": "storefile: a store file's content, compressed on disk or plain",
    "code_hash": "the clade build's directory token",
    "compute.code_hash": "the same, through compute",
    "TAG": "record kind's name (clades)",
    "COUNTS_TAG": "record kind's name (clades)",
    "ch": "codehash: digest functions",
    "clean_params": "request parser; its output is the key's parts",
    "read_mf": "request parser",
    "read_params": "request parser (explore)",
    "explore.read_params": "the same, from outbreaks",
    "read_rules": "request parser (outbreaks)",
    "_read": "request parser (clades)",
    "_build_dir": "location of a clade build",
    "compute.params_key": "location: a clade build's folder name",
    "ssod_for": "location: a simulation's output folder",
    "compute.ssod_for": "the same, through compute",
    "one_sod": "location: a scenario's output folder",
    "dm": "simplicity.dir_manager: folder layout",
    "_data_dir": "location: Data/, from the working directory",
}

KINDS = {
    "clade_build": dict(entry=compute._one, inputs=()),
    "daily": dict(entry=panels._daily_build, inputs=()),
    "anchors": dict(entry=explore._run_meta_build, inputs=()),
    "transmission_table": dict(entry=export_transmissions._one, inputs=()),
    "per_seed_export": dict(entry=export_clade_explorer._export_seed, inputs=()),
    "p1": dict(entry=panels.panel1, inputs=("clade_build",), reads=panels._in_build),
    "p1c": dict(entry=panels.panel1_clades, inputs=("clade_build",), reads=panels._in_build),
    "p1h": dict(entry=panels.panel1_hosts, inputs=("clade_build", "transmission_table"),
                reads=panels._in_build_tx),
    "p2": dict(entry=panels.panel2, inputs=("transmission_table",), reads=panels._in_tx),
    "p3": dict(entry=panels.panel3, inputs=("clade_build",), reads=panels._in_build),
    "p3b": dict(entry=panels.panel3_breakouts, inputs=("clade_build",), reads=panels._in_build),
    # one per clade build; the across answer is a derived value over them (panels.across)
    "across_rows": dict(entry=panels.across_rows, inputs=("clade_build",), reads=panels._in_build),
    "across_ci": dict(entry=panels._across_ci, inputs=("across_rows",), reads=panels._in_across),
    "across_size": dict(entry=panels._across_size, inputs=("across_rows",), reads=panels._in_across),
    # the seed list is in the key as the inputs' names
    "explore_panel": dict(entry=explore._panel_build, inputs=("daily", "anchors"), reads=explore._in_runs,
                          outside={"panels._daily_series": "input record kind daily",
                                   "run_meta": "input record kind anchors"}),
    "outbreak_grid": dict(entry=outbreaks._grid_build, inputs=("explore_panel",), reads=outbreaks._in_panel,
                          outside={"explore.explore_panel": "input record kind explore_panel"}),
    "outbreaks": dict(entry=outbreaks._outbreaks_build, inputs=("explore_panel",), reads=outbreaks._in_panel,
                      outside={"explore.explore_panel": "input record kind explore_panel"}),
    "run_clades": dict(entry=clades._run_answer, inputs=("per_seed_export",), reads=clades._in_run),
    "clade_counts": dict(entry=clades._counts_build, inputs=("per_seed_export",), reads=clades._in_scenario),
}


def outside(kind):
    return tuple(sorted(set(OUTSIDE) | set(KINDS[kind].get("outside", {}))))


def digest(kind):
    return ch.closure_digest(KINDS[kind]["entry"], outside(kind))


def names(kind, bare=False):
    """The closure's keys; bare: without `outside`."""
    return ch.closure_names(KINDS[kind]["entry"], () if bare else outside(kind))


def digests():
    return {k: digest(k) for k in KINDS}


@functools.lru_cache(maxsize=None)
def code(kind):
    """digest(kind), computed once per process: what the doors key and stamp with."""
    return digest(kind)


def version(kind):
    """The kind's version for a key: ledgered, else dev-<digest>."""
    return versions.version_of(kind, code(kind), _ledger())


@functools.lru_cache(maxsize=1)
def _ledger():
    return versions.load()


def token(kind):
    """The version as a file-name token: v<n>, or dev-<digest>."""
    v = version(kind)
    return v if v.startswith("dev-") else f"v{v}"


def entry(kind):
    """The kind's entry as its module holds it now."""
    e = KINDS[kind]["entry"]
    return getattr(sys.modules[e.__module__], e.__name__)


def inputs(kind, where, parts):
    """{name: content digest} of the records one record of `kind` at `parts` reads."""
    r = KINDS[kind].get("reads")
    return getattr(sys.modules[r.__module__], r.__name__)(where, *parts) if r else {}


# ------------------------------------------------------------------ the fixture proof
# The reference: per kind, the content digest of each of its records on the
# fixture as the ledgered code computed them, and the digest of each closure
# member of that code. Written by `versions.py prove --init` and by each proof.
REFERENCE = os.path.join(HERE, "test_reference_refactor", "_record_digests.json")
SCRATCH = "test_fixture_run"
EXPORTS = ("clade_build", "transmission_table", "per_seed_export")
SCOPE = ["systemd-run", "--user", "--scope", "-q", "-p", "MemoryMax=2G"]


def members(kind):
    """{closure key: digest of its behaviour string} for the kind's code now."""
    import hashlib
    out, _ = ch._closure(KINDS[kind]["entry"], outside(kind))
    return {k: hashlib.sha256(s.encode()).hexdigest()[:12] for k, s in sorted(out.items())}


def _ran(key, behaviour, called):
    """A function or class ran if one of its code objects was called; a module
    constant if a function that ran names it (by `id=` or `attr=` in its dump)."""
    if key in called:
        return True
    if not behaviour[key].startswith(("= ", "state ")):
        return False
    name = key.split(":", 1)[1]
    return any(f"id='{name}'" in behaviour[c] or f"attr='{name}'" in behaviour[c]
               for c in called if c in behaviour)


def fixture_pass(report=None):
    """Every record kind computed on the fixture, in a process of its own under
    a 2 GB scope: {kind: {"records": {identity: {content, key, inputs}}, "called": [closure keys]}}.
    The scratch store is deleted after; `report` keeps the JSON there."""
    import json
    import shutil
    import subprocess
    import test_fixture_answers as tfa
    if not os.path.isdir(tfa.STORE_ROOT):
        raise FileNotFoundError(f"no fixture store at {tfa.STORE_ROOT}: "
                                f"python -I figures_data_processing/make_test_refactor_fixture.py")
    dest = os.path.join(tfa.FIXTURE, SCRATCH)
    out = report or os.path.join(dest, "test_fixture_run_report.json")
    try:
        store = tfa.scratch_copy(os.path.join(dest, "test_store"), memos=False)
        env = dict(os.environ, SIMPLICITY_SMOKE="1", SIMPLICITY_EXPERIMENT_SETTINGS=tfa.SETTINGS)
        scope = SCOPE if shutil.which("systemd-run") else []
        subprocess.run(scope + [sys.executable, "-I", os.path.abspath(__file__), "--fixture-pass", store, out],
                       cwd=ROOT, env=env, check=True)
        with open(out) as fh:
            return json.load(fh)
    finally:
        shutil.rmtree(dest, ignore_errors=True)


def _body(o):
    import json
    return json.dumps(o, sort_keys=True, separators=(",", ":"), default=repr)


def _fixture_pass_here(store, out):
    """In its own process: tfa.queries() on `store` with each kind's entry
    recorded, then the three export kinds on every fixture simulation and every
    clade-build group of the grid. In-process caches (lru_cache) are emptied
    before each entry, so what an entry reaches runs under it. The clades
    queries run a second time on the store as an export from before v2.6.8
    left it (runs/index.json without phi and end), where run_index reads the
    transmission table."""
    import hashlib
    import json
    import tempfile
    import test_fixture_answers as tfa
    import layout
    import records
    import sweep
    import simplicity.dir_manager as dm
    from _scenarios import one_sod
    os.chdir(ROOT)
    store_abs = os.path.abspath(store)
    rep = {k: dict(records={}, called=set()) for k in KINDS}
    stack = []

    def prof(frame, event, arg):
        if event == "call":
            stack[-1][1].add(frame.f_code)

    def run(kind, fn):
        stack.append((kind, set()))
        if len(stack) == 1:
            sys.setprofile(prof)
        try:
            res = fn()
        finally:
            k, codes = stack.pop()
            if stack:
                stack[-1][1].update(codes)
            else:
                sys.setprofile(None)
            rep[k]["called"] |= {x for x in map(ch._code_key, codes) if x}
        return res

    def norm(s):
        return s.replace(store_abs, "<store>").replace(ROOT, "<root>")

    def put(kind, ident, body, extra=None):
        rep[kind]["records"][norm(_body(ident))] = dict(
            content=hashlib.sha256(norm(body).encode()).hexdigest(), **(extra or {}))

    real = entry

    def recorded(kind):
        fn = real(kind)

        def call(where, *parts):
            for m in (panels, explore, outbreaks, clades):
                for v in list(vars(m).values()):
                    if callable(getattr(v, "cache_clear", None)):
                        v.cache_clear()
            res = run(kind, lambda: fn(where, *parts))
            data = json.loads(records._body(res))
            ins = inputs(kind, where, parts)
            put(kind, list(parts), records._body(data).decode(),
                dict(key=records.key(kind, version(kind), list(parts), ins), inputs=ins))
            return res
        return call
    def ask(mods=None):
        for name, mod, fn, q in tfa.queries():
            if mods and mod not in mods:
                continue
            f = getattr(__import__(mod), fn)
            try:
                f(store) if q is None else f(store, dict(q))
            except Exception:                                          # noqa: BLE001  pinned as raising
                pass
    globals()["entry"] = recorded
    try:
        ask()
        f = os.path.join(store, panels.RUNS_DIR, "index.json")
        with open(f) as fh:
            idx = json.load(fh)
        idx["seeds"] = [{k: v for k, v in s.items() if k not in ("phi", "end")} for s in idx["seeds"]]
        with open(f, "w") as fh:
            json.dump(idx, fh)
        d = layout.memo_dir(store, "run_clades")
        for n in os.listdir(d):
            if n.startswith(("run_clades_", "clade_counts_")):
                os.remove(os.path.join(d, n))
        ask(("clades",))
    finally:
        globals()["entry"] = real
    groups = {}
    sweep.with_mt(compute.MT_VALUES)        # every m_T the fixture store holds a build at, 0 included
    for b in sweep.grid():
        groups.setdefault((b["k"], b["mt"]), []).append(b)
    with tempfile.TemporaryDirectory(prefix="test_fixture_run_", dir=os.path.dirname(store_abs)) as tmp:
        for sc in tfa.SCEN:
            for ssod in dm.get_seeded_simulation_output_dirs(one_sod(tfa.EXP_NAME, sc, tfa.STAMP)):
                seed = os.path.basename(ssod)
                for (k, m), bs in sorted(groups.items()):
                    pairs = [(b["win"], b["prom"]) for b in bs]
                    sc_, sd, recs, err = run("clade_build", lambda: real("clade_build")((sc, ssod, bs[0], pairs)))
                    body = [sc_, sd, err, sorted(([list(wp), r] for wp, r in (recs or {}).items()), key=str)]
                    put("clade_build", [sc, seed, k, m], _body(body))
                put("transmission_table", [sc, seed],
                    _body(run("transmission_table", lambda: real("transmission_table")((sc, ssod)))))
                d = os.path.join(tmp, f"{sc}__{seed}")
                os.makedirs(d)
                res = run("per_seed_export", lambda: real("per_seed_export")((sc, ssod, d)))
                files = {}
                for p, _, fs in os.walk(d):
                    for n in fs:
                        files[os.path.relpath(os.path.join(p, n), d)] = sf.digest(os.path.join(p, n))[1]
                put("per_seed_export", [sc, seed], _body([res, sorted(files.items())]).replace(d, "<out>"))
    with open(out, "w") as fh:
        json.dump({k: dict(records=v["records"], called=sorted(v["called"])) for k, v in rep.items()}, fh)


def fixture_run(kind, report=None, reference_path=None):
    """What versions.prove_with needs for `kind`: (records as the ledgered code
    saved them, records now, every changed closure member ran, those that did not).

    Records are compared as {identity: content digest} over everything the
    fixture computes of the kind: every answer of test_fixture_answers.queries()
    for the saved-record kinds, every simulation (and every clade-build group)
    for the export kinds. "Ran" is at function granularity: a closure member
    whose digest differs from the reference's (or is new) must have been called
    while the kind was computed; a line inside a function that ran is taken as
    run. A kind whose inputs changed content is compared on the new inputs,
    so prove upstream kinds first; downstream ones then differ and open a
    version of their own."""
    import json
    rep = report or fixture_pass()
    with open(reference_path or REFERENCE) as fh:
        ref = json.load(fh)["kinds"]
    if kind not in ref:
        raise LookupError(f"{kind}: no reference in {REFERENCE} (versions.py prove --init)")
    got = rep[kind]
    if not got["records"]:
        raise RuntimeError(f"{kind}: never computed on the fixture")
    old = _body(ref[kind]["records"]).encode()
    new = _body({i: r["content"] for i, r in got["records"].items()}).encode()
    behaviour = ch._closure(KINDS[kind]["entry"], outside(kind))[0]
    now, then = members(kind), ref[kind]["members"]
    changed = [k for k in now if then.get(k) != now[k]]
    not_ran = sorted(k for k in changed if not _ran(k, behaviour, set(got["called"])))
    return old, new, not not_ran, not_ran


def write_reference(rep, which, path=None):
    """Store the fixture records of `which` kinds from pass `rep`, and their members now."""
    import json
    import versions
    path = path or REFERENCE
    ref = dict(kinds={})
    if os.path.exists(path):
        with open(path) as fh:
            ref = json.load(fh)
    for k in which:
        ref["kinds"][k] = dict(records={i: r["content"] for i, r in sorted(rep[k]["records"].items())},
                               members=members(k), python=versions.interpreter())
    tmp = f"{path}.{os.getpid()}.tmp"
    with open(tmp, "w") as fh:
        json.dump(ref, fh, indent=0, sort_keys=True)
        fh.write("\n")
    os.replace(tmp, path)


if __name__ == "__main__":
    if sys.argv[1:2] == ["--fixture-pass"]:
        import kinds                    # the module records.py imports, not __main__
        kinds._fixture_pass_here(*sys.argv[2:4])
