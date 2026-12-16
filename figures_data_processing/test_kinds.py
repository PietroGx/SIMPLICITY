"""kinds.py against today's code.

  declared   each kind's closure (without `outside`) holds every name of the
             list declared for it by hand until v2.7.17 (DECLARED, frozen here
             when the lists were retired), or the name belongs to an input
             kind's closure, or it is a request-side function that asks the
             door. What the closure adds over the list is printed.
  tripwire   every answer of test_fixture_answers.queries() computed on a
             scratch copy of the fixture store without saved records, each
             kind's entry run under codehash.called_functions; the clade build, the
             transmission table and the per-seed export run directly on every
             fixture simulation. Every repository function called must be in the
             kind's static closure, outside by name, or under an outside function.
  synthetic  an edit (in the parsed tree, not on disk) to every top-level
             function of the figure modules outside every closure moves no
             digest; the same edit to one inside moves exactly the kinds that hold it.

    python -I figures_data_processing/test_kinds.py [--no-tripwire]
"""
import argparse, ast, contextlib, importlib, json, os, shutil, subprocess, sys, time, types

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path[:0] = [ROOT, HERE]
import codehash as ch
import kinds

ok = fail = 0
SCRATCH_NAME = "test_kinds_scratch"
# The hand-declared dependency lists as at v2.7.17 (panels.MEMO_DEPS with @across
# resolved, the _xmemo deps, outbreaks.OWN_DEPS, clades.OWN_DEPS), less the
# key-making names v2.7.18 removed (values_on_disk, _file_id, _run_path). The
# across record kind became across_rows (one per clade build) and a derived
# value: across_the_set is across_rows and _across_of, _doubling_bins is
# _bin_counts and _bins_out.
_P = ("_load_builds", "_build_dir", "_prev", "_dur")
_ACROSS = ("across", "across_rows", "_across_of", "_load_builds", "_build_dir", "_bin_counts", "_bins_out",
           "_median_per_value", "_median")
_PANEL = ("_panel_build", "detect", "smooth", "episodes", "_peaks", "_slice", "_trunc", "_pre", "_cross",
          "pool", "_hosts_arr", "_run_meta_build", "_hosts_of")
DECLARED = {
    "p1": ("panels", ("panel1", "classes_for", "class_of", "_boot") + _P),
    "p1c": ("panels", ("panel1_clades",) + _P),
    "p3b": ("panels", ("panel3_breakouts",) + _P),
    "p1h": ("panels", ("panel1_hosts", "_boot") + _P),
    "p2": ("panels", ("panel2", "_boot", "_jump_summary", "_violin", "_intensity_ratio")),
    "p3": ("panels", ("panel3", "classes_for", "class_of", "emergence_of", "_boot") + _P),
    "across_rows": ("panels", ("across_rows", "_load_builds", "_build_dir", "_bin_counts")),
    "across_ci": ("panels", _ACROSS + ("across_ci", "_across_ci_of", "_boot")),
    "across_size": ("panels", _ACROSS + ("across_size", "_across_size_of")),
    "daily": ("panels", ("run_daily", "_daily_series", "_load_builds", "_build_dir")),
    "anchors": ("explore", ("_run_meta_build", "_hosts_of")),
    "explore_panel": ("explore", _PANEL),
}
OUTBREAKS_OWN = ("_num", "pick_episode", "would_be", "gate_day", "outbreak_of", "group_of", "clade_record",
                 "dropped_record", "_median", "run_medians", "episode_list", "pooled_medians", "scenario_runs",
                 "_stats", "summarise", "by_group", "_holm", "holm_control", "verdict", "count_tests", "_order",
                 "outbreaks_of", "gate_name", "cell_key", "grid_of", "_boot")
CLADES_OWN = ("_dec", "b64", "decode_run", "tree_root", "designate", "defining_rule", "_definers", "clade_info",
              "label_of", "clade_names", "name_ties", "sampled", "never_sampled", "unseen", "clade_series",
              "singletons", "_read", "answer", "counts_of", "run_file", "run_index", "group_of")
# in those lists, now on the request side of the door: they parse, ask for the record and serve it
REQUEST_SIDE = {"figures_data_processing/panels.py:" + n for n in
                ("run_daily", "_daily_series", "across", "across_ci", "across_size")} \
    | {"figures_data_processing/explore.py:explore_panel", "figures_data_processing/clades.py:_read"}
FIG_MODULES = ("panels", "explore", "outbreaks", "clades", "compute", "export_transmissions",
               "export_clade_explorer", "views", "detection")


def check(cond, what):
    global ok, fail
    ok, fail = ok + bool(cond), fail + (not cond)
    print(f"  {'ok  ' if cond else 'FAIL'} {what}")


def short(keys):
    return sorted(k.replace("figures_data_processing/", "") for k in keys)


def key_of(v):
    v = ch._unwrap(v)
    if isinstance(v, type):
        return f"{ch._rel(ch._class_home(v)[0])}:{v.__qualname__.split('.')[0]}"
    return ch._code_key(v.__code__)


BARE = ("records",)       # a closure "without outside" still stops at the record machinery (thread state)


def code_keys(entry, outside=BARE):
    out, _ = ch._closure(entry, outside)
    return {k for k, s in out.items() if not s.startswith(("= ", "state "))}


def mod_of(path):
    return next(m for m in list(sys.modules.values())
                if getattr(m, "__file__", None) and ch._in_repo(m.__file__) and ch._rel(m.__file__) == path)


def inputs_of(kind, seen=None):
    seen = set() if seen is None else seen
    for i in kinds.KINDS[kind]["inputs"]:
        if i not in seen:
            seen.add(i)
            inputs_of(i, seen)
    return seen


# ------------------------------------------------------------------ declared lists

def declared(kind):
    """(keys, label) of the list declared until v2.7.17, or (files, label) for a
    kind that was keyed on whole files, or (None, label)."""
    import panels, explore, outbreaks, clades, compute
    pk = lambda names, ns: {key_of(ns[n]) for n in names}
    if kind in DECLARED:
        mod, names = DECLARED[kind]
        return pk(names, vars(sys.modules[mod])), f"v2.7.17's list for {kind}"
    if kind in ("outbreaks", "outbreak_grid"):
        return (pk(OUTBREAKS_OWN, dict(vars(outbreaks), _boot=panels._boot))
                | pk(_PANEL + ("explore_panel",), vars(explore)),
                "v2.7.17's outbreaks.OWN_DEPS + its _xmemo deps")
    if kind in ("run_clades", "clade_counts"):
        ns = dict(vars(clades), run_file=panels.run_file, run_index=panels.run_index,
                  group_of=outbreaks.group_of)
        return pk(CLADES_OWN, ns), "v2.7.17's clades.OWN_DEPS"
    if kind == "clade_build":
        return {ch._rel(p) for p in (compute.__file__, compute.cl.__file__, compute.cp.__file__)}, \
            "v2.7.17's compute.code_hash files"
    if kind == "transmission_table":
        import export_transmissions as et
        return {ch._rel(et.__file__)}, "v2.7.17's export_transmissions.code_hash file"
    return None, "no declared list"


def declared_cases():
    print("declared lists:")
    bare = {k: code_keys(v["entry"]) for k, v in kinds.KINDS.items()}
    for kind, spec in kinds.KINDS.items():
        dec, label = declared(kind)
        cl = code_keys(spec["entry"], kinds.outside(kind))
        if dec is None:
            print(f"    {kind}: {label}")
            continue
        if label.endswith("files") or label.endswith("file"):
            reached = {k.split(":")[0] for k in bare[kind]}
            check(dec & reached and ch._rel(spec["entry"].__code__.co_filename) in dec,
                  f"{kind}: the entry's file is in {label}")
            print(f"      files reached, not in {label}: {sorted(reached - dec)}")
            print(f"      files in {label}, not reached: {sorted(dec - reached)}")
            continue
        via_inputs = set().union(*(bare[i] for i in inputs_of(kind))) if inputs_of(kind) else set()
        ek = key_of(spec["entry"])
        rest = dec - bare[kind] - via_inputs
        fn = lambda k: getattr(mod_of(k.split(":")[0]), k.split(":")[1])
        callers = {k for k in rest if k in REQUEST_SIDE or ek in code_keys(fn(k))}
        under = {k for k in rest - callers if any(k in code_keys(fn(c)) for c in callers)}
        sib = {k: [s for s in kinds.KINDS if s != kind and k in bare[s]]
               for k in rest - callers - under}
        sib = {k: v for k, v in sib.items() if v}
        dead = {k for k in rest - callers - under - set(sib) if not referenced(k)}
        missing = rest - callers - under - set(sib) - dead
        why = [("via inputs", dec & via_inputs - bare[kind]), ("request side of the door", callers),
               ("reached only through those callers", under), ("dead code, referenced nowhere", dead)]
        check(not missing, f"{kind}: every name of {label} is in the closure, or:"
              + "".join(f" [{w}: {short(s)}]" for w, s in why if s)
              + "".join(f" [{short([k])[0]}: not reached here, in {', '.join(v)}'s closure]" for k, v in sorted(sib.items()))
              + (f"; MISSING {short(missing)}" if missing else ""))
        print(f"      closure adds over {label}: {short(cl - dec)}")


def referenced(key):
    """Whether any figure module reads the definition `key`: by name in its own
    module, as `<module>.<name>` or through `from <module> import` elsewhere."""
    import importlib
    path, name = key.split(":")
    home = os.path.splitext(os.path.basename(path))[0]
    for m in FIG_MODULES:
        f = ch._file(importlib.import_module(m).__file__)
        for n in ast.walk(f.tree):
            if (f.rel == path and isinstance(n, ast.Name) and n.id == name and isinstance(n.ctx, ast.Load)
                    or isinstance(n, ast.Attribute) and n.attr == name and getattr(n.value, "id", "") == home
                    or isinstance(n, ast.ImportFrom) and n.module == home and any(a.name == name for a in n.names)):
                return True
    return False


# ------------------------------------------------------------------ tripwire

def resolve_outside(names):
    """(exact keys, file prefixes) the `outside` names stand for, as codehash reads them."""
    keys, files = set(), set()

    def add(holder, name, v):
        v = ch._unwrap(v)
        if isinstance(v, types.ModuleType):
            if ch._in_repo(getattr(v, "__file__", None)):
                files.add(ch._rel(v.__file__) + ":")
        elif isinstance(v, (types.FunctionType, type)):
            k = key_of(v)
            if k:
                keys.add(k)
        elif ch._in_repo(getattr(holder, "__file__", None)):
            keys.add(f"{ch._rel(holder.__file__)}:{name}")
    for n in names:
        if "." in n:
            mod, attr = n.rsplit(".", 1)
            m = sys.modules.get(mod)
            if m is not None and hasattr(m, attr):
                add(m, attr, getattr(m, attr))
            continue
        for m in list(sys.modules.values()):
            if ch._in_repo(getattr(m, "__file__", None)) and n in vars(m):
                add(m, n, vars(m)[n])
    return keys, files


def tripwire_pass(store, out):
    """In its own process: run everything and record what each kind's entry called."""
    import importlib
    import test_fixture_answers as tfa
    import compute, export_transmissions as et, export_clade_explorer as ece
    import simplicity.dir_manager as dm
    from _scenarios import one_sod
    seen, dispatch = {}, {}
    real = kinds.entry

    def rec(kind, a):
        box, fn = [], real(kind)
        seen.setdefault(kind, set()).update(ch.called_functions(lambda: box.append(fn(*a))))
        return box[0]
    kinds.entry = lambda kind: lambda *a: rec(kind, a)
    t0, errs = time.time(), 0
    for name, mod, fn, q in tfa.queries():
        f = getattr(importlib.import_module(mod), fn)
        try:
            f(store) if q is None else f(store, dict(q))
        except Exception:                                          # noqa: BLE001
            errs += 1
    print(f"    {len(tfa.queries())} answers in {time.time() - t0:.1f} s ({errs} raise, as pinned)", flush=True)
    p = dict(compute.DEFAULTS, window="post")
    runs_out = os.path.join(os.path.dirname(store), "test_kinds_runs")
    os.makedirs(runs_out, exist_ok=True)
    t0 = time.time()
    for sc in tfa.SCEN:
        for ssod in dm.get_seeded_simulation_output_dirs(one_sod(tfa.EXP_NAME, sc, tfa.STAMP)):
            for kind, fn, job in (("clade_build", compute._one, (sc, ssod, p, [(p["win"], p["prom"])])),
                                  ("transmission_table", et._one, (sc, ssod)),
                                  ("per_seed_export", ece._export_seed, (sc, ssod, runs_out))):
                seen.setdefault(kind, set()).update(ch.called_functions(fn, job))
    print(f"    clade build, transmission table, per-seed export on every simulation: "
          f"{time.time() - t0:.1f} s", flush=True)
    with open(out, "w") as fh:
        json.dump(dict(seen={k: sorted(v) for k, v in seen.items()},
                       dispatch={k: sorted(x for x in v if x) for k, v in dispatch.items()}), fh)


def tripwire_cases(keep):
    import test_fixture_answers as tfa
    print("\ntripwire (fixture, scratch store without memos):")
    if not os.path.isdir(tfa.STORE_ROOT):
        check(False, f"no fixture store at {tfa.STORE_ROOT}")
        return
    dest = os.path.join(tfa.FIXTURE, SCRATCH_NAME)
    try:
        store = tfa.scratch_copy(dest, memos=False)
        out = os.path.join(dest, "test_kinds_called.json")
        env = dict(os.environ, SIMPLICITY_SMOKE="1", SIMPLICITY_EXPERIMENT_SETTINGS=tfa.SETTINGS)
        subprocess.run([sys.executable, "-I", os.path.abspath(__file__), "--pass", store, out],
                       cwd=ROOT, env=env, check=True)
        with open(out) as fh:
            r = json.load(fh)
    finally:
        if not keep:
            shutil.rmtree(dest, ignore_errors=True)
    mine = ch._rel(os.path.abspath(__file__)) + ":"
    for kind, spec in kinds.KINDS.items():
        called = set(r["seen"].get(kind, ())) - {k for k in r["seen"].get(kind, ()) if k.startswith(mine)}
        if not called:
            check(False, f"{kind}: its computation never ran on the fixture")
            continue
        out_names = kinds.outside(kind)
        cl = code_keys(spec["entry"], out_names)
        okeys, ofiles = resolve_outside(out_names)
        outside_hit = {k for k in called if k in okeys or any(k.startswith(f) for f in ofiles)}
        under = set()
        for k in outside_hit:
            path, name = k.split(":")
            v = getattr(mod_of(path), name, None)
            if isinstance(v, types.FunctionType):
                try:
                    under |= code_keys(v)
                except ch.ClosureError:          # the record machinery: thread state, no closure
                    pass
        disp = set(r["dispatch"].get(kind, ())) - cl
        rest = called - cl - outside_hit - disp
        via_outside = rest & under
        ins = {key_of(kinds.KINDS[i]["entry"]) for i in inputs_of(kind)}
        reader = {k for k in rest - under
                  if ins & code_keys(getattr(mod_of(k.split(":")[0]), k.split(":")[1]))}
        bad = rest - under - reader
        ran = len(called & cl)
        check(not bad, f"{kind}: {len(called)} called, {ran} of {len(cl)} closure functions ran; "
              f"outside by name {len(outside_hit)}, under an outside function {len(via_outside)}"
              + (f", memo dispatcher {short(disp)}" if disp else "")
              + (f", reads an input kind through {short(reader)}" if reader else "")
              + (f"; OUTSIDE THE STATIC CLOSURE: {short(bad)}" if bad else ""))
        if via_outside:
            print(f"      under an outside function: {short(via_outside)}")


# ------------------------------------------------------------------ synthetic edit

def edited_digests(f, node):
    body = node.body
    node.body = body + [ast.Pass()]
    f.dumps.pop(id(node), None)
    try:
        return {k: kinds.digest(k) for k in kinds.KINDS}
    finally:
        node.body = body
        f.dumps.pop(id(node), None)


def prose_edit(src, name):
    """`src` with prose added to the top-level definition `name`, no line moved:
    a comment on its last line and, where it has a docstring, words in it."""
    node = next(n for n in ast.parse(src).body if getattr(n, "name", None) == name)
    lines = src.split("\n")
    d = node.body[0]
    if isinstance(d, ast.Expr) and isinstance(d.value, ast.Constant) and isinstance(d.value.value, str):
        ln = lines[d.end_lineno - 1]
        q = 3 if ln[:d.end_col_offset].endswith(('"""', "'''")) else 1
        lines[d.end_lineno - 1] = ln[:d.end_col_offset - q] + " test prose" + ln[d.end_col_offset - q:]
    if node.end_lineno > d.end_lineno:
        lines[node.end_lineno - 1] += "   # test prose"
    return "\n".join(lines)


@contextlib.contextmanager
def edited(module, name, how):
    """One top-level definition edited as codehash sees it, never on disk:
    how="code" appends a statement to its parsed tree; how="prose" parses the
    file again from a source with prose_edit applied."""
    path = importlib.import_module(module).__file__
    f = ch._file(path)
    if how == "prose":
        with open(path) as fh:
            src = prose_edit(fh.read(), name)
        tmp = os.path.join(HERE, f"test_kinds_prose_{os.getpid()}.py")
        with open(tmp, "w") as fh:
            fh.write(src)
        try:
            g = ch._File(tmp)
        finally:
            os.remove(tmp)
        g.path, g.rel = f.path, f.rel
        key = next(k for k, v in ch._files.items() if v is f)
        ch._files[key] = g
        try:
            yield
        finally:
            ch._files[key] = f
        return
    node = ch._def_node(f, name)
    body = node.body
    node.body = body + [ast.Pass()]
    f.dumps.pop(id(node), None)
    try:
        yield
    finally:
        node.body = body
        f.dumps.pop(id(node), None)


def ledger_check(check, only=None):
    """What replaced the code hashes other tests pinned "as at" a commit: each
    kind is keyed by the version of the digest kinds.digests() gives it (the
    ledger's, else dev-<digest>), prose in its entry moves no digest and a
    statement there moves its own."""
    import versions
    base = kinds.digests()
    for k in only or kinds.KINDS:
        e = kinds.KINDS[k]["entry"]
        with edited(e.__module__, e.__name__, "prose"):
            prose = kinds.digests()
        with edited(e.__module__, e.__name__, "code"):
            code = kinds.digest(k)
        check(kinds.code(k) == base[k] and kinds.version(k) == versions.version_of(k, base[k])
              and prose == base and code != base[k],
              f"{k}: keyed at version {kinds.version(k)} of digest {base[k]}; prose in {e.__name__} "
              f"moves no digest, a statement moves this one")


def synthetic_cases():
    print("\nsynthetic edits (parsed tree only):")
    import importlib
    base = kinds.digests()
    union = set()
    members = {}
    for k, spec in kinds.KINDS.items():
        members[k] = code_keys(spec["entry"], kinds.outside(k))
        union |= members[k]
    cands = []
    for m in FIG_MODULES:
        mod = importlib.import_module(m)
        f = ch._file(mod.__file__)
        for name, nodes in f.defs.items():
            if f"{f.rel}:{name}" not in union:
                cands.append((f, name, nodes[-1]))
    t0 = time.time()
    moved = [f"{f.rel}:{n}" for f, n, node in cands if edited_digests(f, node) != base]
    check(cands and not moved, f"{len(cands)} top-level definitions outside every closure, each "
          f"edited: no digest moves ({time.time() - t0:.0f} s)" + (f"; MOVED {moved}" if moved else ""))
    check(kinds.digests() == base, "digests back to the original after the edits")
    for m, name in (("panels", "_boot"), ("clades", "designate"), ("compute", "run_context")):
        mod = importlib.import_module(m)
        f = ch._file(mod.__file__)
        key = f"{f.rel}:{name}"
        got = edited_digests(f, ch._def_node(f, name))
        mv = sorted(k for k in base if got[k] != base[k])
        want = sorted(k for k in base if key in members[k])
        check(mv == want and mv, f"edit to {key}: moves {mv}")


def registry_table():
    print("registry:")
    for k, spec in kinds.KINDS.items():
        e = spec["entry"]
        print(f"    {k:19s} {e.__module__}.{e.__qualname__:22s} inputs={','.join(spec['inputs']) or '-':48s} "
              f"closure={len(kinds.names(k)):3d} digest={kinds.digest(k)}")
    check(all(e.__qualname__ == e.__name__ and e.__name__ != "<lambda>" and kinds.entry(k) is e
              for k, e in ((k, s["entry"]) for k, s in kinds.KINDS.items())),
          "every entry is a top-level function of its module")
    code = ("import sys, json; sys.path[:0]=[%r, %r]; import kinds; print(json.dumps(kinds.digests()))"
            % (ROOT, HERE))
    other = subprocess.run([sys.executable, "-I", "-c", code], capture_output=True, text=True, cwd=HERE,
                           env=dict(PYTHONHASHSEED="4321", PATH=os.environ.get("PATH", "")))
    last = (other.stdout.strip().splitlines() or ["{}"])[-1]
    check(other.returncode == 0 and json.loads(last) == kinds.digests(),
          "same digests in another process, another hash seed and working directory"
          + ("" if other.returncode == 0 else f": {other.stderr[-300:]}"))
    import tempfile
    with tempfile.TemporaryDirectory(prefix="test_kinds_") as d:
        ref = os.path.join(d, "test_record_digests.json")
        rep = {"p2": dict(records={"[1]": dict(content="c1")}, called=[])}
        kinds.write_reference(rep, ["p2"], ref)
        same = kinds.fixture_run("p2", rep, ref)
        moved = kinds.fixture_run("p2", {"p2": dict(records={"[1]": dict(content="c2")}, called=[])}, ref)
    check(same[0] == same[1] and same[2] and moved[0] != moved[1],
          "fixture_run on an injected pass: same records equal, other records differ, nothing changed ran")
    print("    constants in closures:")
    consts = {}
    for k, spec in kinds.KINDS.items():
        out, _ = ch._closure(spec["entry"], kinds.outside(k))
        for n, s in out.items():
            if s.startswith(("= ", "state ")):
                consts.setdefault(n, []).append(k)
    for n in sorted(consts):
        print(f"      {n.replace('figures_data_processing/', ''):70s} {','.join(consts[n])}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--no-tripwire", action="store_true")
    ap.add_argument("--keep", action="store_true", help="keep the scratch store")
    ap.add_argument("--pass", dest="pass_", nargs=2, help=argparse.SUPPRESS)
    a = ap.parse_args()
    if a.pass_:
        os.chdir(ROOT)
        return tripwire_pass(*a.pass_)
    registry_table()
    print("ledger:")
    ledger_check(check)
    declared_cases()
    if not a.no_tripwire:
        tripwire_cases(a.keep)
    synthetic_cases()
    print(f"\n{ok} ok, {fail} failed")
    sys.exit(1 if fail else 0)


if __name__ == "__main__":
    main()
