#!/usr/bin/env python3
"""Who may import and call what, read off the source (ast), nothing run:

  views        views.py imports only ALLOWED["views"]; of clade_preprocess it
               uses only array functions (CP_PURE); it names no record
               machinery, no door and nothing that opens simulation output
               (FORBIDDEN); it opens files only in the functions of OPENS
  detection    detection.py: the same, and it opens no file at all
  kind modules panels, explore, outbreaks, clades read saved records only: they
               do not import simplicity.output_manager, and they name what
               opens simulation output (RAW) only inside the functions of
               RAW_EXCEPTIONS, each listed with its reason
  closures     no record kind's closure holds a function of views.py

    python -I figures_data_processing/test_import_rules.py
"""
import ast, os, sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path[:0] = [ROOT, os.path.join(HERE, "prep"), HERE]

ALLOWED = {
    "views": {"json", "os", "numpy", "clade_preprocess", "detection", "storefile"},
    "detection": {"numpy", "scipy.ndimage", "scipy.signal", "clade_preprocess"},
}
# clade_preprocess imports simplicity.output_manager for its own file readers;
# views and detection may use only these array functions and constants of it
CP_PURE = {"smooth", "episodes_of", "rise_of", "TROUGH_PROM", "CENSOR_TOL"}
# names a derived value must never reach: the record machinery, the doors, the
# readers of saved builds and whatever opens simulation output
FORBIDDEN = {"records", "kinds", "versions", "_memo", "_xmemo", "panels", "explore", "outbreaks", "clades",
             "compute", "om", "dm", "output_manager", "run_context", "ssod_for", "one_sod", "_load_builds"}
# functions of views.py that open a file, and what they open
OPENS = {"prevalence": "tx/index.json and, through storefile, tx_<scenario>.json: the transmission table, "
                       "a saved record kind, for total prevalence; never simulation output"}

KIND_MODULES = ("panels", "explore", "outbreaks", "clades")
# what opens raw simulation output, as the kind modules could name it
RAW = {("compute", "run_context"), ("compute", "run_daily"), ("compute", "ssod_for"), ("compute", "_one"),
       ("compute", "om"), ("compute", "dm"), ("dm", None), ("om", None), ("one_sod", None), (None, "ssod")}
# (module, function): why it may name something of RAW
RAW_EXCEPTIONS = {
    ("panels", "_daily_build"): "the daily kind's entry: one simulation's raw output through compute.run_daily",
    ("explore", "_run_meta_build"): "the anchors kind's entry: one simulation's raw output through "
                                    "compute.run_context",
    ("explore", "_seed_names"): "lists the seed folders of 04_Output only when the store's exports "
                                "(tx/, runs/) name no seed",
}
# of simplicity.clustering (which imports output_manager), outside those functions: pure helpers only
CL_PURE = {"keep_designated_clades"}

ok = fail = 0


def check(cond, what):
    global ok, fail
    ok, fail = ok + bool(cond), fail + (not cond)
    print(f"  {'ok  ' if cond else 'FAIL'} {what}")


def tree(mod):
    with open(os.path.join(HERE, f"{mod}.py")) as fh:
        return ast.parse(fh.read())


def imports(t):
    out = set()
    for n in ast.walk(t):
        if isinstance(n, ast.Import):
            out |= {a.name for a in n.names}
        elif isinstance(n, ast.ImportFrom):
            out.add(n.module)
    return out


def uses(t):
    """[(enclosing top-level function or None, base name, attribute or None)] of every name read."""
    out = []

    def walk(node, fn):
        for c in ast.iter_child_nodes(node):
            f = c.name if fn is None and isinstance(c, (ast.FunctionDef, ast.ClassDef)) else fn
            if isinstance(c, ast.Attribute):
                base = c.value.id if isinstance(c.value, ast.Name) else None
                out.append((f, base, c.attr))
            elif isinstance(c, ast.Name):
                out.append((f, c.id, None))
            walk(c, f)
    walk(t, None)
    return out


def pure_module(mod, opens):
    t = tree(mod)
    imp = imports(t)
    check(imp <= ALLOWED[mod], f"{mod}.py imports only {sorted(ALLOWED[mod])}"
          + (f"; ALSO {sorted(imp - ALLOWED[mod])}" if imp - ALLOWED[mod] else ""))
    u = uses(t)
    bad = sorted({f"{f}: {b}.{a}" for f, b, a in u if b == "cp" and a and a not in CP_PURE})
    check(not bad, f"{mod}.py uses of clade_preprocess only {sorted(CP_PURE)}" + (f"; ALSO {bad}" if bad else ""))
    bad = sorted({f"{f}: {b}" for f, b, a in u if b in FORBIDDEN} | {f"{f}: .{a}" for f, b, a in u if a in FORBIDDEN})
    check(not bad, f"{mod}.py names no record machinery, door, build reader or simulation output"
          + (f"; NAMES {bad}" if bad else ""))
    op = sorted({f for f, b, a in u if b == "open" and a is None or b == "sf"})
    check(set(op) <= set(opens), f"{mod}.py opens files only in {sorted(opens) or 'no function'}"
          + (f"; ALSO IN {sorted(set(op) - set(opens))}" if set(op) - set(opens) else ""))
    writes = [n for n in ast.walk(t) if isinstance(n, ast.Call) and getattr(n.func, "id", "") == "open"
              and any(isinstance(x, ast.Constant) and isinstance(x.value, str) and set(x.value) & set("wax+")
                      for x in n.args[1:] + [k.value for k in n.keywords])]
    check(not writes, f"{mod}.py opens no file for writing")
    for f in op:
        print(f"      exception: {mod}.{f} opens {opens[f]}")


def kind_module(mod):
    t = tree(mod)
    imp = imports(t)
    check("simplicity.output_manager" not in imp, f"{mod}.py does not import simplicity.output_manager")
    hits = {}
    for f, b, a in uses(t):
        if (b, a) in RAW or (b, None) in RAW and b is not None or (None, a) in RAW and a is not None:
            hits.setdefault(f, set()).add(f"{b}.{a}" if a and b else b or f".{a}")
    bad = {f: v for f, v in hits.items() if (mod, f) not in RAW_EXCEPTIONS}
    check(not bad, f"{mod}.py names what opens simulation output only in "
          f"{sorted(f for m, f in RAW_EXCEPTIONS if m == mod) or 'no function'}"
          + (f"; ALSO {dict((f, sorted(v)) for f, v in bad.items())}" if bad else ""))
    for f in sorted(hits):
        if (mod, f) in RAW_EXCEPTIONS:
            print(f"      exception: {mod}.{f} names {', '.join(sorted(hits[f]))}: {RAW_EXCEPTIONS[(mod, f)]}")
    bad = sorted({f"{f}: cl.{a}" for f, b, a in uses(t)
                  if b == "cl" and a and a not in CL_PURE and (mod, f) not in RAW_EXCEPTIONS})
    check(not bad, f"{mod}.py uses of simplicity.clustering outside those only {sorted(CL_PURE)}"
          + (f"; ALSO {bad}" if bad else ""))


def closures():
    import kinds
    held = {k: sorted(n for n in kinds.names(k) if n.split(":")[0].endswith("/views.py")) for k in kinds.KINDS}
    bad = {k: v for k, v in held.items() if v}
    check(not bad, f"no closure of the {len(kinds.KINDS)} record kinds holds a name of views.py"
          + (f"; HELD {bad}" if bad else ""))
    stale = sorted(k for k in RAW_EXCEPTIONS if not hasattr(sys.modules[k[0]], k[1]))
    check(not stale, "every listed exception still exists" + (f"; GONE {stale}" if stale else ""))
    entries = {(s["entry"].__module__, s["entry"].__name__) for s in kinds.KINDS.values()}
    check({("panels", "_daily_build"), ("explore", "_run_meta_build")} <= entries,
          "the two entry exceptions are the daily and anchors kinds' entries")


def main():
    print("views and detection (pure):")
    pure_module("views", OPENS)
    pure_module("detection", {})
    print("record-kind modules (saved records only):")
    for m in KIND_MODULES:
        kind_module(m)
    print("closures:")
    closures()
    print(f"\n{ok} ok, {fail} failed")
    sys.exit(1 if fail else 0)


if __name__ == "__main__":
    main()
