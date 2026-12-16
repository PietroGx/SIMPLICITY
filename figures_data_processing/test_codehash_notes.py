"""Prose is free, code is not: a comment, a docstring or a panel note leaves the
build hash and every record kind's digest where they are; a real line moves
them. The note is attached when the answer is served, so a saved record never
holds the wording. The build hash and the tx stamp are their kinds' version
tokens: v<n> once ledgered, dev-<digest> until then. Works on copies in a
throwaway directory, never on Data/.

    python -I figures_data_processing/test_codehash_notes.py [--dir DIR]
"""
import argparse, ast, importlib.util, json, os, shutil, sys, tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path[:0] = [ROOT, HERE]          # this checkout's simplicity, not the installed one
import codehash as ch
import compute
import export_transmissions as et
import fig1
import kinds
import panels
import records
import test_kinds as tk

ok = fail = 0


def check(cond, what):
    global ok, fail
    ok, fail = ok + bool(cond), fail + (not cond)
    print(f"  {'ok  ' if cond else 'FAIL'} {what}")


def prose_edit(src, fn=None):
    """A comment above everything (every line number moves), comments between
    definitions, and a reworded docstring: function `fn`'s, else the first."""
    tree = ast.parse(src)
    lines = src.splitlines(keepends=True)
    for n in ast.walk(tree):
        if (isinstance(n, ast.FunctionDef) and n.name == (fn or n.name)
                and ast.get_docstring(n, clean=False)):
            d = n.body[0].value
            i, c = d.lineno - 1, d.col_offset
            q = lines[i][c:c + 3]
            if q in ('"""', "'''"):
                lines[i] = lines[i][:c + 3] + "test reworded. " + lines[i][c + 3:]
                break
    else:
        raise AssertionError("no function docstring to reword")
    return "# test comment\n\n" + "".join(lines).replace("\n\n\n", "\n\n\n# test\n\n")


def write(path, text):
    with open(path, "w") as fh:
        fh.write(text)


def build_hash_cases(top):
    print("whole-file hash (codehash.files_hash) and the clade build's token:")
    srcs = [os.path.abspath(compute.__file__), os.path.abspath(compute.cl.__file__),
            os.path.abspath(compute.cp.__file__)]
    check(compute.cl.__file__.startswith(ROOT), f"clustering from this checkout ({compute.cl.__file__})")
    copies = [os.path.join(top, f"test_{i}_{os.path.basename(s)}") for i, s in enumerate(srcs)]
    for s, c in zip(srcs, copies):
        shutil.copy(s, c)
    now = ch.files_hash(srcs)
    check(ch.files_hash(copies) == now, f"verbatim copies hash as the files ({now})")
    for c in copies:
        write(c, prose_edit(open(c).read()))
    check(ch.files_hash(copies) == now, "comments, blank lines, docstrings everywhere: unchanged")
    with open(copies[1], "a") as fh:
        fh.write("\n_TEST_REAL_CHANGE = 1\n")
    moved = ch.files_hash(copies)
    check(moved != now, f"one real line in clustering.py: {now} -> {moved}")
    # the build hash itself is the clade_build kind's version since v2.7.18
    tk.ledger_check(check, ["clade_build"])
    base = kinds.digest("clade_build")
    with tk.edited("simplicity.clustering", "cluster_lin_into_clades_with_meta", "code"):
        got = kinds.digest("clade_build")
    check(got != base, f"a statement in clustering.cluster_lin_into_clades_with_meta: clade_build {base} -> {got}")
    with tk.edited("simplicity.clustering", "cluster_lin_into_clades_with_meta", "prose"):
        check(kinds.digest("clade_build") == base, "prose there: unchanged")


def token_cases():
    print("version tokens (kinds.token), in place of codehash.ALIASES:")
    reached = {n.split(":")[0] for k in kinds.KINDS for n in kinds.names(k)}
    check(ch._rel(os.path.realpath(ch.__file__)) not in reached
          and os.path.realpath(ch.__file__) not in {os.path.realpath(p) for p in fig1.SOURCES},
          "codehash.py is in no kind's closure and not in fig1's hashed files")
    check(ch.ALIASES == {"build": {}, "tx": {"4ebaa9a16b19": "7c53170704c8"}},
          f"only the recorded entries (tx: v2.6.51 atomic writes): {ch.ALIASES}")
    build, tx = compute.code_hash(), et.code_hash()
    check(tx == panels.tx_code_hash(), f"exporter and panels agree on the tx stamp ({tx})")
    db, dt = kinds.digest("clade_build"), kinds.digest("transmission_table")
    check(build == kinds.token("clade_build") and tx == kinds.token("transmission_table"),
          "build hash and tx stamp are their kinds' version tokens")
    real = kinds._ledger
    try:
        kinds._ledger = lambda: dict(api=1, kinds={"clade_build": [dict(version=3, digests=[db])],
                                                   "transmission_table": [dict(version=2, digests=[dt])]})
        check(compute.code_hash() == "v3", f"build {build} -> v3 once its digest is ledgered at version 3")
        check(compute.params_key(compute.DEFAULTS).endswith("__v3"), "a build directory carries the token")
        check(et.code_hash() == "v2" and panels.tx_code_hash() == "v2", f"tx {tx} -> v2")
        kinds._ledger = lambda: dict(api=1, kinds={"clade_build": [dict(version=3, digests=["0" * 12])]})
        check(compute.code_hash() == f"dev-{db}" and et.code_hash() == f"dev-{dt}",
              "absent from the ledger: dev-<digest>")
    finally:
        kinds._ledger = real


def scoped_cases(top):
    print("panel kinds' digests (kinds.py):")
    now = kinds.digests()
    with tk.edited("panels", "panel2", "prose"):
        check(kinds.digests() == now, "a comment and panel2's docstring reworded: every kind unchanged")
    check(not any(n.endswith(("panels.py:NOTES", "views.py:PANEL_NOTES")) or "/views.py:" in n
                  for k in kinds.KINDS for n in kinds.names(k)),
          "panels.NOTES (views.PANEL_NOTES) is in no kind's closure: rewording a note moves no digest")
    with tk.edited("panels", "panel2", "code"):
        got = kinds.digests()
    check(got["p2"] != now["p2"], f"one statement in panel2: p2 {now['p2']} -> {got['p2']}")
    check(got["p1"] == now["p1"], "... and p1, which does not call panel2, stays")


def served_cases(top):
    print("notes are served, never saved:")
    store = os.path.join(top, "test_store")
    data = {}
    real = kinds.entry, kinds.inputs
    kinds.entry = lambda kind: lambda where, *parts: dict(data[kind])
    kinds.inputs = lambda kind, where, parts: {}
    try:
        data["p2"] = dict(kind="panel2", burnin=True, cells=panels.CELLS, scenarios={}, series={})
        a = panels._memo(store, "p2", ["test"], None)
        k = records.key("p2", kinds.version("p2"), ["test"], {})
        on_disk = records.load(store, "p2", k)
        check(a["note"] == panels.NOTES["p2"] and a["cached"] is False, "miss: current note, cached false")
        check(list(a)[-2:] == ["note", "cached"], f"key order as before: {list(a)}")
        check("note" not in on_disk and "cached" not in on_disk, "the saved record holds no note and no cached flag")
        b = panels._memo(store, "p2", ["test"], None)
        check(b["note"] == panels.NOTES["p2"] and b["cached"] is True and list(b) == list(a),
              "hit: current note, cached true, same key order")
        os.remove(records.path(store, "p2", k))
        records.save(store, "p2", k, dict(data["p2"], note="test old wording", cached=False), kinds.version("p2"))
        c = panels._memo(store, "p2", ["test"], None)
        check(c["note"] == panels.NOTES["p2"] and list(c) == list(a),
              "a record holding a note serves the current one in its place")
        for miss, tail in (([], ""), ([0.1], " -- 1 of 7 values are not built yet")):
            d = panels._served("across", dict(kind="across", values_missing=miss, values_full=compute.MT_VALUES,
                                              scenarios={}), True)       # a derived value: no record of its own
            check(d["note"].endswith("designation" + tail), f"across note with {len(miss)} missing")
        data["p3b"] = dict(kind="panel3_breakouts")
        e = panels._memo(store, "p3b", ["test"], None)
        check("note" not in e and list(e)[-1] == "cached", "a kind with no note gets none")
    finally:
        kinds.entry, kinds.inputs = real


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dir", default=None)
    a = ap.parse_args()
    top = tempfile.mkdtemp(prefix="test_codehash_notes_", dir=a.dir)
    try:
        build_hash_cases(top)
        token_cases()
        scoped_cases(top)
        served_cases(top)
    finally:
        shutil.rmtree(top)
    print(f"\n{ok} ok, {fail} failed")
    sys.exit(1 if fail else 0)


if __name__ == "__main__":
    main()
