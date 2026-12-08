"""Prose is free, code is not: a comment, a docstring or a panel note leaves the
build hash and the scoped hashes where they are; a real line moves them. The
note is attached when the answer is served, so a memo never holds the wording.
An alias in codehash.ALIASES maps the build hash and the tx stamp; an absent one
passes through. Works on copies in a throwaway directory, never on Data/.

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
import panels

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
    print("build hash (compute.py, clade_preprocess.py, clustering.py):")
    srcs = [os.path.abspath(compute.__file__), os.path.abspath(compute.cl.__file__),
            os.path.abspath(compute.cp.__file__)]
    check(compute.cl.__file__.startswith(ROOT), f"clustering from this checkout ({compute.cl.__file__})")
    copies = [os.path.join(top, f"test_{i}_{os.path.basename(s)}") for i, s in enumerate(srcs)]
    for s, c in zip(srcs, copies):
        shutil.copy(s, c)
    now = compute.code_hash()
    check(ch.published("build", ch.files_hash(copies)) == now, f"verbatim copies hash as the files ({now})")
    for c in copies:
        write(c, prose_edit(open(c).read()))
    check(ch.published("build", ch.files_hash(copies)) == now,
          "comments, blank lines, docstrings everywhere: unchanged")
    with open(copies[1], "a") as fh:
        fh.write("\n_TEST_REAL_CHANGE = 1\n")
    moved = ch.files_hash(copies)
    check(moved != now, f"one real line in clustering.py: {now} -> {moved}")


def alias_cases():
    print("aliases (codehash.ALIASES):")
    hashed = {os.path.realpath(p) for p in [compute.__file__, compute.cl.__file__, compute.cp.__file__,
                                            et.__file__] + fig1.SOURCES}
    check(os.path.realpath(ch.__file__) not in hashed, "codehash.py is in no hashed file list")
    check(ch.ALIASES == {"build": {}, "tx": {"4ebaa9a16b19": "7c53170704c8"}},
          f"only the recorded entries (tx: v2.6.51 atomic writes): {ch.ALIASES}")
    build, tx = compute.code_hash(), et.code_hash()
    check(tx == panels.tx_code_hash(), f"exporter and panels agree on the tx stamp ({tx})")
    raw_b = ch.files_hash([os.path.abspath(compute.__file__), compute.cl.__file__, compute.cp.__file__])
    raw_t = ch.files_hash([os.path.abspath(et.__file__)])
    check(tx == ch.ALIASES["tx"].get(raw_t, raw_t), f"tx stamp is the published value of {raw_t}")
    saved = {k: dict(v) for k, v in ch.ALIASES.items()}
    try:
        ch.ALIASES["build"][raw_b] = "test_build_0"
        ch.ALIASES["tx"][raw_t] = "test_tx_0"
        check(compute.code_hash() == "test_build_0", f"build {build} -> its alias")
        check(compute.params_key(compute.DEFAULTS).endswith("__test_build_0"), "a build directory carries the alias")
        check(et.code_hash() == "test_tx_0" and panels.tx_code_hash() == "test_tx_0", f"tx {tx} -> its alias")
        ch.ALIASES["build"] = {"000000000000": "test_build_1"}
        ch.ALIASES["tx"] = {"000000000000": "test_tx_1"}
        check(compute.code_hash() == raw_b and et.code_hash() == raw_t, "absent from the table: passes through")
    finally:
        ch.ALIASES.clear()
        ch.ALIASES.update(saved)


def load_panels_copy(path, name):
    spec = importlib.util.spec_from_file_location(name, path)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def scoped_cases(top):
    print("panel scoped hash (panels.py):")
    src = open(panels.__file__).read()
    now = {t: panels.scoped_hash(t) for t in panels.MEMO_DEPS}

    def variant(name, text):
        p = os.path.join(top, f"{name}.py")
        write(p, text)
        return load_panels_copy(p, name)

    m = variant("test_panels_verbatim", src)
    check(all(m.scoped_hash(t) == now[t] for t in now), "verbatim copy: every tag unchanged")
    m = variant("test_panels_prose", prose_edit(src, "panel2"))
    check(all(m.scoped_hash(t) == now[t] for t in now),
          "comments and panel2's docstring reworded: every tag unchanged")
    old = panels.NOTES["p2"]
    reworded = src.replace(f'"{old[:40]}', f'"test reworded {old[:40]}', 1)
    assert reworded != src
    m = variant("test_panels_note", reworded)
    check(m.NOTES["p2"] != old and m.scoped_hash("p2") == now["p2"],
          f"panel 2's note reworded: p2 stays {now['p2']}")
    real = src.replace("return dict(kind=\"panel2\", burnin=burnin,",
                       "return dict(kind=\"panel2\", burnin=bool(burnin),", 1)
    assert real != src
    m = variant("test_panels_real", real)
    check(m.scoped_hash("p2") != now["p2"], f"one real line in panel2: p2 {now['p2']} -> {m.scoped_hash('p2')}")
    check(m.scoped_hash("p1") == now["p1"], "... and p1, which does not call panel2, stays")


def served_cases(top):
    print("notes are served, never memoised:")
    store = os.path.join(top, "test_store")
    payload = lambda: dict(kind="panel2", burnin=True, cells=panels.CELLS, scenarios={}, series={})
    a = panels._memo(store, "p2", ["test"], payload)
    f = panels._panel_cache_path(store, "p2", ["test"])
    on_disk = json.load(open(f))
    check(a["note"] == panels.NOTES["p2"] and a["cached"] is False, "miss: current note, cached false")
    check(list(a)[-2:] == ["note", "cached"], f"key order as before: {list(a)}")
    check("note" not in on_disk, "the memo on disk holds no note")
    b = panels._memo(store, "p2", ["test"], payload)
    check(b["note"] == panels.NOTES["p2"] and b["cached"] is True and list(b) == list(a),
          "hit: current note, cached true, same key order")
    legacy = dict(payload(), note="test old wording", cached=False)
    write(f, json.dumps(legacy))
    c = panels._memo(store, "p2", ["test"], payload)
    check(c["note"] == panels.NOTES["p2"] and list(c) == list(a),
          "a memo written with a note serves the current one in its place")
    for miss, tail in (([], ""), ([0.1], " -- 1 of 7 values are not built yet")):
        d = panels._memo(store, "across", ["test", miss], lambda: dict(
            kind="across", values_missing=miss, values_full=compute.MT_VALUES, scenarios={}))
        check(d["note"].endswith("designation" + tail), f"across note with {len(miss)} missing")
    e = panels._memo(store, "p3b", ["test"], lambda: dict(kind="panel3_breakouts"))
    check("note" not in e and list(e)[-1] == "cached", "a tag with no note gets none")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dir", default=None)
    a = ap.parse_args()
    top = tempfile.mkdtemp(prefix="test_codehash_notes_", dir=a.dir)
    try:
        build_hash_cases(top)
        alias_cases()
        scoped_cases(top)
        served_cases(top)
    finally:
        shutil.rmtree(top)
    print(f"\n{ok} ok, {fail} failed")
    sys.exit(1 if fail else 0)


if __name__ == "__main__":
    main()
