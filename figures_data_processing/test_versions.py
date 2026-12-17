"""versions.py: the ledger on a throwaway file, then the real registry on the fixture.

  ledger     init, alias on identical output, a new version on different output,
             refusal when a changed line did not run, check, dev- versions,
             marker, add (another interpreter's digests), the surface and api
  registry   the committed ledger: check passes; a statement added to
             panels.across_rows fails check for exactly the kinds whose closure
             holds it; prove aliases it while the records stay the same; an edit
             that changes some across_rows records opens version 2 for that kind
             alone, and a reader's key moves exactly where the content it reads
             moved; a changed function that never ran on the fixture is refused;
             digests and a foreign commit refused by add
The registry part edits source files on disk and restores them, with
versions.json and the fixture reference, whatever happens; every computation on
the fixture runs under a 2 GB scope (kinds.fixture_pass). About 5 minutes.

    python -I figures_data_processing/test_versions.py [--no-fixture]
"""
import argparse, ast, hashlib, json, os, shutil, subprocess, sys, tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path[:0] = [ROOT, HERE]
import versions as vs

PY = sys.executable
ok = fail = 0


def check(cond, what):
    global ok, fail
    ok, fail = ok + bool(cond), fail + (not cond)
    print(f"  {'ok  ' if cond else 'FAIL'} {what}")


def ledger_cases(top):
    L = os.path.join(top, "test_versions.json")
    with open(L, "w") as fh:
        json.dump({"api": 3, "kinds": {}}, fh)

    print("init and dev versions:")
    out = vs.init({"test_p2": "d_p2_a", "test_daily": "d_daily_a"}, L)
    check(out == {"test_daily": "version 1", "test_p2": "version 1"}, f"init: {out}")
    check(vs.version_of("test_p2", "d_p2_a", path=L) == "1", "ledgered digest -> '1'")
    check(vs.version_of("test_p2", "d_p2_x", path=L) == "dev-d_p2_x", "unledgered -> dev-<digest>")
    check(vs.version_of("test_none", "d0", path=L) == "dev-d0", "unknown record kind -> dev-<digest>")
    out = vs.init({"test_p2": "d_p2_b"}, L)
    check(vs.version_of("test_p2", "d_p2_b", path=L).startswith("dev-") and "kept" in out["test_p2"],
          "init never aliases a new digest onto an existing record kind")

    print("prove:")
    v = vs.prove("test_p2", "d_p2_b", b"same", b"same", True, L)
    check(v == 1 and vs.version_of("test_p2", "d_p2_b", path=L) == "1",
          "identical output, changed lines ran: digest joins version 1")
    py = vs.interpreter()
    check(vs.load(L)["kinds"]["test_p2"] == [{"version": 1, "digests": {"d_p2_a": py, "d_p2_b": py}}],
          f"one version holds a set of digests, each with its interpreter ({py})")
    try:
        vs.prove("test_p2", "d_p2_c", b"same", b"same", False, L, not_ran=["test.py:f"])
        refused = False
    except vs.ProofRefused as e:
        refused = "never ran" in str(e) and "test.py:f" in str(e)
    check(refused and vs.version_of("test_p2", "d_p2_c", path=L).startswith("dev-"),
          "identical but a changed line did not run: refused, naming it; nothing ledgered")
    v = vs.prove("test_p2", "d_p2_d", b"old", b"new", True, L)
    check(v == 2 and vs.version_of("test_p2", "d_p2_d", path=L) == "2", "different output: version 2")
    v = vs.prove_with("test_p2", "d_p2_e", lambda s: (b"x", b"x", True, []), L)
    check(v == 2, "prove_with: identical on the injected run joins the latest version (2)")
    check(vs.prove("test_p2", "d_p2_a", b"a", b"b", True, L) == 1, "an already ledgered digest keeps its version")
    check(vs.prove("test_new", "d_n", b"a", b"a", True, L) == 1, "first proof of a new record kind is version 1")
    old = os.path.join(top, "test_versions_flat.json")
    with open(old, "w") as fh:
        json.dump({"api": 1, "kinds": {"test_k": [{"version": 1, "digests": ["d1"]}]}}, fh)
    check(vs.version_of("test_k", "d1", path=old) == "1", "a ledger written with flat digest lists still reads")

    print("check:")
    check(vs.check({"test_p2": "d_p2_e", "test_daily": "d_daily_a"}, L) == [], "all ledgered: []")
    check(vs.check({"test_p2": "d_p2_zz", "test_daily": "d_daily_a"}, L) == ["test_p2"], "unledgered digest listed")
    r = subprocess.run([PY, "-I", "-c",
                        "import sys; sys.path[:0]=[%r,%r]; import versions, types; "
                        "sys.modules['kinds']=types.SimpleNamespace(digests=lambda: {'test_x': 'nope'}); "
                        "sys.exit(versions.main(['check']))" % (ROOT, HERE)],
                       capture_output=True, text=True)
    check(r.returncode == 1 and "test_x" in r.stdout and "versions.py prove test_x" in r.stdout,
          f"CLI check exits non-zero and names the command ({r.returncode})")

    print("marker:")
    m = vs.marker({"test_p2": "d_p2_d", "test_daily": "d_daily_zz"}, L)
    setup_v = vs.package_version()
    check(set(m) == {"package", "api", "kinds", "ledger"}, f"fields: {sorted(m)}")
    check(m["package"] == setup_v and m["api"] == 3, f"package from setup.py ({setup_v}), api from the ledger")
    check(m["kinds"] == {"test_daily": "dev-d_daily_zz", "test_p2": "2"}, f"kinds: {m['kinds']}")
    canon = json.dumps(vs.load(L), sort_keys=True, separators=(",", ":"))
    check(m["ledger"] == hashlib.sha256(canon.encode()).hexdigest()[:12], "ledger digest of the content")
    before = m["ledger"]
    cur = vs.load(L)
    with open(L, "w") as fh:
        json.dump(cur, fh, indent=7)
    check(vs.ledger_digest(L) == before, "reformatting the ledger leaves its digest")
    vs.prove("test_p2", "d_p2_f", b"1", b"2", True, L)
    check(vs.ledger_digest(L) != before, "a new version moves it")

    print("add (another interpreter's digests):")
    here = {"test_p2": "d_p2_f", "test_daily": "d_daily_a"}
    git = dict(commit="c" * 40, dirty=False)
    doc = dict(python="3.99.0", git=dict(git), digests={"test_p2": "o_p2", "test_daily": "o_daily"})
    out = vs.add(doc, here, L, git)
    check(vs.version_of("test_p2", "o_p2", path=L) == "3" and vs.version_of("test_daily", "o_daily", path=L) == "1",
          f"each joins the version this checkout's digest holds: {out}")
    check(vs.load(L)["kinds"]["test_p2"][-1]["digests"] == {"d_p2_f": py, "o_p2": "3.99.0"},
          "the other interpreter is recorded beside its digest")
    for what, d, g, cur_ in (("another commit", dict(doc, git=dict(commit="d" * 40, dirty=False)), git, here),
                             ("a dirty tree there", dict(doc, git=dict(git, dirty=True)), git, here),
                             ("a dirty tree here", doc, dict(git, dirty=True), here),
                             ("an unledgered kind here", doc, git, dict(here, test_p2="d_new")),
                             ("a digest at another version", dict(doc, digests={"test_p2": "d_p2_a"}), git, here)):
        before = open(L, "rb").read()
        try:
            vs.add(d, cur_, L, g)
            refused = False
        except vs.ProofRefused:
            refused = True
        check(refused and open(L, "rb").read() == before, f"refused, ledger untouched: {what}")

    print("surface and api:")
    pins = os.path.join(top, "test_pins")
    os.makedirs(pins)
    with open(os.path.join(pins, "test_a.json"), "w") as fh:
        json.dump({"x": [{"y": 1}], "z": 2}, fh)
    S = os.path.join(top, "test_surface.json")
    with open(S, "w") as fh:
        json.dump({"api": 1, "kinds": {}}, fh)
    d1 = vs.record_surface(S, pins)
    d0, detail = vs.surface(pins)
    check(d1 == d0 and detail["answers"]["test_a"] == [".x", ".x[].y", ".z"],
          f"recorded; key paths of a pin: {detail['answers']['test_a']}")
    check(detail["functions"]["panels.panel"] == ["store", "q"], f"panels.panel: {detail['functions']['panels.panel']}")
    with open(os.path.join(pins, "test_a.json"), "w") as fh:
        json.dump({"x": [{"y": 1, "new": 0}], "z": 2}, fh)
    try:
        vs.record_surface(S, pins)
        refused = False
    except vs.ProofRefused as e:
        refused = "raise api" in str(e)
    check(refused, "a new key in a pinned answer, api not raised: refused")
    led = vs.load(S)
    led["api"] = 2
    vs._write(led, S)
    check(vs.record_surface(S, pins) != d1 and vs.load(S)["surface"]["api"] == 2, "api raised: recorded")


# ------------------------------------------------------------------ the real registry

def run(*a):
    r = subprocess.run([PY, "-I", os.path.join(HERE, "versions.py"), *a], cwd=ROOT,
                       capture_output=True, text=True)
    return r.returncode, r.stdout + r.stderr


def insert(path, func, lines):
    """`lines` added as the first statements of top-level `func` (after its docstring)."""
    with open(path) as fh:
        src = fh.read()
    node = next(n for n in ast.parse(src).body if getattr(n, "name", None) == func)
    b = node.body
    doc = isinstance(b[0], ast.Expr) and isinstance(getattr(b[0], "value", None), ast.Constant)
    at = b[0].end_lineno if doc and len(b) > 1 else b[0].lineno - 1
    ind = " " * b[1 if doc and len(b) > 1 else 0].col_offset
    rows = src.split("\n")
    rows[at:at] = [ind + x for x in lines]
    with open(path, "w") as fh:
        fh.write("\n".join(rows))


def before_return(path, func, lines):
    """`lines` added before the last `return` of top-level `func`."""
    with open(path) as fh:
        src = fh.read()
    node = next(n for n in ast.parse(src).body if getattr(n, "name", None) == func)
    ret = [n for n in ast.walk(node) if isinstance(n, ast.Return)][-1]
    rows = src.split("\n")
    rows[ret.lineno - 1:ret.lineno - 1] = [" " * ret.col_offset + x for x in lines]
    with open(path, "w") as fh:
        fh.write("\n".join(rows))


def registry_cases(scratch):
    import kinds
    import test_fixture_answers as tfa
    print("\nregistry (the committed ledger, the fixture):")
    if not os.path.isdir(tfa.STORE_ROOT):
        check(False, f"no fixture store at {tfa.STORE_ROOT}")
        return
    panels_py = os.path.join(HERE, "panels.py")
    keep = {f: open(f, "rb").read() for f in (vs.LEDGER, kinds.REFERENCE, panels_py)}
    target = "figures_data_processing/panels.py:across_rows"
    holders = sorted(k for k in kinds.KINDS if target in kinds.names(k))
    base = kinds.digests()
    led0 = vs.load()
    edited = []

    def restore():
        for f in edited + list(keep):
            if f in keep:
                with open(f, "wb") as fh:
                    fh.write(keep[f])
        edited.clear()

    try:
        rc, out = run("check")
        check(rc == 0 and f"{len(base)} of {len(base)} record kinds ledgered" in out, f"check passes: {out.strip()}")
        check(all(vs.ledgered(k, d, led0) for k, d in base.items()), "every kind's digest is in the ledger")
        d, _ = vs.surface()
        sur = led0.get("surface") or {}
        check(d == sur.get("digest"), f"the surface the suite relies on is recorded ({d}, api {led0['api']}); if it "
              f"moved, raise api in versions.json, tell the suite, then versions.py surface --record")

        print("  a statement added to panels.across_rows:")
        insert(panels_py, "across_rows", ["_test_noop = None"])
        rc, out = run("check")
        listed = sorted(ln.split()[1].rstrip(":") for ln in out.splitlines() if "is not ledgered" in ln)
        check(rc == 1 and listed == holders, f"check fails for exactly the kinds whose closure holds it: {listed}")

        r1 = os.path.join(scratch, "test_report_alias.json")
        rc, out = run("prove", "across_rows", "--report", r1)
        led = vs.load()
        check(rc == 0 and "is version 1" in out and len(led["kinds"]["across_rows"]) == 1
              and len(led["kinds"]["across_rows"][0]["digests"]) == len(led0["kinds"]["across_rows"][0]["digests"]) + 1,
              f"prove: records identical, the edit ran -> version 1 gains the digest: {out.strip().splitlines()[-1:]}")
        check(all(led["kinds"][k] == led0["kinds"][k] for k in led0["kinds"] if k != "across_rows"),
              "no other kind's entry in the ledger changed")
        rep1 = json.load(open(r1))
        restore()

        print("  an edit that changes the across_rows records at k = 5 only:")
        before_return(panels_py, "across_rows", ['if p.get("k") == 5:',
                                                 '    return dict(kind="across_rows", params=p, scenarios=out, test_edit=1)'])
        r2 = os.path.join(scratch, "test_report_new.json")
        rc, out = run("prove", "across_rows", "--report", r2)
        led = vs.load()
        check(rc == 0 and [v["version"] for v in led["kinds"]["across_rows"]] == [1, 2],
              f"prove: different records -> version 2: {out.strip().splitlines()[-1:]}")
        check(all(led["kinds"][k] == led0["kinds"][k] for k in led0["kinds"] if k != "across_rows"),
              "no other kind's entry in the ledger changed")
        rep2 = json.load(open(r2))
        a1, a2 = rep1["across_rows"]["records"], rep2["across_rows"]["records"]
        moved = {i for i in a1 if a1[i]["content"] != a2[i]["content"]}
        check(set(a1) == set(a2) and moved and moved != set(a1),
              f"across_rows: {len(moved)} of {len(a1)} records changed content")
        for k in ("across_ci", "across_size"):
            x, y = rep1[k]["records"], rep2[k]["records"]
            mv = {i for i in x if x[i]["key"] != y[i]["key"]}
            inp = {i for i in x if x[i]["inputs"] != y[i]["inputs"]}
            check(set(x) == set(y) and mv == inp and mv and mv != set(x),
                  f"{k}: a key moved exactly where the across_rows content it reads moved ({len(mv)} of {len(x)})")
        restore()

        print("  a changed function that never runs on the fixture:")
        fn = kind = None
        for kind in kinds.KINDS:
            called = set(rep1[kind]["called"])
            for n in kinds.names(kind):
                path, name = n.split(":")
                if not path.startswith("figures_data_processing/") or n in called:
                    continue
                with open(os.path.join(ROOT, path)) as fh:
                    if any(isinstance(x, ast.FunctionDef) and x.name == name for x in ast.parse(fh.read()).body):
                        fn = n
                        break
            if fn:
                break
        check(fn is not None, f"{kind}'s closure holds a function the fixture never calls for it: {fn}")
        if fn:
            path = os.path.join(ROOT, fn.split(":")[0])
            if path not in keep:
                keep[path] = open(path, "rb").read()
            edited.append(path)
            insert(path, fn.split(":")[1], ["_test_noop = None"])
            rc, out = run("prove", kind)
            check(rc == 1 and "never ran" in out and fn in out and open(vs.LEDGER, "rb").read() == keep[vs.LEDGER],
                  f"refused, naming {fn}; ledger untouched")
        restore()

        print("  digests and add:")
        rc, out = run("digests")
        doc = json.loads(out)
        check(rc == 0 and doc["digests"] == base and doc["python"] == vs.interpreter() and doc["git"]["commit"],
              f"digests: python {doc.get('python')}, commit {str(doc['git'].get('commit'))[:8]}, {len(doc['digests'])} kinds")
        f = os.path.join(scratch, "test_digests.json")
        with open(f, "w") as fh:
            json.dump(dict(doc, git=dict(commit="0" * 40, dirty=False)), fh)
        rc, out = run("add", "--from", f)
        check(rc == 1 and "REFUSED" in out and open(vs.LEDGER, "rb").read() == keep[vs.LEDGER],
              "add from another commit: refused, ledger untouched")
        rc, out = run("files")
        fl = out.split()
        check(rc == 0 and "figures_data_processing/compute.py" in fl and "simplicity/clustering.py" in fl
              and "figures_data_processing/prep/clade_preprocess.py" in fl and "figures_data_processing/views.py" not in fl,
              f"files: {len(fl)} files, the three of the old build hash among them, views.py not")
    finally:
        restore()
    check(all(open(f, "rb").read() == b for f, b in keep.items()), "source files, ledger and reference restored")
    check(kinds.digests() == base, "digests as before")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dir", default=None)
    ap.add_argument("--no-fixture", action="store_true", help="the throwaway-ledger cases only")
    a = ap.parse_args()
    top = tempfile.mkdtemp(prefix="test_versions_", dir=a.dir)
    committed = open(vs.LEDGER, "rb").read()
    try:
        ledger_cases(top)
        if not a.no_fixture:
            import test_fixture_answers as tfa
            scratch = os.path.join(tfa.FIXTURE, "test_versions_scratch")
            os.makedirs(scratch, exist_ok=True)
            try:
                registry_cases(scratch)
            finally:
                shutil.rmtree(scratch, ignore_errors=True)
    finally:
        shutil.rmtree(top)
    check(open(vs.LEDGER, "rb").read() == committed, "committed versions.json untouched")
    print(f"\n{ok} ok, {fail} failed")
    sys.exit(1 if fail else 0)


if __name__ == "__main__":
    main()
