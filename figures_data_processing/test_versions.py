"""versions.py on a throwaway ledger: alias on identical output, a new version
on different output, refusal when a changed line did not run, check, dev-
versions, MARKER. Never writes the committed versions.json.

    python -I figures_data_processing/test_versions.py [--dir DIR]
"""
import argparse, hashlib, json, os, shutil, sys, tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path[:0] = [ROOT, HERE]
import versions as vs

ok = fail = 0


def check(cond, what):
    global ok, fail
    ok, fail = ok + bool(cond), fail + (not cond)
    print(f"  {'ok  ' if cond else 'FAIL'} {what}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dir", default=None)
    a = ap.parse_args()
    top = tempfile.mkdtemp(prefix="test_versions_", dir=a.dir)
    committed = open(vs.LEDGER, "rb").read()
    try:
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
        led = vs.load(L)
        check(led["kinds"]["test_p2"] == [{"version": 1, "digests": ["d_p2_a", "d_p2_b"]}],
              "one version holds a flat set of digests")
        try:
            vs.prove("test_p2", "d_p2_c", b"same", b"same", False, L)
            refused = False
        except vs.ProofRefused as e:
            refused = "never ran" in str(e)
        check(refused and vs.version_of("test_p2", "d_p2_c", path=L).startswith("dev-"),
              "identical but a changed line did not run: refused, nothing ledgered")
        v = vs.prove("test_p2", "d_p2_d", b"old", b"new", True, L)
        check(v == 2 and vs.version_of("test_p2", "d_p2_d", path=L) == "2", "different output: version 2")
        v = vs.prove_with("test_p2", "d_p2_e", lambda s: (b"x", b"x", True), L)
        check(v == 2, "prove_with: identical on the injected run joins the latest version (2)")
        check(vs.prove("test_p2", "d_p2_a", b"a", b"b", True, L) == 1, "an already ledgered digest keeps its version")
        check(vs.prove("test_new", "d_n", b"a", b"a", True, L) == 1, "first proof of a new record kind is version 1")

        print("check:")
        check(vs.check({"test_p2": "d_p2_e", "test_daily": "d_daily_a"}, L) == [], "all ledgered: []")
        check(vs.check({"test_p2": "d_p2_zz", "test_daily": "d_daily_a"}, L) == ["test_p2"],
              "unledgered digest listed")
        import subprocess
        r = subprocess.run([sys.executable, "-I", "-c",
                            "import sys; sys.path[:0]=[%r,%r]; import versions, types; "
                            "sys.modules['kinds']=types.SimpleNamespace(digests=lambda: {'test_x': 'nope'}); "
                            "sys.exit(versions.main(['check']))" % (ROOT, HERE)],
                           capture_output=True, text=True)
        check(r.returncode == 1 and "test_x" in r.stdout, f"CLI check exits non-zero ({r.returncode})")

        print("MARKER:")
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
    finally:
        shutil.rmtree(top)
    check(open(vs.LEDGER, "rb").read() == committed, "committed versions.json untouched")
    print(f"\n{ok} ok, {fail} failed")
    sys.exit(1 if fail else 0)


if __name__ == "__main__":
    main()
