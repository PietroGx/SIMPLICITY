"""The ledger of record kinds: which code digests compute the same saved records.

versions.json maps each record kind to its versions; a version holds a set of
code digests (codehash.closure_digest of the kind's entry), each with the Python
version that computed it, since the AST dump can differ between interpreters. A
digest joins an existing version only when the kind's records on the fixture are
byte-identical and every changed closure member ran there; different records
open a new version. A digest absent from the ledger keys its records as
`dev-<digest>`, so an unproven edit recomputes rather than serving an old answer.

    python -I figures_data_processing/versions.py check          # fails on an unledgered digest
    python -I figures_data_processing/versions.py prove [KIND ...]   # none: every unledgered kind
    python -I figures_data_processing/versions.py prove --init   # every kind at version 1
    python -I figures_data_processing/versions.py digests > F    # this interpreter's digests
    python -I figures_data_processing/versions.py add --from F  # another interpreter's, same commit
    python -I figures_data_processing/versions.py files          # repository files in any closure
    python -I figures_data_processing/versions.py marker         # versions.marker() as JSON
    python -I figures_data_processing/versions.py surface [--record]
"""
import hashlib
import json
import os
import platform
import re
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
LEDGER = os.path.join(HERE, "versions.json")
PINS = os.path.join(HERE, "test_reference_refactor")
# what the suite (SIMPLICITY-suite tools/studio/server.py) calls: module -> names
SURFACE = {
    "panels": ("index", "run_index", "run_file", "panel", "episode_view", "across", "across_ci",
               "across_size", "build_run", "run_daily", "code_hash", "_memo"),
    "explore": ("explore", "explore_panel", "_xmemo", "_seed_names"),
    "outbreaks": ("outbreaks", "outbreak_grid"),
    "clades": ("run_clades", "scenario_clades", "clade_counts"),
    "compute": ("code_hash",),
    "sweep": ("store_dir",),
    "layout": ("exp_tag", "root_of", "legacy_stores"),
    "experiment": ("Experiment.of",),
    "records": ("cached_only",),
}


class ProofRefused(RuntimeError):
    pass


def interpreter():
    return platform.python_version()


def load(path=LEDGER):
    with open(path) as fh:
        led = json.load(fh)
    led.setdefault("kinds", {})
    for vs in led["kinds"].values():
        for v in vs:
            if isinstance(v["digests"], list):
                v["digests"] = {d: None for d in v["digests"]}
    return led


def _write(led, path):
    for vs in led["kinds"].values():
        vs.sort(key=lambda v: v["version"])
        for v in vs:
            v["digests"] = dict(sorted(v["digests"].items()))
    tmp = f"{path}.{os.getpid()}.tmp"
    with open(tmp, "w") as fh:
        json.dump(led, fh, indent=2, sort_keys=True)
        fh.write("\n")
    os.replace(tmp, path)


def ledgered(kind, digest, led=None, path=LEDGER):
    """The version int holding `digest` for `kind`, else None."""
    led = led or load(path)
    for v in led["kinds"].get(kind, []):
        if digest in v["digests"]:
            return v["version"]
    return None


def version_of(kind, digest, led=None, path=LEDGER):
    """The ledgered version as a string, else `dev-<digest>`."""
    v = ledgered(kind, digest, led, path)
    return f"dev-{digest}" if v is None else str(v)


def check(current, path=LEDGER):
    """Record kinds of `current` ({kind: digest}) whose digest is not ledgered."""
    led = load(path)
    return sorted(s for s, d in current.items() if ledgered(s, d, led) is None)


def prove(kind, digest, old_output, new_output, changed_lines_ran, path=LEDGER, not_ran=(), python=None):
    """Ledger `digest` from one fixture comparison and return its version int.

    Identical bytes and every changed closure member ran: the digest joins the
    latest version. Identical but a changed member did not run: refused, since
    the fixture did not exercise the edit. Different bytes: a new version."""
    led = load(path)
    have = ledgered(kind, digest, led)
    if have is not None:
        return have
    vs = led["kinds"].setdefault(kind, [])
    py = python or interpreter()
    if old_output == new_output:
        if not changed_lines_ran:
            raise ProofRefused(
                f"{kind}: output is byte-identical on the fixture, but a changed line never ran there "
                f"({', '.join(not_ran) or 'unnamed'}), so identical output proves nothing about it. Extend "
                f"the fixture to reach the change, or accept a new version.")
        if vs:
            vs[-1]["digests"][digest] = py
        else:
            vs.append(dict(version=1, digests={digest: py}))
    else:
        vs.append(dict(version=max((v["version"] for v in vs), default=0) + 1, digests={digest: py}))
    _write(led, path)
    return ledgered(kind, digest, path=path)


def prove_with(kind, digest, run, path=LEDGER):
    """prove() with the fixture recomputation injected: `run(kind)` returns
    (old output bytes, new output bytes, every changed line ran[, members that did not run])."""
    old, new, ran, *rest = run(kind)
    return prove(kind, digest, old, new, ran, path, not_ran=rest[0] if rest else ())


def init(current, path=LEDGER, python=None):
    """Ledger each digest of `current` as version 1 where the record kind has no
    version yet. Returns {kind: what happened}."""
    led = load(path)
    out = {}
    for s, d in sorted(current.items()):
        vs = led["kinds"].get(s)
        if not vs:
            led["kinds"][s] = [dict(version=1, digests={d: python or interpreter()})]
            out[s] = "version 1"
        elif ledgered(s, d, led) is not None:
            out[s] = f"already version {ledgered(s, d, led)}"
        else:
            out[s] = "kept: record kind has versions, this digest is not in them (prove it)"
    _write(led, path)
    return out


def git_state(root=ROOT):
    """{commit, dirty}: dirty if a tracked file is modified."""
    def run(*a):
        return subprocess.run(["git", "-C", root, *a], capture_output=True, text=True,
                              timeout=20, check=True).stdout
    try:
        return dict(commit=run("rev-parse", "HEAD").strip(),
                    dirty=bool(run("status", "--porcelain", "--untracked-files=no").strip()))
    except Exception:                                            # noqa: BLE001
        return dict(commit=None, dirty=None)


def digests_doc(current=None):
    """What `versions.py digests` prints: interpreter, git state, {kind: digest}."""
    return dict(python=interpreter(), git=git_state(),
                digests=dict(sorted((_registry() if current is None else current).items())))


def add(doc, current=None, path=LEDGER, git=None):
    """Add another interpreter's digests (`doc`, from `versions.py digests` there)
    to the version this checkout's digest of each kind holds. Refused unless
    `doc` was made at this checkout's commit, both trees are clean, and every
    kind of this checkout is ledgered. Returns {kind: what happened}."""
    here = git or git_state()
    there = doc.get("git") or {}
    if not here.get("commit") or there.get("commit") != here["commit"]:
        raise ProofRefused(f"digests made at commit {there.get('commit')}, this checkout is at "
                           f"{here.get('commit')}: check out the same commit on both machines")
    if there.get("dirty") is not False or here.get("dirty") is not False:
        raise ProofRefused("a tree with modified tracked files on either machine: its digests "
                           "cannot be tied to the commit")
    cur = _registry() if current is None else current
    led = load(path)
    miss = [k for k, d in cur.items() if ledgered(k, d, led) is None]
    if miss:
        raise ProofRefused(f"not ledgered here: {', '.join(sorted(miss))} (versions.py prove first)")
    out = {}
    for k, d in sorted(doc["digests"].items()):
        if k not in cur:
            raise ProofRefused(f"{k}: not a record kind of this checkout")
        v = ledgered(k, cur[k], led)
        have = ledgered(k, d, led)
        if have is not None and have != v:
            raise ProofRefused(f"{k}: digest {d} is version {have} already, this checkout is at {v}")
        entry = next(x for x in led["kinds"][k] if x["version"] == v)
        out[k] = f"version {v}: {d} ({doc['python']})" + (" already there" if d in entry["digests"] else " added")
        entry["digests"][d] = entry["digests"].get(d) or doc["python"]
    _write(led, path)
    return out


def package_version(root=ROOT):
    """The version in this checkout's setup.py, not the installed one's."""
    with open(os.path.join(root, "setup.py")) as fh:
        m = re.search(r"""\bversion\s*=\s*['"]([^'"]+)['"]""", fh.read())
    if not m:
        raise LookupError(f"no version= in {root}/setup.py")
    return m.group(1)


def ledger_digest(path=LEDGER):
    """Digest of the ledger's content, indifferent to its formatting."""
    raw = json.dumps(load(path), sort_keys=True, separators=(",", ":"))
    return hashlib.sha256(raw.encode()).hexdigest()[:12]


def _registry():
    """{kind: current digest} from the record-kind registry."""
    for p in (HERE, ROOT):
        if p not in sys.path:
            sys.path.insert(0, p)
    try:
        import kinds
    except ImportError:
        raise SystemExit("[versions] no record-kind registry (figures_data_processing/kinds.py)") from None
    return kinds.digests()


def marker(current=None, path=LEDGER, root=ROOT):
    """What this checkout produces: package, api, {kind: version}, ledger digest.
    `current` is {kind: digest}; None reads the record-kind registry."""
    led = load(path)
    cur = _registry() if current is None else current
    return dict(package=package_version(root), api=led["api"],
                kinds={s: version_of(s, d, led) for s, d in sorted(cur.items())},
                ledger=ledger_digest(path))


def _shape(o, at=""):
    """Key paths of a JSON value, list items merged as []."""
    if isinstance(o, dict):
        return {p for k, v in o.items() for p in {f"{at}.{k}"} | _shape(v, f"{at}.{k}")}
    if isinstance(o, list):
        return {p for v in o for p in _shape(v, f"{at}[]")}
    return set()


def surface(pins=PINS):
    """(digest, detail) of what the suite relies on: each SURFACE function's
    parameter names in order, and the key paths of every pinned fixture answer."""
    import importlib
    import inspect
    for p in (HERE, os.path.join(HERE, "prep"), ROOT):
        if p not in sys.path:
            sys.path.insert(0, p)
    sig = {}
    for mod, names in sorted(SURFACE.items()):
        m = importlib.import_module(mod)
        for n in names:
            f = m
            for a in n.split("."):
                f = getattr(f, a)
            f = inspect.unwrap(f)
            sig[f"{mod}.{n}"] = list(inspect.signature(f).parameters)
    keys = {}
    for f in sorted(os.listdir(pins)):
        if f.endswith(".json") and not f.startswith("_"):
            with open(os.path.join(pins, f)) as fh:
                keys[f[:-5]] = sorted(_shape(json.load(fh)))
    detail = dict(functions=sig, answers=keys)
    return hashlib.sha256(json.dumps(detail, sort_keys=True).encode()).hexdigest()[:12], detail


def record_surface(path=LEDGER, pins=PINS):
    """Store today's surface digest; refused when it moved and api did not go up."""
    led = load(path)
    d, _ = surface(pins)
    have = led.get("surface") or {}
    if have.get("digest") == d:
        return d
    if have and led["api"] <= have.get("api", 0):
        raise ProofRefused(f"the surface moved ({have.get('digest')} -> {d}) and api is still {led['api']}: "
                           f"raise api in versions.json, tell the suite, then record")
    led["surface"] = dict(api=led["api"], digest=d)
    _write(led, path)
    return d


def files():
    """Repository files holding any closure member of any record kind, sorted."""
    _registry()
    import kinds
    return sorted({k.split(":", 1)[0] for kd in kinds.KINDS for k in kinds.names(kd)})


def main(argv=None):
    import argparse
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    sub.add_parser("check", help="fail if a record kind's current digest is not ledgered")
    p = sub.add_parser("prove", help="ledger record kinds' current digests from the fixture")
    p.add_argument("kind", nargs="*", help="none: every unledgered kind")
    p.add_argument("--init", action="store_true",
                   help="ledger every current digest as version 1 and write the fixture reference")
    p.add_argument("--report", default=None, help="keep the fixture pass's report (JSON) here")
    sub.add_parser("digests", help="print interpreter, git state and {kind: digest} as JSON")
    a_ = sub.add_parser("add", help="add another interpreter's digests (same commit, clean trees)")
    a_.add_argument("--from", dest="src", required=True)
    sub.add_parser("files", help="print the repository files in any kind's closure")
    sub.add_parser("marker", help="print versions.marker() as JSON")
    s = sub.add_parser("surface", help="print the surface digest; --record stores it")
    s.add_argument("--record", action="store_true")
    a = ap.parse_args(argv)
    if a.cmd == "files":
        print("\n".join(files()))
        return 0
    if a.cmd == "surface":
        if a.record:
            print(f"[versions] surface {record_surface()} recorded at api {load()['api']}")
            return 0
        d, _ = surface()
        have = load().get("surface") or {}
        print(f"[versions] surface {d}; recorded {have.get('digest')} at api {have.get('api')}")
        return 0 if have.get("digest") == d else 1
    cur = _registry()
    if a.cmd == "digests":
        print(json.dumps(digests_doc(cur), indent=1, sort_keys=True))
        return 0
    if a.cmd == "marker":
        print(json.dumps(marker(cur), sort_keys=True))
        return 0
    if a.cmd == "add":
        with open(a.src) as fh:
            doc = json.load(fh)
        try:
            out = add(doc, cur)
        except ProofRefused as e:
            print(f"[versions] REFUSED: {e}", file=sys.stderr)
            return 1
        for k, what in out.items():
            print(f"[versions] {k}: {what}")
        return 0
    if a.cmd == "check":
        bad = check(cur)
        for s in bad:
            print(f"[versions] {s}: digest {cur[s]} is not ledgered (records key as dev-{cur[s]}); "
                  f"on the fixture machine: python -I figures_data_processing/versions.py prove {s}")
        print(f"[versions] {len(cur) - len(bad)} of {len(cur)} record kinds ledgered ({interpreter()})")
        return 1 if bad else 0
    import kinds
    if a.init:
        rep = kinds.fixture_pass(a.report)
        for s, what in init(cur).items():
            print(f"[versions] {s}: {what}")
        kinds.write_reference(rep, [k for k in cur if ledgered(k, cur[k]) == 1])
        print(f"[versions] reference {os.path.relpath(kinds.REFERENCE, ROOT)} written")
        return 0
    want = a.kind or check(cur)
    bad = [k for k in want if k not in cur]
    if bad:
        ap.error(f"not record kinds: {', '.join(bad)}")
    if not want:
        print("[versions] every record kind is ledgered; nothing to prove")
        return 0
    rep, rc = kinds.fixture_pass(a.report), 0
    for k in [k for k in kinds.KINDS if k in want]:
        try:
            v = prove_with(k, cur[k], lambda kind: kinds.fixture_run(kind, rep))
        except ProofRefused as e:
            print(f"[versions] REFUSED {e}", file=sys.stderr)
            rc = 1
            continue
        kinds.write_reference(rep, [k])
        print(f"[versions] {k}: digest {cur[k]} is version {v}")
    return rc


if __name__ == "__main__":
    sys.path[:0] = [HERE, ROOT]
    sys.exit(main())
