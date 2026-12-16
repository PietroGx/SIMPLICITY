"""The ledger of record kinds: which code digests compute the same saved records.

versions.json maps each record kind to its versions, each a flat set of code digests
(codehash.closure_digest of the record kind's entry). A digest joins an existing
version only when the kind's output on the fixture is byte-identical and every
changed line ran there; a different output opens a new version. A digest absent
from the ledger keys its records as `dev-<digest>`, so an unproven edit
recomputes rather than serving an old answer. One version may hold a digest per
Python minor version, since the AST dump can differ between interpreters.

    python -I figures_data_processing/versions.py check
    python -I figures_data_processing/versions.py prove --init
"""
import hashlib
import json
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
LEDGER = os.path.join(HERE, "versions.json")


class ProofRefused(RuntimeError):
    pass


def load(path=LEDGER):
    with open(path) as fh:
        led = json.load(fh)
    led.setdefault("kinds", {})
    return led


def _write(led, path):
    for vs in led["kinds"].values():
        vs.sort(key=lambda v: v["version"])
        for v in vs:
            v["digests"] = sorted(set(v["digests"]))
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


def prove(kind, digest, old_output, new_output, changed_lines_ran, path=LEDGER):
    """Ledger `digest` from one fixture comparison and return its version int.

    Identical bytes and every changed line ran: the digest joins the latest
    version. Identical but a changed line did not run: refused, since the
    fixture did not exercise the edit. Different bytes: a new version."""
    led = load(path)
    have = ledgered(kind, digest, led)
    if have is not None:
        return have
    vs = led["kinds"].setdefault(kind, [])
    if old_output == new_output:
        if not changed_lines_ran:
            raise ProofRefused(
                f"{kind}: output is byte-identical on the fixture, but a changed line "
                f"never ran there, so identical output proves nothing about it. Extend "
                f"the fixture to reach the change, or accept a new version.")
        if vs:
            vs[-1]["digests"].append(digest)
        else:
            vs.append(dict(version=1, digests=[digest]))
    else:
        vs.append(dict(version=max((v["version"] for v in vs), default=0) + 1, digests=[digest]))
    _write(led, path)
    return ledgered(kind, digest, path=path)


def prove_with(kind, digest, run, path=LEDGER):
    """prove() with the fixture recomputation injected: `run(kind)` returns
    (old output bytes, new output bytes, every changed line ran)."""
    old, new, ran = run(kind)
    return prove(kind, digest, old, new, ran, path)


def init(current, path=LEDGER):
    """Ledger each digest of `current` as version 1 where the record kind has no
    version yet. Returns {kind: what happened}."""
    led = load(path)
    out = {}
    for s, d in sorted(current.items()):
        vs = led["kinds"].get(s)
        if not vs:
            led["kinds"][s] = [dict(version=1, digests=[d])]
            out[s] = "version 1"
        elif ledgered(s, d, led) is not None:
            out[s] = f"already version {ledgered(s, d, led)}"
        else:
            out[s] = "kept: record kind has versions, this digest is not in them (prove it)"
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
    """{kind: current digest} from the record-kind registry (step 3: kinds.digests())."""
    try:
        import kinds
    except ImportError:
        raise SystemExit("[versions] no record-kind registry (figures_data_processing/kinds.py) yet") from None
    return kinds.digests()


def marker(current=None, path=LEDGER, root=ROOT):
    """What this checkout produces: package, api, {kind: version}, ledger digest.
    `current` is {kind: digest}; None reads the record-kind registry."""
    led = load(path)
    cur = _registry() if current is None else current
    return dict(package=package_version(root), api=led["api"],
                kinds={s: version_of(s, d, led) for s, d in sorted(cur.items())},
                ledger=ledger_digest(path))


def main(argv=None):
    import argparse
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    sub.add_parser("check", help="fail if a record kind's current digest is not ledgered")
    p = sub.add_parser("prove", help="ledger a record kind's current digest from the fixture")
    p.add_argument("kind", nargs="?")
    p.add_argument("--init", action="store_true", help="ledger every current digest as version 1")
    a = ap.parse_args(argv)
    cur = _registry()
    if a.cmd == "check":
        bad = check(cur)
        for s in bad:
            print(f"[versions] {s}: digest {cur[s]} is not ledgered (records key as dev-{cur[s]})")
        print(f"[versions] {len(cur) - len(bad)} of {len(cur)} record kinds ledgered")
        return 1 if bad else 0
    if a.init:
        for s, what in init(cur).items():
            print(f"[versions] {s}: {what}")
        return 0
    if not a.kind:
        ap.error("prove needs a record kind or --init")
    import kinds
    v = prove_with(a.kind, cur[a.kind], kinds.fixture_run)
    print(f"[versions] {a.kind}: digest {cur[a.kind]} is version {v}")
    return 0


if __name__ == "__main__":
    sys.path[:0] = [HERE, ROOT]
    sys.exit(main())
