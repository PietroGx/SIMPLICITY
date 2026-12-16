"""records.py on a throwaway store: atomic two-line files, agreeing writers,
content digests blind to provenance, keys that survive a tar round trip,
cached_only, and provenance that never reads line 2.

    python -I figures_data_processing/test_records.py [--dir DIR]
"""
import argparse, hashlib, json, os, shutil, sys, tarfile, tempfile, threading

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path[:0] = [ROOT, HERE]
import records as rec
from experiment import Experiment

ok = fail = 0


def check(cond, what):
    global ok, fail
    ok, fail = ok + bool(cond), fail + (not cond)
    print(f"  {'ok  ' if cond else 'FAIL'} {what}")


def raises(exc, fn):
    try:
        fn()
    except exc:
        return True
    return False


def store_of(top, n):
    s = os.path.join(top, f"test_records_#{n}_1", "exploration")
    os.makedirs(s)
    return s


def atomic_cases(top):
    print("atomic write:")
    store = store_of(top, 1)
    k = rec.key("test_stage", "1", ["a", 1])
    f = rec.save(store, "test_stage", k, {"x": [1, 2.5, None]}, "1", code="c0", parts=["a", 1])
    lines = open(f, "rb").read().split(b"\n")
    check(len(lines) == 3 and lines[2] == b"", f"two lines and a newline ({os.path.basename(f)})")
    check(f.endswith(".rec") and os.path.dirname(f).endswith(os.path.join("cache", "_panels")),
          "in layout.memo_dir as <stage>_<key>.rec")
    check(not [n for n in os.listdir(os.path.dirname(f)) if n.endswith(".tmp")], "no .tmp left")
    check(rec.load(store, "test_stage", k) == {"x": [1, 2.5, None]}, "load gives the data")
    k2 = rec.key("test_stage", "1", ["bad"])
    check(raises(TypeError, lambda: rec.save(store, "test_stage", k2, {"x": object()}, "1")),
          "unserialisable data raises")
    check(not rec.exists(store, "test_stage", k2)
          and not [n for n in os.listdir(os.path.dirname(f)) if n.endswith(".tmp")],
          "... and leaves neither a record nor a .tmp")


def writer_cases(top):
    print("two writers:")
    store = store_of(top, 2)
    k = rec.key("test_stage", "1", [7])
    rec.save(store, "test_stage", k, {"v": 1}, "1", code="c1")
    p1 = rec.provenance(store, "test_stage", k)
    check(rec.save(store, "test_stage", k, {"v": 1}, "1", code="c2") and
          rec.provenance(store, "test_stage", k) == p1, "same content: accepted, first record kept")
    check(raises(rec.RecordConflict, lambda: rec.save(store, "test_stage", k, {"v": 2}, "1")),
          "different content for the same key raises RecordConflict")
    check(rec.load(store, "test_stage", k) == {"v": 1}, "... and the record is untouched")
    errs = []
    k3 = rec.key("test_stage", "1", ["race"])

    def w():
        try:
            rec.save(store, "test_stage", k3, {"r": list(range(1000))}, "1")
        except Exception as e:                                   # noqa: BLE001
            errs.append(e)
    ts = [threading.Thread(target=w) for _ in range(8)]
    [t.start() for t in ts]
    [t.join() for t in ts]
    check(not errs and rec.load(store, "test_stage", k3) == {"r": list(range(1000))},
          f"8 concurrent writers of one content: no error ({errs[:1]})")


def digest_cases(top):
    print("content digest:")
    a, b = store_of(top, 3), store_of(top, 4)
    k = rec.key("test_stage", "1", [])
    rec.save(a, "test_stage", k, {"d": [3, 2, 1]}, "1", code="aaa", parts=["p"],
             exp=Experiment("test_a", "1", a))
    rec.save(b, "test_stage", k, {"d": [3, 2, 1]}, "9", code="bbb", parts=["q"],
             exp=Experiment("test_b", "2", b))
    pa, pb = rec.provenance(a, "test_stage", k), rec.provenance(b, "test_stage", k)
    check(pa != pb and pa["content"] == pb["content"], "other provenance, same content digest")
    body = open(rec.path(a, "test_stage", k), "rb").read().split(b"\n")[1]
    check(pa["content"] == hashlib.sha256(body).hexdigest(), "content is sha256 of line 2 bytes")
    want = {"stage", "version", "code", "parts", "inputs", "content", "experiment", "package",
            "git", "libs", "host", "time"}
    check(want <= set(pa) and set(pa["libs"]) == {"python", "numpy", "scipy", "pandas"}
          and pa["experiment"] == {"name": "test_a", "stamp": "1"}, f"provenance fields: {sorted(pa)}")
    check(rec.key("s", "1", [1], {"x": "d1", "y": "d2"}) == rec.key("s", "1", [1], {"y": "d2", "x": "d1"})
          and rec.key("s", "1", [1], {"x": "d1"}) != rec.key("s", "2", [1], {"x": "d1"})
          and rec.key("s", "1", [1], {"x": "d1"}) != rec.key("s", "1", [1], {"x": "d3"}),
          "key: input order free; version and input content move it")
    check(len(rec.key("s", 1, [])) == 16 and rec.key("s", 1, []) == rec.key("s", "1", []), "16 hex, version as string")


def tar_cases(top):
    print("tar round trip:")
    store = store_of(top, 5)
    exp = Experiment.of(store)
    keys = []
    for i in range(5):
        for stage in ("test_stage", "p2"):
            k = rec.key(stage, "1", [i], {"in": f"test_digest_{i}"})
            rec.save(store, stage, k, {"i": i}, "1", exp=exp)
            keys.append((stage, k, i))
    root = os.path.dirname(store)
    arc = os.path.join(top, "test_records_pack.tar.gz")
    with tarfile.open(arc, "w:gz") as t:
        t.add(root, arcname=os.path.basename(root))
    dest = os.path.join(top, "test_records_unpacked")
    with tarfile.open(arc, "r:gz") as t:
        t.extractall(dest, filter="data")
    s2 = os.path.join(dest, os.path.basename(root), "exploration")
    check(all(rec.key(st, "1", [i], {"in": f"test_digest_{i}"}) == k and rec.exists(s2, st, k)
              and rec.load(s2, st, k) == {"i": i} for st, k, i in keys),
          f"{len(keys)} records: same keys, exists true, same data")
    check(os.path.dirname(rec.path(s2, "p2", keys[1][1])).endswith(os.path.join("fig3", "cache")),
          "a figure stage stays routed to its figure (p2 -> fig3/cache)")


def cached_only_cases(top):
    print("cached_only:")
    store = store_of(top, 6)
    exp = Experiment.of(store)
    calls = []

    def entry():
        calls.append(1)
        return {"n": 1}
    with rec.cached_only():
        check(raises(rec.NotCached, lambda: rec.get("test_stage", [1], exp, entry, {}, "1")),
              "a miss raises NotCached")
    check(not calls and not rec.exists(store, "test_stage", rec.key("test_stage", "1", [1])),
          "... and computes nothing")
    d, hit = rec.fetch("test_stage", [1], exp, entry, {}, "1")
    check(d == {"n": 1} and not hit and calls == [1], "outside: computed and saved")
    with rec.cached_only():
        d, hit = rec.fetch("test_stage", [1], exp, entry, {}, "1")
    check(d == {"n": 1} and hit and calls == [1], "inside, after the save: served, not computed")
    other = []
    t = threading.Thread(target=lambda: other.append(raises(rec.NotCached, lambda: rec.get(
        "test_stage", [2], exp, lambda: {"n": 2}, {}, "1"))))
    with rec.cached_only():
        t.start(); t.join()
    check(other == [False], "another thread is not affected")
    d = rec.get("test_stage", [3], exp, lambda: {1: (1, 2)}, {}, "1")
    check(d == {"1": [1, 2]} == rec.get("test_stage", [3], exp, lambda: None, {}, "1"),
          "a miss serves what a hit would (JSON round trip)")


def provenance_cases(top):
    print("provenance reads line 1 only:")
    store = store_of(top, 7)
    k = rec.key("test_stage", "1", ["lazy"])
    f = rec.save(store, "test_stage", k, {"big": 1}, "1", code="c")
    head = open(f, "rb").readline()
    with open(f, "wb") as fh:
        fh.write(head + b"{this is not json\n")
    check(rec.provenance(store, "test_stage", k)["code"] == "c"
          and rec.content_digest(store, "test_stage", k) == json.loads(head)["content"],
          "line 2 invalid JSON: provenance and content_digest still read")
    check(raises(rec.CorruptRecord, lambda: rec.load(store, "test_stage", k)),
          "load notices line 2 does not match its digest")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dir", default=None)
    a = ap.parse_args()
    top = tempfile.mkdtemp(prefix="test_records_", dir=a.dir)
    try:
        atomic_cases(top)
        writer_cases(top)
        digest_cases(top)
        tar_cases(top)
        cached_only_cases(top)
        provenance_cases(top)
    finally:
        shutil.rmtree(top)
    print(f"\n{ok} ok, {fail} failed")
    sys.exit(1 if fail else 0)


if __name__ == "__main__":
    main()
