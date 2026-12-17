#!/usr/bin/env python3
"""Store files compressed on disk (storefile.py), on a throwaway store:

  reads      a saved record and an export file read the same compressed or
             plain: data, line 1, content digest, file digest
  writes     records.save and dump_atomic write gzip; index.json stays plain;
             the digest dump_atomic returns is of the JSON, not of the file
  bytes      the same content twice gives the same bytes: mtime 0, no name
  keys       a record's key and content digest do not move with compression
  convert    compress_store.py: dry run, every file's content kept, a stopped
             pass picked up, fig1/ and patient files untouched

    python -I figures_data_processing/test_storefile.py [--dir DIR]
"""
import argparse, gzip, hashlib, json, os, shutil, sys, tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [HERE, os.path.join(HERE, "prep"), os.path.dirname(HERE)]
import compress_store
import records
import storefile as sf
from atomic_json import dump_atomic

ok = fail = 0


def check(cond, what):
    global ok, fail
    ok, fail = ok + bool(cond), fail + (not cond)
    print(f"  {'ok  ' if cond else 'FAIL'} {what}")


def raw(p):
    with open(p, "rb") as fh:
        return fh.read()


def put(p, data):
    os.makedirs(os.path.dirname(p), exist_ok=True)
    with open(p, "wb") as fh:
        fh.write(data if isinstance(data, bytes) else data.encode())


def tree(root):
    return {os.path.relpath(os.path.join(d, f), root): raw(os.path.join(d, f))
            for d, _, fs in os.walk(root) for f in fs}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dir", default=None)
    a = ap.parse_args()
    top = tempfile.mkdtemp(prefix="test_storefile_", dir=a.dir)
    try:
        store = os.path.join(top, "test_exp_1", "exploration")
        data = dict(kind="test", rows=[dict(seed=f"seed_{i}", v=i / 7) for i in range(400)])

        print("reads and writes")
        k = records.key("daily", "test_1", [7, "control"], {})
        f = records.save(store, "daily", k, data, "test_1", parts=[7, "control"])
        gz_bytes = raw(f)
        check(gz_bytes[:2] == sf.MAGIC and sf.is_gz(f), "records.save writes gzip")
        head, body = gzip.decompress(gz_bytes).split(b"\n")[:2]
        want = hashlib.sha256(body).hexdigest()
        check(records.load(store, "daily", k) == data and records.content_digest(store, "daily", k) == want
              and json.loads(head)["content"] == want == records.digest(data),
              "compressed record: data, line 1 and content digest (of line 2, uncompressed)")
        put(f, gzip.decompress(gz_bytes))
        check(not sf.is_gz(f) and records.load(store, "daily", k) == data
              and records.content_digest(store, "daily", k) == want and records.provenance(store, "daily", k) == json.loads(head),
              "the same record plain reads the same")
        check(records.save(store, "daily", k, data, "test_1") == f and not sf.is_gz(f),
              "saving over a plain record with the same content keeps it")
        other = records.RecordConflict
        try:
            records.save(store, "daily", k, dict(data, kind="test_other"), "test_1")
            other = None
        except records.RecordConflict:
            pass
        check(other, "other content for the same key still raises RecordConflict")

        b = os.path.join(store, "cache", "k7_test__v1")
        os.makedirs(b)
        cf, xf = os.path.join(b, "clades_control.json"), os.path.join(b, "index.json")
        d1 = dump_atomic(data, cf)
        d2 = dump_atomic(dict(params=1), xf, indent=1)
        js = json.dumps(data).encode()
        check(sf.is_gz(cf) and d1 == hashlib.sha256(js).hexdigest() == sf.digest(cf)[1] and sf.digest(cf)[0] == len(js),
              "dump_atomic: clades file gzip, its digest and size those of the JSON")
        check(not sf.is_gz(xf) and json.load(open(xf)) == dict(params=1) and d2 == hashlib.sha256(raw(xf)).hexdigest(),
              "index.json stays plain")
        pf = os.path.join(b, "clades_SOT.json")
        put(pf, js)
        check(sf.load(pf) == sf.load(cf) == data and sf.read(pf) == sf.read(cf) == js, "plain and compressed load the same")
        check(records.file_digest(pf) == records.file_digest(cf) == d1, "records.file_digest is of the content")
        idx = dict(scenarios=["control"], key="x")
        with_gz = records.index_digest(idx, b, ["clades_control.json"])
        put(cf, js)
        records._FILES.clear()
        check(records.index_digest(idx, b, ["clades_control.json"]) == with_gz,
              "a clade build's content digest is the same over a plain or a compressed file")

        print("deterministic bytes")
        dump_atomic(data, cf)
        one = raw(cf)
        os.remove(cf)
        dump_atomic(data, cf)
        check(raw(cf) == one, "dump_atomic twice: the same bytes")
        t1, t2 = os.path.join(top, "test_a.rec"), os.path.join(top, "test_b.rec")
        sf.write(t1, js)
        sf.write(t2, js)
        h = raw(t1)
        check(h == raw(t2) and h[4:8] == b"\0\0\0\0" and h[3] == 0,
              f"storefile.write twice: the same bytes; header mtime 0, no file name (level {sf.LEVEL})")
        check(len(h) < len(js) / 3, f"and smaller: {len(js)} -> {len(h)} bytes")

        print("keys")
        check(records.key("daily", "test_1", [7, "control"], {}) == k and os.path.basename(f) == f"daily_{k}.rec",
              "the key is made of kind, version, parts and inputs: no file is read for it")
        k2 = records.key("across_ci", "test_1", [1], {"daily": records.content_digest(store, "daily", k)})
        sf.write(f, gzip.decompress(gz_bytes))
        check(sf.is_gz(f) and records.key("across_ci", "test_1", [1], {"daily": records.content_digest(store, "daily", k)}) == k2,
              "a key over an input record's content digest is the same, input plain or compressed")

        print("compress_store")
        root = os.path.dirname(store)
        put(pf, js)
        put(cf, js)
        put(f, gzip.decompress(gz_bytes))
        put(f"{store}/runs/control__seed_0.json", js)
        put(f"{store}/runs/index.json", '{"seeds": []}')
        put(f"{store}/tx/tx_control.json", js)
        put(f"{store}/experiment.json", '{"name": "test"}')
        put(f"{root}/fig4/cache/p1_abc.rec", gzip.decompress(gz_bytes))
        put(f"{root}/fig1/fig1.json", js)
        put(f"{root}/fig1/cache/p1_local.rec", b"local\n{}\n")
        put(f"{store}/fig1/inner.json", js)
        put(f"{root}/fig3/cache/patient_intrahost_clock.csv", b"test")
        put(f"{root}/fig1_model/panel_a.npz", b"PK test")
        before = tree(root)
        log = []
        r = compress_store.run(root, dry=True, out=log.append)
        check(tree(root) == before and r["files"] == 6, f"dry run: {r['files']} plain files listed, nothing changed")
        # a pass stopped inside one file: its temp is there, an earlier file is already done
        compress_store.compress(pf)
        put(cf + compress_store.TMP, b"half a file")
        log = []
        r = compress_store.run(store, out=log.append)
        after = tree(root)
        check(set(after) == set(before) and r["files"] == 5 and any("leftover" in l for l in log),
              "a stopped pass picked up: its temp file deleted, the finished file skipped, the rest compressed")
        gzd = [n for n in before if sf.compressed(n) and "fig1" not in n.split(os.sep)]
        check(len(gzd) == 6 and all(sf.is_gz(os.path.join(root, n)) and sf.read(os.path.join(root, n)) == before[n]
                                    for n in gzd), "every record, clades, runs and tx file gzip, content byte-identical")
        same = [n for n in before if n not in gzd]
        check(all(after[n] == before[n] for n in same) and len(same) == 8,
              "index.json, experiment.json, the npz, the patient file and both fig1/ folders byte-identical")
        check(r["after"] < r["before"], f"store {r['before']} -> {r['after']} bytes")
        check(records.load(store, "daily", k) == data and records.content_digest(store, "daily", k) == want,
              "the converted record reads as before")
        t = os.path.getmtime(os.path.join(root, gzd[0]))
        r2 = compress_store.run(root, out=lambda s: None)
        check(r2["files"] == 0 and tree(root) == after and os.path.getmtime(os.path.join(root, gzd[0])) == t,
              "a second pass finds nothing to do")
        real = sf.digest
        sf.digest = lambda p: (0, "test_wrong")
        put(pf, js)
        try:
            compress_store.compress(pf)
            raised = False
        except RuntimeError:
            raised = True
        finally:
            sf.digest = real
        check(raised and raw(pf) == js and not os.path.exists(pf + compress_store.TMP),
              "a copy that does not read back as the original is refused, the file left plain")
    finally:
        shutil.rmtree(top, ignore_errors=True)
    print(f"\n{ok} passed, {fail} failed")
    return 1 if fail else 0


if __name__ == "__main__":
    sys.exit(main())
