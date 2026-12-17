"""A store's large text files, gzip-compressed on disk under their own name.

Every reader of a saved record (.rec), a clade build's clades_<scenario>.json,
a runs/ file or a tx/ file goes through here and gets the same content whether
the file is compressed or plain, told apart by the gzip magic bytes. Writers
compress. A content digest is always over the uncompressed bytes, so no key
depends on how a file is stored.

gzip level 6, mtime 0, no file name in the header: the same content gives the
same bytes (with one zlib). index.json and experiment.json stay plain.
"""
import gzip
import hashlib
import json
import os

MAGIC = b"\x1f\x8b"
LEVEL = 6
PLAIN = ("index.json", "experiment.json")
CHUNK = 1 << 20


def compressed(path):
    """Whether a file of this name is kept compressed."""
    n = os.path.basename(path)
    return n.endswith(".rec") or n.endswith(".json") and n not in PLAIN


def is_gz(path):
    with open(path, "rb") as fh:
        return fh.read(2) == MAGIC


class _Gz(gzip.GzipFile):
    def __init__(self, fh):
        super().__init__(fileobj=fh, mode="rb")
        self._fh = fh

    def close(self):
        try:
            super().close()
        finally:
            self._fh.close()


def reader(path):
    """The file's content as a binary stream, compressed on disk or not. One
    open: the file sniffed is the file read, whatever replaces it meanwhile."""
    fh = open(path, "rb")
    try:
        z = fh.read(2) == MAGIC
        fh.seek(0)
    except BaseException:
        fh.close()
        raise
    return _Gz(fh) if z else fh


def read(path):
    with reader(path) as fh:
        return fh.read()


def load(path):
    """The file's JSON."""
    return json.loads(read(path))


def gz(fh):
    """A gzip stream writing into the open binary file `fh`; close it before `fh`."""
    return gzip.GzipFile(filename="", fileobj=fh, mode="wb", compresslevel=LEVEL, mtime=0)


def writer(fh, path):
    """What to write `path`'s content to, given its open binary file: a gzip
    stream when the name is kept compressed, else `fh` itself."""
    return gz(fh) if compressed(path) else fh


def write(path, data, like=None):
    """`data` (bytes) to `path`, compressed when the name `like` (`path` by
    default) is kept so; not atomic."""
    with open(path, "wb") as fh:
        w = writer(fh, like or path)
        w.write(data)
        if w is not fh:
            w.close()


def put(src, path, like=None):
    """Stream `src` (binary, a file as stored anywhere) to `path` as a store
    keeps it: compressed when the name `like` (`path` by default) is kept so
    and the stream is not compressed already; else byte for byte."""
    head = src.read(2)
    with open(path, "wb") as fh:
        w = gz(fh) if compressed(like or path) and head != MAGIC else fh
        w.write(head)
        for b in iter(lambda: src.read(CHUNK), b""):
            w.write(b)
        if w is not fh:
            w.close()


def digest(path):
    """(bytes, sha256) of the file's content."""
    h, n = hashlib.sha256(), 0
    with reader(path) as fh:
        for b in iter(lambda: fh.read(CHUNK), b""):
            h.update(b)
            n += len(b)
    return n, h.hexdigest()
