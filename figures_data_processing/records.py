"""The single reader and writer of saved records.

A record is one file, `<kind>_<key>.rec`, in layout.memo_dir(store, kind):

    line 1  provenance JSON: kind, version, code, parts, inputs, content, ...
    line 2  the data as JSON

`content` is the sha256 of line 2's bytes, so a downstream key that names this
record by content is indifferent to when, where or by which commit it was made.
The key carries the record kind's version and the input records' content digests,
never upstream code and never an mtime (tar keeps whole seconds only).
"""
import contextlib
import datetime
import functools
import hashlib
import importlib.metadata
import json
import os
import platform
import socket
import subprocess
import sys
import threading

import layout

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
EXT = ".rec"
WRITE_FAILS = []          # saves that failed in this process; the warm scripts fail on any
_only = threading.local()


class RecordConflict(RuntimeError):
    pass


class CorruptRecord(RuntimeError):
    pass


class NotCached(LookupError):
    pass


def key(kind, version, parts, inputs=None):
    """16 hex over [kind, version, parts, input content digests by name]."""
    raw = json.dumps([kind, str(version), parts, sorted((inputs or {}).items())],
                     sort_keys=True, default=str)
    return hashlib.sha256(raw.encode()).hexdigest()[:16]


def path(store, kind, k):
    return os.path.join(layout.memo_dir(store, kind), f"{kind}_{k}{EXT}")


def exists(store, kind, k):
    return os.path.exists(path(store, kind, k))


def _lines(f):
    with open(f, "rb") as fh:
        head = fh.readline()
        body = fh.read()
    return head, body[:-1] if body.endswith(b"\n") else body


def provenance(store, kind, k):
    """Line 1 only; line 2 is never read."""
    with open(path(store, kind, k), "rb") as fh:
        return json.loads(fh.readline())


def content_digest(store, kind, k):
    return provenance(store, kind, k)["content"]


def load(store, kind, k):
    """The data, checked against the content digest line 1 records."""
    f = path(store, kind, k)
    head, body = _lines(f)
    if hashlib.sha256(body).hexdigest() != json.loads(head)["content"]:
        raise CorruptRecord(f"{f}: line 2 does not match its content digest")
    return json.loads(body)


@functools.lru_cache(maxsize=1)
def _git():
    def run(*a):
        return subprocess.run(["git", "-C", ROOT, *a], capture_output=True, text=True,
                              timeout=10, check=True).stdout
    try:
        return dict(commit=run("rev-parse", "HEAD").strip(),
                    dirty=bool(run("status", "--porcelain", "--untracked-files=no").strip()))
    except Exception:                                            # noqa: BLE001
        return dict(commit=None, dirty=None)


@functools.lru_cache(maxsize=1)
def _env():
    import versions

    def ver(p):
        try:
            return importlib.metadata.version(p)
        except importlib.metadata.PackageNotFoundError:
            return None
    return dict(package=versions.package_version(),
                libs=dict(python=platform.python_version(), numpy=ver("numpy"),
                          scipy=ver("scipy"), pandas=ver("pandas")),
                host=socket.gethostname())


def provenance_of(kind, version, code, parts, inputs, exp, body):
    """Line 1 for data serialised as `body` (bytes)."""
    e = _env()
    return dict(kind=kind, version=str(version), code=code, parts=parts,
                inputs=dict(sorted((inputs or {}).items())),
                content=hashlib.sha256(body).hexdigest(),
                experiment=dict(name=getattr(exp, "name", None), stamp=getattr(exp, "stamp", None)),
                package=e["package"], git=_git(), libs=e["libs"], host=e["host"],
                time=datetime.datetime.now().astimezone().isoformat(timespec="seconds"))


def _body(data):
    return json.dumps(data, separators=(",", ":")).encode()


def save(store, kind, k, data, version, code=None, parts=None, inputs=None, exp=None):
    """Write a record atomically and return its path. An existing record with
    the same content is kept; one with other content raises RecordConflict."""
    body = _body(data)
    head = json.dumps(provenance_of(kind, version, code, parts, inputs, exp, body),
                      default=str).encode()
    f = path(store, kind, k)
    os.makedirs(os.path.dirname(f), exist_ok=True)
    tmp = f"{f}.{socket.gethostname()}.{os.getpid()}.{threading.get_ident()}.tmp"
    try:
        with open(tmp, "wb") as fh:
            fh.write(head + b"\n" + body + b"\n")
        try:
            os.link(tmp, f)             # exclusive: fails if a writer got there first
        except FileExistsError:
            pass
        except OSError:                 # no hard links here: best effort
            if not os.path.exists(f):
                os.replace(tmp, f)
    finally:
        try:
            os.remove(tmp)
        except OSError:
            pass
    have = content_digest(store, kind, k)
    want = hashlib.sha256(body).hexdigest()
    if have != want:
        raise RecordConflict(f"{f}: already holds content {have[:12]}, this writer made "
                             f"{want[:12]} for the same key: two writers disagree")
    return f


@contextlib.contextmanager
def cached_only():
    """Within this block, on this thread, a missing record raises NotCached."""
    prev = getattr(_only, "on", False)
    _only.on = True
    try:
        yield
    finally:
        _only.on = prev


def fetch(kind, parts, exp, entry, inputs, version, code=None):
    """(data, cached): the saved record, else entry() computed and saved.
    `exp` is an experiment.Experiment; `code` the entry's digest, for line 1."""
    k = key(kind, version, parts, inputs)
    if exists(exp.store, kind, k):
        return load(exp.store, kind, k), True
    if getattr(_only, "on", False):
        raise NotCached(f"{kind} {k}: not computed yet for this experiment and these settings")
    data = json.loads(_body(entry()))      # served as a hit would serve it
    try:
        save(exp.store, kind, k, data, version, code, parts, inputs, exp)
    except OSError as exc:
        WRITE_FAILS.append(f"{path(exp.store, kind, k)}: {type(exc).__name__}: {exc}")
        print(f"[records] NOT SAVED {kind} {k}: {type(exc).__name__}: {exc}", file=sys.stderr, flush=True)
    return data, False


def get(kind, parts, exp, entry, inputs, version, code=None):
    """The saved record, else entry() computed and saved."""
    return fetch(kind, parts, exp, entry, inputs, version, code)[0]
