"""json.dump to a temp file beside `path`, then os.replace: a reader sees the old
file or the new one, never a truncated one. Returns the sha256 of the JSON
bytes, so an index can record a file's content digest without reading it back.
The file is gzip-compressed when storefile keeps its name so; the digest is of
the JSON either way."""
import hashlib
import json
import os
import socket
import sys
import threading

_UP = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if _UP not in sys.path:
    sys.path.append(_UP)
import storefile as sf


class _Hashed:
    def __init__(self, fh):
        self.fh, self.h, self.buf, self.n = fh, hashlib.sha256(), [], 0

    def write(self, s):
        self.buf.append(s)
        self.n += len(s)
        if self.n > 1 << 20:
            self.flush()

    def flush(self):
        b = "".join(self.buf).encode()
        self.h.update(b)
        self.fh.write(b)
        self.buf, self.n = [], 0


def dump_atomic(obj, path, **kw):
    tmp = f"{path}.{socket.gethostname()}.{os.getpid()}.{threading.get_ident()}.tmp"
    try:
        with open(tmp, "wb") as fh:
            out = sf.writer(fh, path)
            w = _Hashed(out)
            json.dump(obj, w, **kw)
            w.flush()
            if out is not fh:
                out.close()
        os.replace(tmp, path)
        return w.h.hexdigest()
    except BaseException:
        try:
            os.remove(tmp)
        except OSError:
            pass
        raise
