"""json.dump to a temp file beside `path`, then os.replace: a reader sees the old
file or the new one, never a truncated one. Returns the sha256 of the bytes
written, so an index can record a file's content digest without reading it back."""
import hashlib
import json
import os
import socket
import threading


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
            w = _Hashed(fh)
            json.dump(obj, w, **kw)
            w.flush()
        os.replace(tmp, path)
        return w.h.hexdigest()
    except BaseException:
        try:
            os.remove(tmp)
        except OSError:
            pass
        raise
