"""json.dump to a temp file beside `path`, then os.replace: a reader sees the old
file or the new one, never a truncated one."""
import json
import os
import socket


def dump_atomic(obj, path, **kw):
    tmp = f"{path}.{socket.gethostname()}.{os.getpid()}.tmp"
    try:
        with open(tmp, "w") as fh:
            json.dump(obj, fh, **kw)
        os.replace(tmp, path)
    except BaseException:
        try:
            os.remove(tmp)
        except OSError:
            pass
        raise
