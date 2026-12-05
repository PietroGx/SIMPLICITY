"""Read-offs of Figure 1's built data, outside fig1.py so that adding one does
not change fig1's SOURCES hash and mark every built fig1 stale.

half50 on each panel A curve: the first day after the curve's first maximum
with p < 0.5 (the studio page's f1Half50), null when the curve never reaches
0.5 or never falls below it."""
import fig1


def half50(t, p):
    p = list(p)
    if not p or max(p) < 0.5:
        return None
    top = p.index(max(p))
    return next((t[i] for i in range(top + 1, len(p)) if p[i] < 0.5), None)


def load(store):
    out = fig1.load(store)
    for c in out["A"]["curves"]:
        c["half50"] = half50(c["t"], c["p"])
    return out
