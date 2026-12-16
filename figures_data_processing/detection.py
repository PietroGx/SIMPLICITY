"""Episode, peak and hidden-time detection under explicit rules: pure functions
on arrays, shared by the explore_panel record kind (explore.py) and the derived
value views.explore. No file is opened here and no record is read.

    smooth      the series the peaks are found on
    episodes    (height, [(start, peak, censored)]) under the rules
    widths      each passing peak's width at half prominence
    detect      smooth + episodes + clade_preprocess.rise_of
    _cross      where hidden time ends (N infected hosts, held)
    _pre        the highest value between the anchor and an episode's start
    _slice, _trunc    what the burn-in day lets through

explore.py documents the rules and reads them from a request (read_params).
"""
import numpy as np
from scipy.ndimage import gaussian_filter1d, median_filter
from scipy.signal import find_peaks, peak_widths, savgol_filter

import clade_preprocess as cp

KERNELS = ("box", "gauss", "savgol", "median", "none")
SPACES = ("lin", "log")
STARTS = ("trough", "frac", "base")
ANCHORS = ("emergence", "transmission")
# which clades the burn-in day lets through. trunc (the build's): measure from
# the burn-in day and drop a clade already circulating then. start (Figure 5 and
# the detection tabs, SIMPLICITY-suite tools/studio/web/episodes.js exploreQuery): measure on the whole record
# and keep a clade whose breakout STARTS after the burn-in day -- the browser
# applies that test, since it picks the breakout
GATES = ("trunc", "start")
# which dips may start an episode under start=trough. any (the build's): every
# dip clearing the trough bar, so a wobble at the top of a plateau can start an
# episode a day before its peak. low (Figure 5 and the detection tabs): only a
# dip at least the prominence bar below the peak -- one the episode can be said
# to rise from
DIPS = ("any", "low")
# what the prominence bar is a fraction of: each peak's own height (the
# build's, clade_preprocess.episodes_of) or the clade's highest frequency
PROMREFS = ("clade", "peak")
LOG_FLOOR = 1e-6          # added before log10, so an absent clade is -6, not -inf

# the build's rules, the default for a query that omits one; win, prom and lo
# come from the build axes. Figure 5 sends gate=start and dip=low instead
# (SIMPLICITY-suite tools/studio/web/episodes.js exploreQuery), so FIG5 names the origin, not the figure
FIG5 = dict(kernel="box", space="lin", prom_abs=0.0, sep=0.0, width=0.0,
            cens=True, start="trough", trough=cp.TROUGH_PROM, anchor="emergence",
            gate="trunc", dip="any", promref="peak")


def smooth(y, t, kernel, win, space):
    """The series the peaks are found on. `win` is in days for every kernel:
    the box's full width (as Figure 5), the Gaussian's full width at half
    maximum, the Savitzky-Golay and median windows' width. log space smooths
    log10(y + 1e-6), so a clade's early climb through 1e-4..1e-2 weighs as
    much as its last doubling."""
    y = np.asarray(y, float)
    if kernel == "none" or len(y) < 3:
        return y.copy()
    z = np.log10(y + LOG_FLOOR) if space == "log" else y
    if kernel == "box":
        z = cp.smooth(z, t, win)
    else:
        step = (t[-1] - t[0]) / (len(t) - 1)
        w = max(1, int(round(win / max(step, 1e-9))))
        if kernel == "gauss":
            z = gaussian_filter1d(z, sigma=w / 2.3548, mode="nearest")
        elif kernel == "median":
            z = median_filter(z, size=w | 1, mode="nearest")
        elif kernel == "savgol":
            wl = min(max(w | 1, 5), len(z) if len(z) % 2 else len(z) - 1)
            z = savgol_filter(z, wl, 2, mode="interp") if wl >= 5 else z
    out = np.power(10.0, z) - LOG_FLOOR if space == "log" else z
    return np.clip(out, 0.0, None) if kernel != "box" or space == "log" else out


def _peaks(ys, h, r, **kw):
    """find_peaks under the prominence bar: (peaks, props, bar per peak).
    promref=peak tests each peak against p times its own height."""
    if r["promref"] == "clade":
        bar = max(r["prom"] * h, r["prom_abs"])
        pk, props = find_peaks(ys, prominence=bar, **kw)
        return pk, props, np.full(len(pk), bar)
    pk, props = find_peaks(ys, prominence=0.0, **kw)
    bars = np.maximum(r["prom"] * ys[pk], r["prom_abs"])
    keep = props["prominences"] >= bars
    return pk[keep], {k: v[keep] for k, v in props.items()}, bars[keep]


def episodes(ys, t, r):
    """(height, [(start, peak, censored)]) under rules `r`: clade_preprocess.
    episodes_of, except that a clade still rising on the last day counts as a
    censored peak there. The build leaves it out (no observed peak); for a
    breakout only its start matters, and that is observed."""
    ys = np.asarray(ys, float)
    n = len(ys)
    h = float(np.max(ys)) if n else 0.0
    if not (h > 0):
        return 0.0, []
    bar = max(r["prom"] * h, r["prom_abs"])
    step = (t[-1] - t[0]) / (n - 1)
    kw = {}
    if r["sep"] > 0:
        kw["distance"] = max(1, int(round(r["sep"] / step)))
    if r["width"] > 0:
        kw["width"] = r["width"] / step
    pk, props, bars = _peaks(ys, h, r, **kw)
    bar_of = {int(i): float(b) for i, b in zip(pk, bars)}
    peaks = [(int(i), False, int(lb)) for i, lb in zip(pk, props["left_bases"])]
    if r["cens"]:
        m = int(np.argmax(ys >= h * (1 - cp.CENSOR_TOL)))
        if h - ys[:m + 1].min() >= bar and h - ys[m:].min() < bar:
            peaks = sorted(peaks + [(m, True, int(np.argmin(ys[:m + 1])))])
    if not peaks:
        return h, []
    if r["start"] == "trough":
        mins, _ = find_peaks(-ys, prominence=r["trough"] * h)
        mins = np.concatenate([[0], mins])
    out, prev = [], None
    for i, c, base in peaks:
        if r["start"] == "trough":
            before = mins[mins < i]
            if r["dip"] == "low":
                before = before[ys[before] <= ys[i] - bar_of.get(i, bar)]
            a = int(before[-1]) if len(before) else 0
        elif r["start"] == "frac":
            # never back past the previous peak: from it on, the last day under
            # frac of this peak, else the lowest point since it
            lo = 0 if prev is None else prev
            below = np.nonzero(ys[lo:i] <= r["frac"] * ys[i])[0]
            a = lo + int(below[-1]) if len(below) else 0 if prev is None else lo + int(np.argmin(ys[lo:i]))
        else:
            a = base
        out.append((a, i, c))
        prev = i
    return h, out


def widths(ys, t, r):
    """Every peak the prominence (and separation) rules pass, with the width
    Min width is tested on: scipy's at half the peak's prominence. Per peak
    [peak, left, right, height, days, kept], indices into `ys`, left and right
    interpolated; kept is False where Min width dropped it. The censored peak is
    not here: it never comes down, so it has no width and is never tested."""
    ys = np.asarray(ys, float)
    n = len(ys)
    h = float(np.max(ys)) if n else 0.0
    if n < 3 or not (h > 0):
        return []
    step = (t[-1] - t[0]) / (n - 1)
    kw = {}
    if r["sep"] > 0:
        kw["distance"] = max(1, int(round(r["sep"] / step)))
    pk, props, _ = _peaks(ys, h, r, **kw)
    if not len(pk):
        return []
    w, wh, li, ri = peak_widths(ys, pk, rel_height=0.5, prominence_data=(
        props["prominences"], props["left_bases"], props["right_bases"]))
    wmin = r["width"] / step if r["width"] > 0 else 0.0
    return [[int(p), round(float(a), 2), round(float(b), 2), round(float(y), 7),
             round(float(x * step), 2), bool(x >= wmin)]
            for p, x, y, a, b in zip(pk, w, wh, li, ri)]


def _hosts_arr(m, n):
    """run_meta's packed host counts, [first index, [counts...]], as n days."""
    out = np.zeros(n)
    if m and len(m) > 5 and m[5]:
        i0, v = m[5]
        out[i0:i0 + len(v)] = v[:max(0, n - i0)]
    return out


def detect(y, t, r):
    """Every episode of one clade on the axis `t` under rules `r`, unfiltered
    by m_F: (smoothed series, height, [rise dicts with `cens`])."""
    ys = smooth(y, t, r["kernel"], r["win"], r["space"])
    h, eps = episodes(ys, t, r)
    rs = [dict(e, cens=cens) for e, cens in
          ((cp.rise_of(ys, t, a, b, r["lo"], r["hi"]), cens) for a, b, cens in eps)
          if e is not None]
    return ys, h, rs


def _cross(hosts, t, tem, n, hold=7):
    """The first day, from the anchor on, that at least `n` infected hosts
    carry the clade (`hosts`, _hosts_of's daily count) and keep doing so for
    `hold` days (or to the record's end): where hidden time ends. None when it
    never does. A count, not a frequency, so a clade in one host is not visible
    because few others are infected; the daily record, not a smoothed curve."""
    if tem is None:
        return None
    ja = int(np.searchsorted(t, float(tem)))
    hosts, t = np.asarray(hosts, float)[ja:], np.asarray(t, float)[ja:]
    d = np.diff(np.r_[0, (hosts >= n).astype(np.int8), 0])
    for s, e in zip(np.nonzero(d == 1)[0], np.nonzero(d == -1)[0]):
        if e == len(hosts) or t[e] - t[s] >= hold:
            return round(float(t[s]), 2)
    return None


def _pre(ys, t, tem, a):
    """The smoothed curve's highest value from the anchor up to (not
    including) an episode's start: what the clade reached during the hidden
    time that episode would end. None when the start is at or before the anchor."""
    if tem is None:
        return None
    ja = int(np.searchsorted(t, float(tem)))
    return round(float(np.max(ys[ja:a])), 7) if a > ja else None


def _slice(t_all, phi, r):
    return int(np.searchsorted(t_all, float(phi), side="left")) \
        if r["burnin"] and r["gate"] == "trunc" and phi is not None else 0


def _trunc(r, phi, tem, y):
    # as compute._one: circulating above a trace at the burn-in day, with its
    # anchor before it, so its hidden time began outside the window
    return bool(r["burnin"] and r["gate"] == "trunc" and phi is not None and tem is not None
                and tem < float(phi) and len(y) and y[0] > 1e-4)
