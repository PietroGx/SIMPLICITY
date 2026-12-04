# This file is part of SIMPLICITY
# Copyright (C) 2025 Pietro Gerletti
#
# This program is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# This program is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
# GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License
# along with this program. If not, see <https://www.gnu.org/licenses/>.

"""ih_clock_points.npz: evolutionary_rate.extract_ih_regression_data(ssod),
defaults, measured inside the simulation task and stored in the seeded output
dir; ih_regression_data serves it only while every recorded dependency
matches, else recomputes. A separate module so that fig1's code hashes, which
cover evolutionary_rate.py, do not move (CHANGELOG 2.6.24)."""

import ast
import hashlib
import inspect
import json
import os
import textwrap

import numpy as np
import pandas as pd

import simplicity.output_manager as om
import simplicity.phenotype.distance as dis
import simplicity.tuning.evolutionary_rate as er

FILENAME = "ih_clock_points.npz"
FORMAT = 1
INPUTS = ("individuals_data.csv", "phylogenetic_data.csv", "final_time.csv")
_ER = ("extract_ih_regression_data", "ih_points_by_host", "_copies_at",
       "_long_shedder_hosts", "_host_founder")
_OM = ("read_individuals_data", "read_phylogenetic_data", "read_final_time",
       "_parse_serialized_column", "_np_safe_literal_eval")
_hash_cache = {}


def _digest(fn):
    tree = ast.parse(textwrap.dedent(inspect.getsource(fn)))
    for node in ast.walk(tree):
        b = getattr(node, "body", None)
        if (isinstance(node, (ast.Module, ast.FunctionDef)) and b
                and isinstance(b[0], ast.Expr) and isinstance(b[0].value, ast.Constant)
                and isinstance(b[0].value.value, str)):
            node.body = b[1:] or [ast.Pass()]
    return ast.dump(tree, annotate_fields=True, include_attributes=False)


def code_hash():
    """AST digest (docstrings and comments out) of the extraction, the readers
    it calls, the distance, and this file's encoding."""
    fns = ([getattr(er, n) for n in _ER] + [getattr(om, n) for n in _OM]
           + [dis.hamming_iw, _encode, _decode])
    key = tuple(map(id, fns))
    if key not in _hash_cache:
        h = hashlib.sha256(repr(er._INTRAHOST_COLUMNS).encode())
        for fn in fns:
            h.update(_digest(fn).encode() + b"\0")
        _hash_cache[key] = h.hexdigest()[:12]
    return _hash_cache[key]


def _deps(ssod):
    return {"format": FORMAT, "interval_days": float(er.IH_SAMPLING_INTERVAL_DAYS),
            "weight": "copies", "code_hash": code_hash(),
            "ref_len": len(dis.reference),
            "ref_sha": hashlib.sha256(str(dis.reference).encode()).hexdigest()[:12],
            "input_bytes": {f: (os.path.getsize(os.path.join(ssod, f))
                                if os.path.isfile(os.path.join(ssod, f)) else None)
                            for f in INPUTS}}


def _encode(df):
    """Runs of identical consecutive rows: (x, y, run length), order kept."""
    a = df.to_numpy(dtype=float) if len(df) else np.empty((0, 2))
    start = np.r_[True, (a[1:] != a[:-1]).any(axis=1)] if len(a) else np.empty(0, bool)
    idx = np.flatnonzero(start)
    return a[idx, 0], a[idx, 1], np.diff(np.r_[idx, len(a)]).astype(np.int64)


def _decode(x, y, n):
    if not len(n):
        return pd.DataFrame(columns=er._INTRAHOST_COLUMNS)
    return pd.DataFrame(np.column_stack([np.repeat(x, n), np.repeat(y, n)]),
                        columns=er._INTRAHOST_COLUMNS)


def write(ssod):
    """Measure and store; never raises. Returns the number of points, or None."""
    path = os.path.join(ssod, FILENAME)
    tmp = path + ".partial"
    try:
        df = er.extract_ih_regression_data(ssod)
        x, y, n = _encode(df)
        with open(tmp, "wb") as fh:
            np.savez_compressed(fh, x=x, y=y, n=n, deps=np.array(json.dumps(_deps(ssod))))
        os.replace(tmp, path)
        return len(df)
    except Exception as exc:
        print(f"[intra-host clock] {FILENAME} not written for {ssod}: "
              f"{type(exc).__name__}: {exc}", flush=True)
        try:
            os.remove(tmp)
        except OSError:
            pass
        return None


def load_runs(ssod):
    """The stored (x, y, n) runs if every recorded dependency matches, else None."""
    path = os.path.join(ssod, FILENAME)
    if not os.path.isfile(path):
        return None
    try:
        with np.load(path, allow_pickle=False) as z:
            if json.loads(str(z["deps"])) != _deps(ssod):
                return None
            return z["x"], z["y"], z["n"]
    except Exception:
        return None


def load(ssod):
    """The stored DataFrame if every recorded dependency matches, else None."""
    runs = load_runs(ssod)
    return None if runs is None else _decode(*runs)


def ih_clock_runs(ssod, tally=None):
    """extract_ih_regression_data(ssod), defaults, as (x, y, n): runs of
    identical consecutive rows, from ih_clock_points.npz when valid.
    `tally[...]` counts 'stored'/'computed'."""
    runs = load_runs(ssod)
    src = "stored" if runs is not None else "computed"
    if runs is None:
        runs = _encode(er.extract_ih_regression_data(ssod))
    if tally is not None:
        tally[src] = tally.get(src, 0) + 1
    return runs


def ih_regression_data(ssod, tally=None):
    """extract_ih_regression_data(ssod) with its defaults, row for row."""
    return _decode(*ih_clock_runs(ssod, tally))


def slope(x, y, w):
    """tempest_regression's through-origin slope over rows (x, y) each
    repeated w times: sum(w x y) / sum(w x^2); 0.0 when every x is 0, as
    lstsq's minimum-norm answer."""
    w = np.asarray(w, dtype=float)
    sxx = float(np.sum(w * x * x))
    return float(np.sum(w * x * y)) / sxx if sxx > 0 else 0.0


def weighted_median(y, w):
    """pandas' median of y with each value repeated w times."""
    o = np.argsort(y, kind="stable")
    y, c = np.asarray(y)[o], np.cumsum(np.asarray(w)[o])
    n = int(c[-1])
    lo, hi = y[np.searchsorted(c, (n - 1) // 2, side="right")], y[np.searchsorted(c, n // 2, side="right")]
    return float((lo + hi) / 2)
