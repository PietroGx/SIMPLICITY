"""Figure 1's model series, computed where the simulation output is.

    python -I figures_data_processing/fig1_model.py export --stamp 2 [--exp-name NAME] --store <experiment root>

Runs the four model-only frame functions of prep/fig1_preprocess_data.py, as
fig1_save.build_figure_1 calls them (get_panel_a_data, get_panel_b_data,
get_model_global_clock, get_model_intrahost_clock), and writes their frames to
<root>/fig1_model/ with index.json: the code hash, the experiment, the seeds
read, row counts, each frame's [fig1] lines, and cohort_scenario /
cohort_duration. fig1.py build reads them instead of the simulation output.

fig1_model/ is packed (layout.SECTIONS). The export reads no patient file: the
real-world readers raise while it runs, and layout refuses to pack any file of
fig1_model/ that is not one of FILES.
"""
import argparse, contextlib, hashlib, io, json, os, shutil, socket, sys, time

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
NP = os.path.join(HERE, "prep")
sys.path[:0] = [HERE, NP, ROOT]   # this checkout's simplicity/
from codehash import files_hash

DIR = "fig1_model"
FRAMES = (("panel_a", "get_panel_a_data"), ("panel_b", "get_panel_b_data"),
          ("global_clock", "get_model_global_clock"), ("intrahost_clock", "get_model_intrahost_clock"))
FILES = ("index.json",) + tuple(f"{n}.npz" for n, _ in FRAMES)
SOURCES = [os.path.abspath(__file__)] + [os.path.join(NP, f) for f in (
    "fig1_preprocess_data.py", "_scenarios.py")] + [
    os.path.join(ROOT, "simplicity", "tuning", "evolutionary_rate.py")]


def code_hash():
    return files_hash(SOURCES)


def out_dir(root):
    return os.path.join(os.path.expanduser(root), DIR)


# ------------------------------------------------------------------ frames

def write_frame(path, df):
    """One frame as .npz, no pickle; read back and compared exactly before it is kept."""
    import numpy as np
    import pandas as pd
    if not isinstance(df.index, pd.RangeIndex):
        raise TypeError(f"{path}: index {type(df.index).__name__}, only a RangeIndex is stored")
    arrs, dtypes = {}, []
    for i, c in enumerate(df.columns):
        s = df[c]
        if s.dtype == object or isinstance(s.dtype, pd.StringDtype):
            na = s.isna().to_numpy()
            if s.dtype == object and na.any() or not all(isinstance(v, str) for v in s[~na]):
                raise TypeError(f"{path}: column {c!r} holds values other than strings")
            arrs[f"c{i}"] = np.array([v if isinstance(v, str) else "" for v in s], dtype=str)
            arrs[f"na{i}"] = na
        elif isinstance(s.dtype, np.dtype) and s.dtype.kind in "biufM":
            arrs[f"c{i}"] = s.to_numpy()
        else:
            raise TypeError(f"{path}: column {c!r} has dtype {s.dtype}, not stored")
        dtypes.append(str(s.dtype))
    ix = df.index
    meta = dict(columns=[str(c) for c in df.columns], dtypes=dtypes, index=[ix.start, ix.stop, ix.step])
    if meta["columns"] != list(df.columns):
        raise TypeError(f"{path}: column names must be strings")
    tmp = path + ".tmp.npz"
    np.savez_compressed(tmp, __meta__=np.array(json.dumps(meta)), **arrs)
    pd.testing.assert_frame_equal(read_frame(tmp), df, check_exact=True, check_index_type=True,
                                  check_column_type=True)
    os.replace(tmp, path)


def read_frame(path):
    import numpy as np
    import pandas as pd
    with np.load(path, allow_pickle=False) as z:
        meta = json.loads(str(z["__meta__"]))
        ix = pd.RangeIndex(*meta["index"])
        cols = {}
        for i, (c, dt) in enumerate(zip(meta["columns"], meta["dtypes"])):
            v = z[f"c{i}"]
            if f"na{i}" in z:
                vals = [None if n else x for x, n in zip(v.tolist(), z[f"na{i}"].tolist())]
                v = np.array(vals, dtype=object) if dt == "object" else pd.array(vals, dtype=dt)
            cols[c] = pd.Series(v, index=ix, dtype=object if dt == "object" else dt)
    return pd.DataFrame(cols, index=ix, columns=meta["columns"])


# ------------------------------------------------------------------ cohorts

def scenario_of(exp_name):
    import fig1_preprocess_data as preproc
    return {preproc.get_clinical_label(s): s for s in preproc.duration_groups(exp_name)}


def durations(stamp, exp_name):
    """Each cohort's designed infection length, tau_1 + tau_2 + tau_3 (tau_3_long
    for long shedders) + tau_4, read from one simulation output dir per scenario
    as panel A's curves are: for a long shedder this is inf_duration_long."""
    import fig1_preprocess_data as preproc
    out = {}
    for sc in preproc.duration_groups(exp_name):
        sod = preproc.one_sod(exp_name, sc, stamp)
        if sod is None:
            continue
        get = lambda n: float(preproc.sm.get_parameter_value_from_simulation_output_dir(sod, n))
        out[preproc.get_clinical_label(sc)] = round(
            get("tau_1") + get("tau_2") + get("tau_3" if sc == "control" else "tau_3_long") + get("tau_4"), 2)
    return out


# ------------------------------------------------------------------ export

class _Spy:
    """A module with one function recording the seed directory it is handed."""
    def __init__(self, mod, fn, seen):
        self._mod, self._fn, self._seen = mod, fn, seen

    def __getattr__(self, n):
        f = getattr(self._mod, n)
        if n != self._fn:
            return f
        def g(ssod, *a, **k):
            p = os.path.normpath(ssod)
            self._seen.setdefault(os.path.basename(os.path.dirname(p)), []).append(os.path.basename(p))
            return f(ssod, *a, **k)
        return g


@contextlib.contextmanager
def _no_patient_files(preproc):
    """The real-world readers raise while the model frames are computed."""
    def refuse(*a, **k):
        raise RuntimeError("fig1_model reads no patient or literature file")
    names = ("_real_world_csv", "get_panel_c_data", "get_patient_clock_data")
    keep = {n: getattr(preproc, n) for n in names}
    for n in names:
        setattr(preproc, n, refuse)
    try:
        yield
    finally:
        for n, f in keep.items():
            setattr(preproc, n, f)


def compute(stamp, exp_name):
    """{name: frame}, {name: [fig1] lines}, {name: {sod: [seeds]}}: the four calls
    fig1_save.build_figure_1 makes, in its order, with its arguments."""
    import fig1_preprocess_data as preproc
    frames, logs, seeds = {}, {}, {}
    keep = (preproc.om, preproc.er)
    with _no_patient_files(preproc):
        for name, fn in FRAMES:
            seen = seeds.setdefault(name, {})
            preproc.om = _Spy(keep[0], "read_individuals_data", seen) if name == "panel_b" else keep[0]
            preproc.er = _Spy(keep[1], "extract_ih_regression_data", seen) if name == "intrahost_clock" else keep[1]
            buf = io.StringIO()
            tee = type("Tee", (), {"write": lambda s, t: (sys.__stdout__.write(t), buf.write(t))[0],
                                   "flush": lambda s: sys.__stdout__.flush()})()
            try:
                with contextlib.redirect_stdout(tee):
                    frames[name] = getattr(preproc, fn)(stamp=stamp, exp_name=exp_name)
            finally:
                preproc.om, preproc.er = keep
            logs[name] = [l for l in buf.getvalue().splitlines() if l.startswith("[fig1]")]
    g = frames["global_clock"]
    if "seed" in g.columns:
        seeds["global_clock"] = {"control": sorted(map(str, g["seed"].unique()))}
    return frames, logs, seeds


def export(stamp, exp_name, root):
    t0 = time.time()
    frames, logs, seeds = compute(stamp, exp_name)
    d = out_dir(root)
    tmp = d + ".tmp"
    shutil.rmtree(tmp, ignore_errors=True)
    os.makedirs(tmp)
    files = {}
    for name, _ in FRAMES:
        p = os.path.join(tmp, f"{name}.npz")
        write_frame(p, frames[name])
        with open(p, "rb") as fh:
            files[f"{name}.npz"] = hashlib.sha256(fh.read()).hexdigest()[:16]
    ix = dict(code_hash=code_hash(), stamp=str(stamp), exp_name=exp_name,
              made=time.strftime("%Y-%m-%dT%H:%M:%S"), host=socket.gethostname(),
              frames={n: fn for n, fn in FRAMES}, rows={n: int(len(f)) for n, f in frames.items()},
              columns={n: [str(c) for c in f.columns] for n, f in frames.items()},
              seeds=seeds, log=logs, warn=[l for n, _ in FRAMES for l in logs[n] if l.startswith("[fig1][warn]")],
              cohort_scenario=scenario_of(exp_name), cohort_duration=durations(stamp, exp_name),
              files=files, secs=round(time.time() - t0, 1),
              sources=[os.path.relpath(p, ROOT) for p in SOURCES])
    with open(os.path.join(tmp, "index.json"), "w") as fh:
        json.dump(ix, fh, indent=1)
    if sorted(os.listdir(tmp)) != sorted(FILES):
        raise RuntimeError(f"{tmp}: {sorted(os.listdir(tmp))} != {sorted(FILES)}")
    shutil.rmtree(d, ignore_errors=True)
    os.rename(tmp, d)
    print(f"[fig1_model] wrote {d}: " + ", ".join(f"{n} {r}" for n, r in ix["rows"].items())
          + f" rows in {ix['secs']} s, code {ix['code_hash']}, {len(ix['warn'])} warning(s)")
    return ix


def read_index(root):
    p = os.path.join(out_dir(root), "index.json")
    if not os.path.isfile(p):
        return None
    with open(p) as fh:
        return json.load(fh)


def load(root):
    """(index, {name: frame}) from <root>/fig1_model/, or None when there is none."""
    ix = read_index(root)
    if ix is None:
        return None
    d = out_dir(root)
    return ix, {n: read_frame(os.path.join(d, f"{n}.npz")) for n, _ in FRAMES}


def model_frame(name, stamp, exp_name, root=None):
    """One model frame: from <root>/fig1_model/ when it holds this experiment,
    else computed from the simulation output. Prints which."""
    ix = read_index(root) if root else None
    if ix and (ix["exp_name"], str(ix["stamp"])) == (exp_name, str(stamp)):
        print(f"[fig1_model] {name}: {out_dir(root)}, code {ix['code_hash']}, made {ix['made']}")
        return read_frame(os.path.join(out_dir(root), f"{name}.npz"))
    import fig1_preprocess_data as preproc
    fn = dict(FRAMES)[name]
    print(f"[fig1_model] {name}: computed from the simulation output ({fn})")
    return getattr(preproc, fn)(stamp=stamp, exp_name=exp_name)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    e = sub.add_parser("export")
    e.add_argument("--stamp", required=True)
    e.add_argument("--exp-name", default="impact_long_shedders")
    e.add_argument("--store", required=True,
                   help="the experiment's root, layout.root_dir (or its exploration/ store)")
    a = ap.parse_args()
    import layout
    export(a.stamp, a.exp_name, layout.root_of(a.store))
    return 0


if __name__ == "__main__":
    sys.exit(main())
