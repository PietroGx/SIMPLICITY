"""fig1_model.py: frames round-trip exactly; the export runs with the real-world
readers refused and hands fig1.py the frames, [fig1] lines and cohorts it
recorded; fig1.load calls a build stale ("model") when fig1_model/index.json is
not the one it read. Stubs the four model functions, so it needs no simulation
output and reads no patient file. Runs on a throwaway directory, never on Data/.

    python -I figures_data_processing/test_fig1_model.py
"""
import contextlib, io, json, os, shutil, sys, tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [HERE, os.path.join(HERE, "prep"), os.path.dirname(HERE)]
import numpy as np
import pandas as pd
import fig1
import fig1_model
import fig1_preprocess_data as preproc

ok = fail = 0


def check(cond, what):
    global ok, fail
    ok, fail = ok + bool(cond), fail + (not cond)
    print(f"  {'ok  ' if cond else 'FAIL'} {what}")


def raises(fn):
    try:
        fn()
    except Exception as e:                                       # noqa: BLE001
        return f"{type(e).__name__}: {e}"


def main():
    top = tempfile.mkdtemp(prefix="test_fig1_model_")
    rng = np.random.default_rng(7)
    try:
        print("frames")
        frames = {
            "empty": pd.DataFrame(columns=["Sequencing_time", "Distance_from_root", "cohort"]),
            "floats": pd.DataFrame({"x": rng.random(1000) * 1e-3, "n": np.arange(1000),
                                    "cohort": ["Control"] * 1000, "seed": [f"seed_{i:04d}" for i in range(1000)]}),
            "object": pd.DataFrame({"s": pd.Series(["a", "b"], dtype=object), "f": [1.0, np.nan],
                                    "b": [True, False], "t": pd.to_datetime(["2020-01-01", "2021-06-30"])}),
            "str_na": pd.DataFrame({"s": pd.Series(["a", None], dtype="str")}),
        }
        for n, df in frames.items():
            p = os.path.join(top, f"test_{n}.npz")
            fig1_model.write_frame(p, df)
            back = fig1_model.read_frame(p)
            same = raises(lambda: pd.testing.assert_frame_equal(back, df, check_exact=True,
                                                                check_index_type=True)) is None
            check(same and list(back.dtypes) == list(df.dtypes), f"{n}: exact, dtypes {[str(d) for d in df.dtypes]}")
        import zipfile
        p = os.path.join(top, "test_floats.npz")
        with zipfile.ZipFile(p) as z:
            packed = all(i.compress_type == zipfile.ZIP_DEFLATED for i in z.infolist())
        plain = os.path.join(top, "test_floats_plain.npz")
        with np.load(p, allow_pickle=False) as z:
            np.savez(plain, **{k: z[k] for k in z.files})
        same = raises(lambda: pd.testing.assert_frame_equal(fig1_model.read_frame(plain), frames["floats"],
                                                            check_exact=True)) is None
        check(packed and same and os.path.getsize(p) < os.path.getsize(plain),
              f"frames are written compressed ({os.path.getsize(plain)} -> {os.path.getsize(p)} bytes); "
              f"a frame saved uncompressed before v2.7.26 reads the same")
        check(raises(lambda: fig1_model.write_frame(os.path.join(top, "test_x.npz"),
                                                    pd.DataFrame({"a": [1]}, index=[5]))),
              "a non-RangeIndex frame is refused")
        check(raises(lambda: fig1_model.write_frame(os.path.join(top, "test_x.npz"),
                                                    pd.DataFrame({"a": pd.Series(["a", 1], dtype=object)}))),
              "an object column holding a non-string is refused")

        print("export")
        seen = {}
        stub = {"panel_a": pd.DataFrame({"time": np.arange(3), "p_infectious": [1.0, .5, .1], "cohort": ["Control"] * 3}),
                "panel_b": pd.DataFrame({"duration": [9.0, 12.5], "cohort": ["Control", "SOT"]}),
                "global_clock": pd.DataFrame({"Sequencing_time": [.1, .2], "Distance_from_root": [1e-4, 2e-4],
                                              "seed": ["seed_0000", "seed_0001"], "cohort": ["Control"] * 2}),
                "intrahost_clock": pd.DataFrame(columns=["Sequencing_time", "Distance_from_root", "cohort", "seed"])}

        def fake(name):
            def f(stamp=None, exp_name=None):
                seen[name] = (raises(lambda: preproc._real_world_csv("patient_global_clock.csv", "t")),
                              raises(preproc.get_patient_clock_data), raises(preproc.get_panel_c_data))
                print(f"[fig1] {name} line")
                print(f"[fig1][warn] {name} warning")
                return stub[name]
            return f
        keep = {fn: getattr(preproc, fn) for _, fn in fig1_model.FRAMES}
        kd = (fig1_model.scenario_of, fig1_model.durations)
        for n, fn in fig1_model.FRAMES:
            setattr(preproc, fn, fake(n))
        fig1_model.scenario_of = lambda e: {"Control": "control"}
        fig1_model.durations = lambda s, e: {"Control": 12.0}
        root = os.path.join(top, "test_fig1_model_root")
        try:
            with contextlib.redirect_stdout(io.StringIO()):
                ix = fig1_model.export("test1", "impact_long_shedders", root)
        finally:
            for fn, f in keep.items():
                setattr(preproc, fn, f)
            fig1_model.scenario_of, fig1_model.durations = kd
        check(all(all(v) for v in seen.values()) and len(seen) == 4,
              "every real-world reader raised while the frames were computed")
        check(raises(lambda: preproc._real_world_csv("test_absent.csv", "t")) is None,
              "the readers are restored afterwards")
        check(sorted(os.listdir(fig1_model.out_dir(root))) == sorted(fig1_model.FILES),
              f"fig1_model/ holds exactly {', '.join(fig1_model.FILES)}")
        check(ix["rows"] == {n: len(f) for n, f in stub.items()} and ix["cohort_duration"] == {"Control": 12.0}
              and ix["log"]["panel_b"] == ["[fig1] panel_b line", "[fig1][warn] panel_b warning"]
              and len(ix["warn"]) == 4 and ix["code_hash"] == fig1_model.code_hash()
              and ix["seeds"]["global_clock"] == {"control": ["seed_0000", "seed_0001"]},
              "index: rows, cohorts, [fig1] lines, warnings, code hash, seeds")
        ix2, got = fig1_model.load(root)
        check(all(got[n].equals(stub[n]) for n in stub), "load returns the frames")

        print("fig1.py")
        out = io.StringIO()
        with contextlib.redirect_stdout(out):
            kept = fig1._model_frames(preproc, "test1", "impact_long_shedders", (ix2, got))
            try:
                a = preproc.get_panel_a_data(stamp="test1", exp_name="impact_long_shedders")
                g = preproc.get_model_global_clock(stamp="test1", exp_name="impact_long_shedders")
            finally:
                for fn, f in kept.items():
                    setattr(preproc, fn, f)
        lines = out.getvalue().splitlines()
        check(a.equals(stub["panel_a"]) and g.equals(stub["global_clock"]), "the build gets the stored frames")
        check(lines[1:] == ix["log"]["panel_a"] + ix["log"]["global_clock"],
              "each frame's [fig1] lines replayed where its function was called")
        check(preproc.get_panel_a_data is keep["get_panel_a_data"], "the model functions are restored")
        msg = raises(lambda: fig1._model_frames(preproc, "test2", "impact_long_shedders", (ix2, got)))
        for fn, f in keep.items():
            setattr(preproc, fn, f)
        check(msg and "not impact_long_shedders #test2" in msg, "another experiment's frames are refused")

        print("staleness")
        d = fig1.out_dir(root)
        os.makedirs(d)
        open(os.path.join(d, "fig1.json"), "w").write("{}")
        json.dump(dict(code_hash=fig1.code_hash(), inputs=fig1.inputs_sig(), model=ix2),
                  open(os.path.join(d, "index.json"), "w"))
        check(fig1.load(root)["index"]["stale_why"] == [], "the fig1_model/ the build read: current")
        p = os.path.join(fig1_model.out_dir(root), "index.json")
        json.dump(dict(ix2, made="test-later"), open(p, "w"))
        check(fig1.load(root)["index"]["stale_why"] == ["model"], "fig1_model/ re-exported: stale, model")
        shutil.rmtree(fig1_model.out_dir(root))
        check(fig1.load(root)["index"]["stale_why"] == ["model"], "fig1_model/ gone: stale, model")
        json.dump(dict(code_hash=fig1.code_hash(), inputs=fig1.inputs_sig(), model=None),
                  open(os.path.join(d, "index.json"), "w"))
        check(fig1.load(root)["index"]["stale_why"] == [], "built from the simulation output, no fig1_model/: current")
    finally:
        shutil.rmtree(top, ignore_errors=True)
    print(f"\n{ok} passed, {fail} failed")
    return 1 if fail else 0


if __name__ == "__main__":
    sys.exit(main())
