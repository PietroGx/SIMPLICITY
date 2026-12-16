"""experiment.Experiment.of from experiment.json and from the store's directory
name, and .seeds from the store's exports. Throwaway directories only.

    python -I figures_data_processing/test_experiment.py [--dir DIR]
"""
import argparse, dataclasses, json, os, shutil, sys, tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path[:0] = [ROOT, HERE]
from experiment import Experiment

ok = fail = 0


def check(cond, what):
    global ok, fail
    ok, fail = ok + bool(cond), fail + (not cond)
    print(f"  {'ok  ' if cond else 'FAIL'} {what}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dir", default=None)
    a = ap.parse_args()
    top = tempfile.mkdtemp(prefix="test_experiment_", dir=a.dir)
    try:
        print("Experiment.of:")
        s1 = os.path.join(top, "test_impact_long_shedders_20261122-1533", "exploration")
        os.makedirs(s1)
        e = Experiment.of(s1)
        check((e.name, e.stamp, e.store) == ("test_impact_long_shedders", "20261122-1533", s1),
              f"from <name>_<stamp>/exploration: {e.name} / {e.stamp}")
        s2 = os.path.join(top, "test_experiment_store_2")
        os.makedirs(s2)
        e2 = Experiment.of(s2)
        check((e2.name, e2.stamp) == ("test_experiment_store", "2"), "a bare store directory: <name>_<stamp>")
        s3 = os.path.join(top, "test_experiment_odd_dir", "exploration")
        os.makedirs(s3)
        with open(os.path.join(s3, "experiment.json"), "w") as fh:
            json.dump({"name": "test_named", "stamp": 3}, fh)
        e3 = Experiment.of(s3)
        check((e3.name, e3.stamp) == ("test_named", "3"), "experiment.json wins over the directory name; stamp a string")
        s4 = os.path.join(top, "testnounderscore")
        os.makedirs(s4)
        try:
            Experiment.of(s4)
            bad = False
        except ValueError:
            bad = True
        check(bad, "a directory not named <name>_<stamp> raises")
        try:
            e.stamp = "x"
            frozen = False
        except dataclasses.FrozenInstanceError:
            frozen = True
        check(frozen and e == Experiment.of(s1) and hash(e) == hash(Experiment.of(s1)), "frozen, comparable, hashable")

        print("seeds from the store's exports:")
        os.makedirs(os.path.join(s1, "runs"))
        with open(os.path.join(s1, "runs", "index.json"), "w") as fh:
            json.dump({"seeds": [{"scenario": "SOT", "seed": "seed_2"}, {"scenario": "SOT", "seed": "seed_10"},
                                 {"scenario": "control", "seed": "seed_1"}]}, fh)
        import explore
        check(e.seeds("SOT") == ["seed_10", "seed_2"] == explore._seed_names(e, "SOT"),
              f"same as explore._seed_names: {e.seeds('SOT')}")

        print("write:")
        s5 = os.path.join(top, "test_experiment_odd", "exploration")
        e5 = Experiment("test_written", "test-5", s5)
        f5 = e5.write()
        check(Experiment.of(s5) == e5 and e5.write() == f5, "experiment.json written, read back, rewritten unchanged")
        try:
            Experiment("test_other", "test-5", s5).write()
            refused = False
        except ValueError:
            refused = True
        check(refused and Experiment.of(s5) == e5, "a different experiment.json is refused, the first kept")
    finally:
        shutil.rmtree(top)
    print(f"\n{ok} ok, {fail} failed")
    sys.exit(1 if fail else 0)


if __name__ == "__main__":
    main()
