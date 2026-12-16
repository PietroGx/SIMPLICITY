#!/usr/bin/env python3
"""Every answer the studio serves, on the refactoring fixture, against the pins
in test_reference_refactor/ (one JSON per answer, sorted keys).

    python -I figures_data_processing/test_fixture_answers.py           # compare
    python -I figures_data_processing/test_fixture_answers.py --write   # pin today's answers
    python -I figures_data_processing/test_fixture_answers.py --only run_daily --keep

The fixture is make_test_refactor_fixture.py's. Each answer is computed in three
passes, each in its own process:
  fresh   a scratch copy of the store holding only the clade builds, tx/ and
          runs/: no memo, every answer computed
  memo    the same scratch store again: every memoised answer read back from
          what fresh wrote
  warm    a scratch copy of the whole store as prepare.py warmed it: the warm
          scripts' memos where their keys match
All three must equal the pin. --write writes the pins from fresh, and only if
memo and warm agree with it. The fixture store itself is never written to.

Functions: what SIMPLICITY-suite tools/studio/server.py calls on a store
(GET /api/... and /api/cached): panels.index, run_index, run_file, panel,
episode_view, across, across_ci, across_size, build_run, run_daily;
explore.explore, explore_panel; outbreaks.outbreaks, outbreak_grid;
clades.run_clades, scenario_clades, clade_counts. Not fig1_readoff.load
(/api/fig1): Figure 1 reads patient data.

An answer that raises is pinned too, as {"raises": type, "message": text}.

Normalised before comparing (STRIPPED):
  cached            every answer's top-level flag: which pass computed it
  index.store       the store's absolute path
  <store>           any other string holding the store's absolute path
  code hashes       compute.code_hash (the clade build's version token, v<n>),
                    panels.code_hash and panels.tx_code_hash (and the tx
                    table's recorded code) become <build_hash>, <panels_hash>,
                    <tx_hash> where they stand: a `code` field equal to one
                    (`code`/`code_now` under `transmissions` for the tx table),
                    `panels_code`, and a build key's `__<token>` suffix.
                    They identify the code, so a refactor moves them by design;
                    their values today, and every record kind's version
                    (kinds.version, in no answer), are in
                    test_reference_refactor/_code_hashes.json and a difference
                    there is reported, not failed.
  index.versions    the version marker: package, ledger and each kind's
                    version become <package>, <ledger>, <version>; api and the
                    kind names stay. The marker itself is in _code_hashes.json.
Plus a JSON round trip (what the server sends), then json.dumps(sort_keys=True, indent=1).
"""
import argparse, json, os, re, shutil, subprocess, sys, time

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
PINS = os.path.join(HERE, "test_reference_refactor")
FIXTURE = os.path.join(ROOT, "Data", "test_refactor_fixture_#1")
SETTINGS = os.path.join(FIXTURE, "test_refactor_fixture_settings.json")
EXP_NAME, STAMP = "test_smoke_impact_long_shedders", "test-refactor-fixture-1"
TAG = f"{EXP_NAME}_{STAMP}"
STORE_ROOT = os.path.join(FIXTURE, "figures", TAG)
SCRATCH = os.path.join(FIXTURE, "test_answers_scratch")
PY = sys.executable
STRIPPED = ("cached", "index.store", "<store>", "code hashes", "index.versions")

SCEN = ["control", "SOT", "HIV_low", "HIV_high", "edge_case"]
RUNS = [(s, i) for s in SCEN for i in (0, 1)]
OP = dict(k="7", mt="0.01", win="15", prom="0.1")
ALT = dict(k="5", mt="0", win="7", prom="0.2")
ALT2 = dict(k="10", mt="0.1", win="21", prom="0.1")
# the detection tabs' defaults (warm_explore.FIG5_Q at the operating point)
FIG5 = dict(OP, lo="0.1", burnin="1", kernel="box", space="lin", prom_abs="0", sep="0", width="0",
            cens="1", start="trough", trough="0.0001", anchor="emergence", gate="start", dip="low")
# explore.FIG5, the rules at which explore equals run_daily (check_explore.py)
BUILD = dict(FIG5, gate="trunc", dip="any")
R1 = dict(FIG5, kernel="gauss", space="log", start="frac", anchor="transmission", gate="trunc",
          dip="any", promref="clade")
R2 = dict(FIG5, kernel="savgol", start="base", burnin="0", cens="0", nmin="2", mf="0.05", k="5", mt="0",
          win="7")
# the Figure 5 page's /api/outbreaks query (test_warm_answers.PAGE)
PAGE = dict(FIG5, mf="0", promref="peak", nmin="5", frac="0.1", brkF="0.05", brkH="60", sdPick="first")


def queries():
    """[(name, module, function, query)]; query None: the function takes the store alone."""
    q = [("index", "panels", "index", None), ("run_index", "panels", "run_index", None)]
    for s, i in RUNS:
        q.append((f"run_file__{s}__{i}", "panels", "run_file", dict(scenario=s, seed=str(i))))
    for n in ("1", "1c", "1h", "2", "3", "3b"):
        q.append((f"panel__n{n}__op", "panels", "panel", dict(OP, n=n)))
    for n in ("1", "1h", "2", "3"):
        q.append((f"panel__n{n}__op_burnin0", "panels", "panel", dict(OP, n=n, burnin="0")))
    for n in ("1", "3"):
        q.append((f"panel__n{n}__op_mf0.1", "panels", "panel", dict(OP, n=n, mf="0.1")))
    for lab, p in (("alt", ALT), ("alt2", ALT2)):
        for n in ("1", "1c", "1h", "3", "3b"):
            q.append((f"panel__n{n}__{lab}", "panels", "panel", dict(p, n=n)))
    for lab, p in (("op", OP), ("alt", ALT), ("alt2", ALT2), ("op_mf0.1", dict(OP, mf="0.1"))):
        q.append((f"episode_view__{lab}", "panels", "episode_view", p))
    for f in ("across", "across_ci", "across_size"):
        for lab, p in (("op", OP), ("alt", ALT), ("alt2", ALT2)):
            q.append((f"{f}__{lab}", "panels", f, p))
    for s, i in RUNS:
        q.append((f"build_run__{s}__{i}__op", "panels", "build_run", dict(OP, scenario=s, seed=str(i))))
        q.append((f"build_run__{s}__{i}__alt", "panels", "build_run", dict(ALT, scenario=s, seed=str(i))))
        q.append((f"run_daily__{s}__{i}__op", "panels", "run_daily", dict(OP, scenario=s, seed=str(i))))
        q.append((f"run_daily__{s}__{i}__op_burnin0", "panels", "run_daily",
                  dict(OP, scenario=s, seed=str(i), burnin="0", mf="0.05")))
        q.append((f"run_daily__{s}__{i}__alt", "panels", "run_daily", dict(ALT, scenario=s, seed=str(i))))
        for lab, r in (("fig5", FIG5), ("build", BUILD), ("r1", R1), ("r2", R2)):
            q.append((f"explore__{s}__{i}__{lab}", "explore", "explore", dict(r, scenario=s, seed=str(i))))
    for lab, r in (("fig5", FIG5), ("build", BUILD), ("r1", R1), ("r2", R2)):
        q.append((f"explore_panel__{lab}", "explore", "explore_panel", r))
    q.append(("outbreaks__page", "outbreaks", "outbreaks", PAGE))
    for s in SCEN:
        q.append((f"outbreaks__page__{s}", "outbreaks", "outbreaks", dict(PAGE, scenario=s)))
    for s, i in RUNS:
        q.append((f"outbreaks__page__{s}__{i}", "outbreaks", "outbreaks", dict(PAGE, scenario=s, seed=str(i))))
    q.append(("outbreaks__r1_largest", "outbreaks", "outbreaks", dict(R1, F="0.1", H="30", pick="largest")))
    q.append(("outbreaks__r2", "outbreaks", "outbreaks", dict(R2, brkF="0", brkH="0")))
    q.append(("outbreak_grid__page", "outbreaks", "outbreak_grid", PAGE))
    q.append(("outbreak_grid__page_burnin0", "outbreaks", "outbreak_grid", dict(PAGE, burnin="0")))
    for s, i in RUNS:
        q.append((f"run_clades__{s}__{i}__op", "clades", "run_clades", dict(k="7", mt="0.01", scenario=s, seed=str(i))))
        q.append((f"run_clades__{s}__{i}__alt", "clades", "run_clades", dict(k="5", mt="0", scenario=s, seed=str(i))))
    q.append(("run_clades__HIV_high__0__fields", "clades", "run_clades",
              dict(k="7", mt="0.01", scenario="HIV_high", seed="0", series="0", fields="name,size,ndef,group")))
    for s in SCEN:
        q.append((f"scenario_clades__{s}__op", "clades", "scenario_clades", dict(k="7", mt="0.01", scenario=s)))
        q.append((f"clade_counts__{s}__op", "clades", "clade_counts", dict(k="7", mt="0.01", scenario=s)))
        q.append((f"clade_counts__{s}__alt", "clades", "clade_counts", dict(k="10", mt="0.1", scenario=s)))
    q.append(("scenario_clades__HIV_high__seed1_fields", "clades", "scenario_clades",
              dict(k="5", mt="0", scenario="HIV_high", seeds="1", fields="name,size,group")))
    return q


# ------------------------------------------------------------------ one pass, in its own process

def compute_pass(store, out, only):
    os.chdir(ROOT)
    sys.path[:0] = [HERE, ROOT]
    import importlib
    import panels, compute, kinds
    with open(os.path.join(store, "tx", "index.json")) as fh:
        tx_recorded = json.load(fh).get("code")
    hashes = {"build_hash": compute.code_hash(), "panels_hash": panels.code_hash(),
              "tx_hash": panels.tx_code_hash(), "tx_hash_recorded": tx_recorded}
    hashes.update({f"kind:{t}": kinds.version(t) for t in sorted(kinds.KINDS)})
    build_h, tx_hs = hashes["build_hash"], {hashes["tx_hash"], tx_recorded} - {None}
    store_abs = os.path.abspath(store)
    at_build = re.compile(rf"__{re.escape(build_h)}(?=$|/)")

    def scrub(o, key=None, tx=False):
        """By place, not by substring: a version token can be as short as v1."""
        if isinstance(o, dict):
            return {k: scrub(v, k, tx or k == "transmissions") for k, v in o.items()}
        if isinstance(o, list):
            return [scrub(v, key, tx) for v in o]
        if isinstance(o, str):
            o = o.replace(store_abs, "<store>")
            if tx and key in ("code", "code_now") and o in tx_hs:
                return "<tx_hash>"
            if key == "code" and o == build_h:
                return "<build_hash>"
            if key == "panels_code" and o == hashes["panels_hash"]:
                return "<panels_hash>"
            return at_build.sub("__<build_hash>", o)
        return o

    res, times = {}, {}
    for name, mod, fn, q in queries():
        if only and not any(name.startswith(x) for x in only):
            continue
        f = getattr(importlib.import_module(mod), fn)
        t0 = time.time()
        try:
            ans = f(store) if q is None else f(store, dict(q))
            ans = json.loads(json.dumps(ans))
            if isinstance(ans, dict):
                ans.pop("cached", None)
                if name == "index":
                    ans.pop("store", None)
                    m = ans.get("versions")
                    if isinstance(m, dict):
                        hashes["marker"] = m
                        ans["versions"] = dict(m, package="<package>", ledger="<ledger>",
                                               kinds={k: "<version>" for k in m.get("kinds", {})})
        except Exception as exc:                                    # noqa: BLE001
            ans = {"raises": type(exc).__name__, "message": str(exc)}
        times[name] = round(time.time() - t0, 3)
        res[name] = json.dumps(scrub(ans), sort_keys=True, indent=1) + "\n"
    with open(out, "w") as fh:
        json.dump(dict(answers=res, hashes=hashes, times=times), fh)


# ------------------------------------------------------------------ driver

def scratch_copy(dest, memos):
    """The fixture store under dest/<tag>/: builds, tx/, runs/, and with memos the
    memo folders too. Times are kept (copy2)."""
    if os.path.isdir(dest):
        shutil.rmtree(dest)
    skip = set() if memos else {"_explore", "_panels"}
    root = os.path.join(dest, TAG)
    for sec in sorted(os.listdir(STORE_ROOT)):
        src = os.path.join(STORE_ROOT, sec)
        if sec != "exploration" and not memos:
            continue
        shutil.copytree(src, os.path.join(root, sec),
                        ignore=lambda d, names: [n for n in names if n in skip])
    return os.path.join(root, "exploration")


def run_pass(label, store, only):
    out = os.path.join(SCRATCH, f"test_pass_{label}.json")
    env = dict(os.environ, SIMPLICITY_SMOKE="1", SIMPLICITY_EXPERIMENT_SETTINGS=SETTINGS)
    t0 = time.time()
    cmd = [PY, "-I", os.path.abspath(__file__), "--pass", store, out] + (["--only", *only] if only else [])
    subprocess.run(cmd, cwd=ROOT, env=env, check=True)
    with open(out) as fh:
        r = json.load(fh)
    print(f"  pass {label}: {len(r['answers'])} answers in {time.time() - t0:.1f} s")
    return r


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--write", action="store_true", help="pin today's answers")
    ap.add_argument("--only", nargs="*", default=None, help="answer-name prefixes")
    ap.add_argument("--keep", action="store_true", help="keep the scratch stores")
    ap.add_argument("--pass", dest="pass_", nargs=2, help=argparse.SUPPRESS)
    a = ap.parse_args()
    if a.pass_:
        return compute_pass(*a.pass_, a.only)
    if not os.path.isdir(STORE_ROOT):
        sys.exit(f"no fixture store at {STORE_ROOT}: python -I figures_data_processing/make_test_refactor_fixture.py")
    print(f"test_fixture_answers: store {STORE_ROOT}; stripped: {', '.join(STRIPPED)}")
    os.makedirs(SCRATCH, exist_ok=True)
    try:
        bare = scratch_copy(os.path.join(SCRATCH, "test_bare"), memos=False)
        fresh = run_pass("fresh", bare, a.only)
        memo = run_pass("memo", bare, a.only)
        warm = run_pass("warm", scratch_copy(os.path.join(SCRATCH, "test_warm"), memos=True), a.only)
    finally:
        if not a.keep:
            shutil.rmtree(SCRATCH, ignore_errors=True)
    names = list(fresh["answers"])
    bad = []
    for lab, p in (("memo", memo), ("warm", warm)):
        for n in names:
            if p["answers"].get(n) != fresh["answers"][n]:
                bad.append(f"{lab} != fresh: {n}")
    if a.write:
        if bad:
            print("\n".join("  FAIL " + b for b in bad))
            sys.exit("not pinned: the passes disagree")
        os.makedirs(PINS, exist_ok=True)
        if not a.only:
            for f in os.listdir(PINS):
                if f.endswith(".json"):
                    os.remove(os.path.join(PINS, f))
        for n in names:
            with open(os.path.join(PINS, f"{n}.json"), "w") as fh:
                fh.write(fresh["answers"][n])
        with open(os.path.join(PINS, "_code_hashes.json"), "w") as fh:
            fh.write(json.dumps(fresh["hashes"], sort_keys=True, indent=1) + "\n")
        raises = [n for n in names if fresh["answers"][n].startswith('{\n "message"')]
        print(f"pinned {len(names)} answers in {PINS} ({len(raises)} raise: {', '.join(raises) or '-'})")
        return
    for lab, p in (("fresh", fresh), ("memo", memo), ("warm", warm)):
        for n in names:
            f = os.path.join(PINS, f"{n}.json")
            if not os.path.exists(f):
                bad.append(f"{lab}: {n} has no pin")
                continue
            with open(f) as fh:
                if fh.read() != p["answers"][n]:
                    bad.append(f"{lab} != pin: {n}")
    if not a.only:
        pinned = {f[:-5] for f in os.listdir(PINS) if f.endswith(".json") and not f.startswith("_")}
        bad += [f"pin without an answer: {n}" for n in sorted(pinned - set(names))]
    with open(os.path.join(PINS, "_code_hashes.json")) as fh:
        then = json.load(fh)
    moved = {k: (then.get(k), v) for k, v in fresh["hashes"].items() if then.get(k) != v}
    for k, (o, n) in sorted(moved.items()):
        print(f"  note: {k} {o} -> {n} (a code hash; not compared)")
    for b in bad:
        print("  FAIL " + b)
    print(f"{len(names)} answers x 3 passes: {'PASS' if not bad else f'FAIL ({len(bad)})'}")
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
