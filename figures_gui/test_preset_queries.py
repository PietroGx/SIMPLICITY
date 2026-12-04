"""warm_explore warms the Figure 5 panel the page asks for under each saved set.

The page builds the query in JavaScript (presets.js presetOf, then episodes.js
exploreQuery); warm_explore.preset_query rebuilds it in Python. This loads the
page's own scripts in node, applies each set as the page does, and checks that
the server reads both queries as the same rules (explore.read_params, the
panel cache's key). Run on the saved sets and on test sets that move every key
off its default, one without sdPromRef (the legacy "clade"), one empty.

    python -I figures_gui/test_preset_queries.py
"""
import json, os, subprocess, sys, tempfile
from urllib.parse import parse_qsl

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [HERE, os.path.dirname(HERE)]          # this checkout's simplicity/, not the installed one
import explore
import warm_explore as w

NODE = r"""
const fs = require("fs"), path = require("path"), vm = require("vm");
const HERE = process.argv[1], sets = JSON.parse(fs.readFileSync(process.argv[2], "utf8"));
const F = require(path.join(HERE, "fakedom.js"));
global.window = global; global.URLSearchParams = URLSearchParams;
global.fetch = async () => { throw new Error("no server in this test"); };
global.setInterval = () => 0;
const WEB = path.join(HERE, "web");
const ctx = vm.createContext(global);
for (const s of fs.readFileSync(path.join(WEB, "index.html"), "utf8")
       .match(/<script src="([^"]+)"><\/script>/g).map(s => s.replace(/.*src="|"><\/script>/g, "")))
  new vm.Script(fs.readFileSync(path.join(WEB, s), "utf8"), {filename: s}).runInContext(ctx);
const run = e => new vm.Script(e).runInContext(ctx);
run(`dataPresets = ${JSON.stringify(sets)}`);
const out = {};
for (const n of ["defaults", ...Object.keys(sets)]) {
  run(`Object.keys(settings).forEach(k => delete settings[k]); Object.assign(settings, SETTING_DEFAULTS)`);
  if (n !== "defaults") run(`Object.assign(settings, presetOf(${JSON.stringify(n)}))`);
  out[n] = run(`exploreQuery({mf: 0})`);
}
console.log(JSON.stringify(out));
"""

TEST_SETS = {
    "test_every_key": {"k": 10, "mt": 0.05, "burnin": False, "originRule": "frac",
                       "sdKernel": "median", "sdWin": 45, "sdProm": 0.35, "sdPromRef": "clade",
                       "sdWidth": 12, "sdCens": 0, "sdStart": "frac", "sdTrough": 0.002,
                       "sdFrac": 0.25, "sdPick": "last", "sdGate": "trunc",
                       "brkF": 0.2, "brkH": 30, "brkN": 10},
    "test_no_promref": {"k": 5, "mt": 0.02, "sdKernel": "gauss", "sdWin": 30},
    "test_empty": {},
}

ok = fail = 0


def check(cond, what):
    global ok, fail
    ok, fail = ok + bool(cond), fail + (not cond)
    print(f"  {'ok  ' if cond else 'FAIL'} {what}")


def main():
    saved = json.load(open(w.PRESETS)) if os.path.isfile(w.PRESETS) else {}
    sets = dict(saved, **TEST_SETS)
    with tempfile.NamedTemporaryFile("w", suffix="_test_preset_queries.json", delete=False) as fh:
        json.dump(sets, fh)
    try:
        r = subprocess.run(["node", "-e", NODE, HERE, fh.name], capture_output=True, text=True, timeout=120)
    finally:
        os.remove(fh.name)
    if r.returncode:
        print(r.stderr[-2000:])
        return 1
    page = json.loads(r.stdout.strip().splitlines()[-1])
    op = lambda q: dict(q, k=q.get("k") or "7", mt=q.get("mt") or "0.01")   # warm_explore's --k/--mt
    py = {"defaults": op(w.FIG5_Q), **{n: op(w.preset_query(p)) for n, p in sets.items()}}
    for n in ["defaults"] + list(sets):
        a = explore.read_params(dict(parse_qsl(page[n])))
        b = explore.read_params(py[n])
        a.pop("mf"); b.pop("mf")
        diff = {k: (a[k], b[k]) for k in a if a[k] != b.get(k)}
        check(not diff, f"{n}: the page and warm_explore ask the same rules" + (f"  {diff}" if diff else ""))
    names = [n for n, _ in w.rule_sets()]
    check(names == ["defaults"] + sorted(saved), f"rule_sets reads every saved set: {names}")
    qs = w.panels_to_warm(w.grid_pairs(), 7, 0.01)
    keys = {json.dumps({k: v for k, v in explore.read_params(q).items() if k != "mf"}, sort_keys=True) for q in qs}
    for n in saved:
        q = op(w.preset_query(saved[n]))
        key = json.dumps({k: v for k, v in explore.read_params(q).items() if k != "mf"}, sort_keys=True)
        check(key in keys, f"{n}: Figure 5's panel is in the warm plan")
    print(f"\n{ok} passed, {fail} failed")
    return 1 if fail else 0


if __name__ == "__main__":
    sys.exit(main())
