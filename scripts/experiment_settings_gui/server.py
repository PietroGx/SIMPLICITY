#!/usr/bin/env python3
# -*- coding: utf-8 -*-
'''Experiment settings panel: pick every parameter of an impact_long_shedders
pipeline run and write it as a settings file into scripts/experiments_settings/.

    python -I scripts/experiment_settings_gui/server.py          # 127.0.0.1:8601
    ssh -N -L 8601:127.0.0.1:8601 <this box>                     # from a laptop

Validation, derived values and the file format are the pipeline's own
(experiments_pipeline/experiment_settings.py and impact_long_shedders_config),
so the panel cannot accept a file the pipeline would refuse. Loopback only.
'''
import argparse
import json
import os
import re
import sys
from http.server import ThreadingHTTPServer, SimpleHTTPRequestHandler

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.normpath(os.path.join(HERE, os.pardir, os.pardir))
sys.path[:0] = [REPO, os.path.join(REPO, "scripts", "experiments_pipeline")]

from functools import lru_cache                                  # noqa: E402

import numpy as np                                               # noqa: E402
import scipy.linalg                                              # noqa: E402

import experiment_settings as es                                 # noqa: E402
import impact_long_shedders_config as cfg                        # noqa: E402
import simplicity.settings_manager as sm                         # noqa: E402
import simplicity.intra_host_model as ih                         # noqa: E402
import simplicity.tuning.diagnosis_rate as dr                    # noqa: E402
from simplicity.population import RESERVOIR_PER_CAPITA           # noqa: E402

WEB = os.path.join(HERE, "web")
FILENAME = re.compile(r"^[A-Za-z0-9][A-Za-z0-9_.+-]*\.json$")
LAUNCHER = "scripts/launchers/run_pipeline_and_grid.sh"


def rel(path):
    return os.path.relpath(path, REPO)


def list_files():
    out = []
    for f in sorted(os.listdir(es.SETTINGS_DIR)):
        if not f.endswith(".json"):
            continue
        path = os.path.join(es.SETTINGS_DIR, f)
        row = {"name": f, "mtime": os.path.getmtime(path)}
        try:
            s = es.load(path)
            row.update(description=s["description"], valid=True)
        except Exception as exc:                                 # noqa: BLE001
            row.update(valid=False, error=str(exc).splitlines()[0])
        out.append(row)
    return out


# --- timeline projection ----------------------------------------------------
# Deterministic mean-field version of the simulator's population model, same
# rates, expected values instead of draws:
#   infection   beta x infectious hosts, beta = R / (tau_2 + tau_3), per type,
#               not scaled by susceptibles      extrande.py:144-155, population_model.py:31-32
#   R switch    beta by cumulative infections against each threshold   extrande.py:157-160
#   host phases 21-state chain: 0-4 tau_1, 5 tau_2, 6-18 tau_3, 19 tau_4,
#               20 recovered                    intra_host_model.py:59-85
#               infectious 5-18, detectable 5-19, 20 recovered         population.py:508-560
#   diagnosis   k_d x detectables, k_d from diagnosis_rate_*           population_model.py:33-34, extrande.py:163-177
#   start       I_0 starting infected in state 0, long at the ratio unless an onset is pending  population.py:344-419
#   onset       new infections are long at the susceptibles' long share, weighted by
#               susceptibility_long             population.py:452-473, population_model.py:157-170
#   stops       no susceptibles left (infected = N), reservoir below 1000   extrande.py:262-271
#   cumulative infections = infected + diagnosed + recovered               population.py:447-450
INFECTIOUS = np.r_[np.zeros(5), np.ones(14), 0.0]               # states 0-19
DETECTABLE = np.r_[np.zeros(5), np.ones(15)]


@lru_cache(maxsize=64)
def _host(t1, t2, t3, t4, diagnosis_rate):
    """(rate matrix on states 0-19 with diagnosis, per-state leaving rate)."""
    A = ih.Host._get_A_matrix(t1, t2, t3, t4)
    kd = dr.get_k_d_from_diagnosis_rate(diagnosis_rate, t1, t2, t3, t4)
    leave = kd * DETECTABLE
    leave[19] += A[20, 19]
    return A[:20, :20] - np.diag(kd * DETECTABLE), leave


def project(pop, x, sp):
    """Cumulative infections over days 0..final_time for one scenario."""
    n, i0, T = pop["population_size"], pop["infected_individuals_at_start"], pop["final_time"]
    ratio, s = x["long_shedders_ratio"], x["susceptibility_long"]
    t1, t2, t3, t4 = (sp[k] for k in ("tau_1", "tau_2", "tau_3", "tau_4"))
    t3l = cfg.derive_tau_3_long(x, sp)
    long = ratio > 0 and t3l > 0
    Ms, ls = _host(t1, t2, t3, t4, sp["diagnosis_rate_standard"])
    Ml, ll = (_host(t1, t2, t3l, t4, sp["diagnosis_rate_long"]) if long
              else (np.zeros((20, 20)), np.zeros(20)))
    R, R2, Rsw = pop["R"], pop["R_after_switch"], pop["R_switch_threshold"]
    Rl, Rl2, Rlsw = ((x["R_long"], x["R_long_after_switch"], x["R_long_switch_threshold"])
                     if long else (0.0, None, None))
    on_day = x["long_shedder_onset"] if long else 0.0
    at_sw = long and x["long_shedder_onset_at_switch"]
    st = dict(sw=False, lsw=False, on=not (long and (on_day > 0 or at_sw)))
    r0 = ratio if long and st["on"] else 0.0
    y = np.zeros(42)                 # standard 0-19, long 20-39, cumulative, removed
    y[0], y[20], y[40] = i0 * (1 - r0), i0 * r0, i0
    sl = [(n - i0) * r0]             # long susceptibles
    ev = dict(switch_day=None, long_switch_day=None,
              onset_day=0.0 if long and st["on"] else None, end=None)
    stop_removed = (RESERVOIR_PER_CAPITA - 1) * n - 1000
    cache = {}

    def jac(p):
        bs = (R2 if st["sw"] else R) / (t2 + t3)
        bl = (Rl2 if st["lsw"] else Rl) / (t2 + t3l) if long else 0.0
        J = np.zeros((42, 42))
        J[:20, :20], J[20:40, 20:40] = Ms, Ml
        inf = np.r_[bs * INFECTIOUS, bl * INFECTIOUS]
        J[0, :40] += (1 - p) * inf
        J[20, :40] += p * inf
        J[40, :40] = inf
        J[41, :20], J[41, 20:40] = ls, ll
        return J

    def share():
        if not (long and st["on"]):
            return 0.0
        if s == 1.0:
            return ratio
        S = max(n - y[:40].sum(), 1e-9)
        return s * sl[0] / (s * sl[0] + S - sl[0])

    def step(J, h, key):
        if key is None:
            return scipy.linalg.expm(J * h)
        if key not in cache:
            cache[key] = scipy.linalg.expm(J * h)
        return cache[key]

    def fire(t):
        if Rsw is not None and not st["sw"] and y[40] >= Rsw:
            st["sw"], ev["switch_day"] = True, t
        if Rlsw is not None and not st["lsw"] and y[40] >= Rlsw:
            st["lsw"], ev["long_switch_day"] = True, t
        if not st["on"] and ((at_sw and st["sw"]) or (not at_sw and t >= on_day - 1e-9)):
            st["on"], ev["onset_day"] = True, t
            sl[0] = (n - y[:40].sum()) * ratio
        if y[:40].sum() >= n * (1 - 1e-9):
            return "no susceptibles left"
        if y[41] > stop_removed:
            return "reservoir depleted"
        if y[:40].sum() < 0.5:
            return "fewer than one host infected"
        return None

    ts, cs = [0.0], [float(i0)]
    t = 0.0
    reason = fire(t)
    while reason is None and t < T - 1e-9:
        p = share()
        J = jac(p)
        h = min(np.floor(t + 1e-9) + 1, T) - t
        if not st["on"] and not at_sw and t < on_day < t + h:
            h = on_day - t
        key = (st["sw"], st["lsw"], st["on"]) if s == 1.0 and abs(h - 1) < 1e-12 else None
        y1 = step(J, h, key) @ y
        trig = [(lambda v: v[40], lv) for lv, done in ((Rsw, st["sw"]), (Rlsw, st["lsw"]))
                if lv is not None and not done]
        trig += [(lambda v: v[:40].sum(), n * (1 - 1e-9)), (lambda v: v[41], stop_removed)]
        hits = [(f, lv) for f, lv in trig if f(y1) >= lv]
        if hits:
            def cross(f, lv):
                lo, hi = 0.0, h
                for _ in range(40):
                    mid = (lo + hi) / 2
                    lo, hi = (lo, mid) if f(scipy.linalg.expm(J * mid) @ y) >= lv else (mid, hi)
                return hi
            h = min(cross(f, lv) for f, lv in hits)
            y1 = scipy.linalg.expm(J * h) @ y
        dC, dR = y1[40] - y[40], y1[41] - y[41]
        y, t = y1, t + h
        if long and st["on"] and s != 1.0:
            sl[0] = max(sl[0] - dC * p + dR * ratio, 0.0)
        reason = fire(t)
        if reason or abs(t - round(t)) < 1e-9 or hits:
            ts.append(round(float(t), 3))
            cs.append(round(float(y[40]), 2))
    if reason:
        ev["end"] = dict(day=round(float(t), 1), reason=reason)
    for k in ("switch_day", "long_switch_day", "onset_day"):
        if ev[k] is not None:
            ev[k] = round(float(ev[k]), 1)
    return dict(t=ts, c=cs, long=long, **ev)


CONTROL = dict(long_shedders_ratio=0.0, susceptibility_long=1.0, inf_duration_long=None,
               R_long=None, long_shedder_onset=0.0, long_shedder_onset_at_switch=False,
               R_long_after_switch=None, R_long_switch_threshold=None)


def timeline(pop, scen, sp):
    std = project(pop, CONTROL, sp)
    return dict(final_time=pop["final_time"], threshold=pop["R_switch_threshold"],
                standard=std,
                scenarios=[dict(name=x["name"], onset=x["long_shedder_onset"],
                                at_switch=x["long_shedder_onset_at_switch"],
                                long_threshold=x["R_long_switch_threshold"],
                                **(project(pop, x, sp) if x["long_shedders_ratio"] > 0 else std))
                           for x in scen])


def r_regimes(pop, x, lo):
    """The R each host type transmits at, for cumulative infections from `lo`
    on, cut at the switch thresholds (extrande.py betas()): tuples of
    (from, to or None, standard name, value, long-shedder name, value)."""
    sw, lsw = pop["R_switch_threshold"], x["R_long_switch_threshold"]
    cuts = sorted({c for c in (sw, lsw) if c is not None and c > lo})
    out = []
    for a, b in zip([lo] + cuts, cuts + [None]):
        std = ("R_after_switch", pop["R_after_switch"]) if sw is not None and a >= sw else ("R", pop["R"])
        lng = (("R_long_after_switch", x["R_long_after_switch"]) if lsw is not None and a >= lsw
               else ("R_long", x["R_long"]))
        out.append((a, b, *std, *lng))
    return out


def derive(s):
    """What the pipeline would build from `s`, through the config's own
    functions. Assumes validate(s) returned no errors."""
    sp = sm.read_standard_parameters_values()
    s = es.with_defaults(s)
    pop, scen = s["population"], s["scenarios"]
    n, i0 = pop["population_size"], pop["infected_individuals_at_start"]
    warnings, paths = [], []

    def warn(msg, path=None):
        warnings.append(msg)
        paths.append(path)

    rows = []
    for i, x in enumerate(scen):
        tau = cfg.derive_tau_3_long(x, sp)
        onset = x["long_shedder_onset"]
        later = onset > 0 or x["long_shedder_onset_at_switch"]
        rows.append(dict(name=x["name"], tau_3_long=round(tau, 3),
                         initial_long=0 if later else int(round(n * x["long_shedders_ratio"]))))
        if x["long_shedders_ratio"] > 0 and tau <= 0:
            warn(f"{x['name']}: inf_duration_long {x['inf_duration_long']} d leaves "
                 f"tau_3_long = {tau:.2f} d after the other phases "
                 f"({cfg.phase_offset(sp):.2f} d); it must be longer",
                 f"scenarios.{i}.inf_duration_long")
        if x["long_shedders_ratio"] > 0 and not later and rows[-1]["initial_long"] == 0:
            warn(f"{x['name']}: {n} x {x['long_shedders_ratio']} rounds to 0 long "
                 f"shedders in the initial population", f"scenarios.{i}.long_shedders_ratio")
        if onset >= pop["final_time"]:
            warn(f"{x['name']}: long_shedder_onset {onset} d is not before the end of "
                 f"the window ({pop['final_time']} d), so no host ever becomes a long shedder",
                 f"scenarios.{i}.long_shedder_onset")
    c1, auto = s["cal_1"], s["auto_calibration"]
    own = {frozenset(k.split("+")): r for k, r in c1["nsr_long_groups"].items()}
    grid = lambda r: [float(f"{v:.4g}") for v in np.geomspace(r["min"], r["max"], r["steps"])]
    loop1 = lambda r: [float(f"{v:.3g}") for v in
                       cfg.initial_window((r["min"], r["max"]), auto["wide_orders"])]
    cohorts = []
    if all(r["tau_3_long"] > 0 for r, x in zip(rows, scen) if x["long_shedders_ratio"] > 0):
        for pair in cfg.unique_long_tau_r_long_pairs(sp, scen):
            label = cfg.group_name_for_pair(pair, sp, scen)
            r = own.get(frozenset(label.split("+")), c1["nsr_long"])
            cohorts.append(dict(
                group=cfg.calib_long_group(label), label=label,
                tau_3_long=pair[0], R_long=pair[1],
                final_time=cfg.cal1_final_time(pair[0], sp, c1["final_time"],
                                               c1["min_cycles"]),
                own=frozenset(label.split("+")) in own, steps=r["steps"],
                grid=grid(r), loop1=loop1(r)))
    n2 = s["cal_2"]["nsr_std"]["steps"]
    sims = dict(cal_1=sum(c["steps"] for c in cohorts) * s["seeds"]["cal"],
                cal_2=n2 * s["seeds"]["cal"],
                exp=len(scen) * s["seeds"]["exp"])
    loops = auto["max_loops"] * auto["steps"] * auto["seeds"] if auto["enabled"] else 0
    sims.update(auto_cal_1=len(cohorts) * loops, auto_cal_2=loops)
    sims["total"] = sum(sims.values())

    ref = es.load(es.DEFAULT_SETTINGS)
    scale = ("population_size", "infected_individuals_at_start", "R", "final_time")
    same1 = c1["nsr_long"] == ref["cal_1"]["nsr_long"] and not c1["nsr_long_groups"]
    same2 = s["cal_2"]["nsr_std"] == ref["cal_2"]["nsr_std"]
    if not auto["enabled"] and any(pop[k] != ref["population"][k] for k in scale) and (same1 or same2):
        warn("The NSR ranges are the ones hand-calibrated for "
             + ", ".join(f"{k}={ref['population'][k]}" for k in scale)
             + "; with a different population they may not bracket the targets. "
               "Re-choose them (tests/run_nsr_range_finder.sh), or turn on auto "
               "calibration, before trusting a run.",
             "cal_1.nsr_long.min" if same1 else "cal_2.nsr_std.min")
    c1_i0 = c1["infected_individuals_at_start"]
    if c1_i0 is not None and c1_i0 != i0:
        warn(f"cal_1 starts with {c1_i0} infected, the population with {i0}: NSR_long is "
             f"calibrated in a different population from the one the experiment runs",
             "cal_1.infected_individuals_at_start")
    sw = pop["R_switch_threshold"]
    if sw is not None and sw <= i0:
        warn(f"population: R_switch_threshold {sw} is not above "
             f"the {i0} starting infected, so R_after_switch applies from day 0",
             "population.R_switch_threshold")
    for i, x in enumerate(scen):
        p = lambda k: f"scenarios.{i}.{k}"
        name, lsw, at_sw, day = (x["name"], x["R_long_switch_threshold"],
                                 x["long_shedder_onset_at_switch"], x["long_shedder_onset"])
        if at_sw and sw is not None and sw <= i0:
            warn(f"{name}: the onset is at R_switch_threshold {sw}, not above the {i0} "
                 f"starting infected, so it happens at once and the starting infected stay standard",
                 p("long_shedder_onset_at_switch"))
        if x["long_shedders_ratio"] == 0 or day >= pop["final_time"]:
            continue
        if at_sw:
            # long shedders exist from cumulative infections = R_switch_threshold on
            if lsw is not None and lsw <= sw:
                warn(f"{name}: R_long {x['R_long']} is never in effect: R_long_switch_threshold "
                     f"{lsw} is reached no later than the onset at the R switch ({sw}), so long "
                     f"shedders transmit at R_long_after_switch from the start",
                     p("R_long_switch_threshold"))
            for a, b, sn, sv, ln, lv in r_regimes(pop, x, sw):
                if sv != lv:
                    span = (f"from the onset at the R switch ({a} cumulative infections)"
                            if a == sw else f"from {a} cumulative infections")
                    warn(f"{name}: {span}{f' to {b}' if b else ''}, long shedders transmit at "
                         f"{ln} {lv} and standard hosts at {sn} {sv}", p(ln))
            continue
        if lsw is not None and lsw <= i0:
            warn(f"{name}: R_long_switch_threshold {lsw} is not above the {i0} starting "
                 f"infected, so R_long_after_switch applies from day 0",
                 p("R_long_switch_threshold"))
        if day > 0:
            # long shedders exist from day `day`; the count reached by then is not in the file
            for a, b, sn, sv, ln, lv in r_regimes(pop, x, i0):
                if sv == lv:
                    continue
                if b is None:
                    when = f"once cumulative infections reach {a}, " if a > i0 else ""
                    warn(f"{name}: {when}long shedders (present from day {day:g}) transmit at "
                         f"{ln} {lv} and standard hosts at {sn} {sv}", p(ln))
                else:
                    between = f"between {a} and {b}" if a > i0 else f"below {b}"
                    warn(f"{name}: if the onset (day {day:g}) comes while cumulative infections "
                         f"are {between}, long shedders transmit at {ln} {lv} while standard "
                         f"hosts are at {sn} {sv}; the file cannot say whether it does (a day "
                         f"against a count of infections)", p("long_shedder_onset"))
            continue
        if x["R_long"] is not None and x["R_long"] != pop["R"]:
            warn(f"{name}: R_long {x['R_long']} differs from population R {pop['R']}", p("R_long"))
        if sw is not None or lsw is not None:
            after = pop["R"] if pop["R_after_switch"] is None else pop["R_after_switch"]
            after_long = x["R_long"] if x["R_long_after_switch"] is None else x["R_long_after_switch"]
            at = lambda v: "never" if v is None else f"at {v} cumulative infections"
            if lsw != sw:
                warn(f"{name}: R_long switches {at(lsw)}, R {at(sw)}; the two switch "
                     f"thresholds differ", p("R_long_switch_threshold"))
            if after_long != after:
                warn(f"{name}: after the switch R_long is {after_long} and R is "
                     f"{after}; they are no longer equal", p("R_long_after_switch"))
    tl = timeline(pop, scen, sp)
    if sw is not None and tl["standard"]["switch_day"] is None:
        late = [r["name"] for r in tl["scenarios"] if r["at_switch"]]
        warn(f"population: in the projection (deterministic mean-field) cumulative infections "
             f"do not reach R_switch_threshold {sw} within final_time {pop['final_time']} d, so "
             f"the R switch{' and the onset of ' + ', '.join(late) if late else ''} may never "
             f"happen", "population.R_switch_threshold")
    stopped = [r for r in tl["scenarios"] if r["end"]]
    for reason in sorted({r["end"]["reason"] for r in stopped}):
        days = ", ".join(f"{r['name']} day {r['end']['day']:g}" for r in stopped
                         if r["end"]["reason"] == reason)
        warn(f"In the projection (deterministic mean-field), {reason} before final_time "
             f"{pop['final_time']} d ({days}): a run ends there",
             "population.R_after_switch" if sw is not None else "population.R")
    return dict(reservoir=es.reservoir(n),
                infected_at_start_pct=100 * pop["infected_individuals_at_start"] / n,
                phase_offset=cfg.phase_offset(sp), scenarios=rows, cohorts=cohorts,
                cal2_final_time=pop["final_time"],
                nsr_long_grid=grid(c1["nsr_long"]), nsr_std_grid=grid(s["cal_2"]["nsr_std"]),
                nsr_std_loop1=loop1(s["cal_2"]["nsr_std"]),
                simulations=sims, warnings=warnings, warning_paths=paths, timeline=tl)


def check(s):
    """Errors, else the derived values; always cal_1's group names, which the
    per-group ranges are keyed by, so a stale key can be shown and removed."""
    groups = list(es.cal1_groups(s.get("scenarios") if isinstance(s, dict) else None).values())
    errs = es.validate(s)
    if errs:
        return dict(errors=errs, groups=groups)
    try:
        return dict(errors=[], derived=derive(s), groups=groups)
    except Exception as exc:                                     # noqa: BLE001
        return dict(errors=[f"derived values failed: {type(exc).__name__}: {exc}"], groups=groups)


def launch_command(name):
    return f"bash {LAUNCHER} --settings {rel(os.path.join(es.SETTINGS_DIR, name))}"


LOOPBACK = ("127.0.0.1", "::1")


def api_get(path, query):
    """(answer, status) for a GET of the API, or None when `path` is not one.
    The suite (figures_gui/server.py) mounts these under /settings/."""
    if path == "/api/files":
        return dict(dir=rel(es.SETTINGS_DIR), files=list_files(),
                    default=os.path.basename(es.DEFAULT_SETTINGS)), 200
    if path == "/api/file":
        name = dict(p.split("=", 1) for p in query.split("&") if "=" in p).get("name", "")
        if not FILENAME.match(name):
            return dict(error="bad file name"), 400
        target = os.path.join(es.SETTINGS_DIR, name)
        if not os.path.isfile(target):
            return dict(error=f"no such file: {name}"), 404
        with open(target) as fh:
            try:
                return dict(name=name, settings=es.with_defaults(json.load(fh))), 200
            except json.JSONDecodeError as exc:
                return dict(error=f"{name}: not valid JSON ({exc})"), 422
    return None


def api_post(path, raw, local):
    """(answer, status) for a POST of the API. Saving writes into the repo, so
    it is refused unless the request came in on loopback (`local`)."""
    try:
        body = json.loads(raw or b"{}")
    except json.JSONDecodeError:
        return dict(error="request body is not JSON"), 400
    if path == "/api/check":
        return check(body.get("settings")), 200
    if path == "/api/save":
        if not local:
            return dict(error="saving a settings file is loopback-only"), 403
        name, s = body.get("name", ""), body.get("settings")
        if not FILENAME.match(name or ""):
            return dict(error="file name: letters, digits, _ . + - and "
                              "ending in .json"), 400
        res = check(s)
        if res["errors"]:
            return dict(error="not saved: the settings have errors",
                        errors=res["errors"]), 422
        target = os.path.join(es.SETTINGS_DIR, name)
        if os.path.exists(target) and not body.get("overwrite"):
            return dict(error=f"{name} exists; tick overwrite to replace it",
                        exists=True), 409
        es.write(s, target)
        return dict(saved=rel(target), command=launch_command(name)), 200
    return dict(error="unknown endpoint"), 404


class H(SimpleHTTPRequestHandler):
    def __init__(self, *a, **kw):
        super().__init__(*a, directory=WEB, **kw)

    def log_message(self, fmt, *args):
        pass

    def _send(self, obj, code=200):
        body = json.dumps(obj).encode()
        self.send_response(code)
        self.send_header("Content-Type", "application/json")
        self.send_header("Content-Length", str(len(body)))
        self.send_header("Cache-Control", "no-store")
        self.end_headers()
        self.wfile.write(body)

    def end_headers(self):
        if not self.path.startswith("/api/"):
            self.send_header("Cache-Control", "no-store")
        super().end_headers()

    def do_GET(self):
        path, _, query = self.path.partition("?")
        res = api_get(path, query)
        return self._send(*res) if res else super().do_GET()

    def do_POST(self):
        raw = self.rfile.read(int(self.headers.get("Content-Length", 0)))
        return self._send(*api_post(self.path, raw, self.client_address[0] in LOOPBACK))


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--host", default="127.0.0.1")
    ap.add_argument("--port", type=int, default=8601)
    a = ap.parse_args()
    if a.host not in ("127.0.0.1", "localhost", "::1"):
        raise SystemExit("loopback only: it writes files into the repo. "
                         "Reach it over an SSH tunnel.")
    srv = ThreadingHTTPServer((a.host, a.port), H)
    print(f"experiment settings panel: http://{a.host}:{a.port}/  "
          f"(writes to {rel(es.SETTINGS_DIR)}/)", flush=True)
    try:
        srv.serve_forever()
    except KeyboardInterrupt:
        pass


if __name__ == "__main__":
    main()
