"""Per-day transmission-event counts by host type, for panel 2.

A transmission event is one infection: a transmitter, a recipient, a day and
the lineage passed on. Counted into a 2x2 table on the host type of the
transmitter and of the recipient, per day, per simulation.

The table is assembled TWICE from independent records -- once from each
individual's `parent` (who infected me) and once from each individual's
`new_infections` list (who I infected) -- and the two must agree exactly. They
are the same events seen from opposite ends, so a divergence is a finding about
the simulation output, not a rounding detail.

Also records, per transmission, the number of distinct genome positions
between the lineage the transmitter was infected with and the one it passed on
-- fig3_preprocess_data.get_fig2_divergence_data's quantity, same filters, same
hamming_iw -- as per-day counts by that number, one table per transmitter type.
This is the one read of the phylogeny.

No windowed twins: with per-day counts the burn-in cut is a sum range, which
makes it exact and lets a panel show any window.
"""
import argparse, base64, os, sys
from multiprocessing import Pool

import numpy as np
import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path[:0] = [os.path.dirname(os.path.abspath(__file__)), os.path.join(os.path.dirname(os.path.abspath(__file__)), 'prep'), ROOT]   # this checkout's simplicity/
import simplicity.dir_manager as dm
import simplicity.output_manager as om
import burnin as pre
from simplicity.phenotype.distance import hamming_iw
from _scenarios import EXP_NAME, resolve_scenarios, one_sod, scenario_meta, setup_dir, consensus_of, es
from atomic_json import dump_atomic

SCEN_ORDER = ["control", "SOT", "HIV_low", "HIV_high", "edge_case"]
CELLS = ["ll", "ls", "sl", "ss"]          # transmitter -> recipient, l=long s=standard
JUMP_TYPES = ("long_shedder", "standard")  # individuals_data `type`, as fig3 filters it


def code_hash():
    """The transmission table's version token (kinds.token), stamped into
    index.json so a table exported at another version is visible as such."""
    import kinds
    return kinds.token("transmission_table")


def onset_meta(exp_name, stamp):
    """{scenario: long-shedder onset}, from the settings scenario_meta reads:
    None (types from creation), {"day": d} or {"at_switch": True, "threshold": n}."""
    path = os.path.join(setup_dir(stamp, consensus_of(exp_name)), es.RUN_SETTINGS_FILENAME)
    s = es.load(path if os.path.isfile(path) else es.settings_path())
    thr = s["population"].get("R_switch_threshold")
    out = {}
    for x in s["scenarios"]:
        on = None
        if x.get("long_shedders_ratio"):
            if x.get("long_shedder_onset_at_switch") and thr is not None:
                on = {"at_switch": True, "threshold": int(thr)}
            elif (x.get("long_shedder_onset") or 0) > 0:
                on = {"day": float(x["long_shedder_onset"])}
        out[x["name"]] = on
    return out


def _b64(a):
    return base64.b64encode(np.ascontiguousarray(a).tobytes()).decode()


def _is_long(h):
    return str(h).strip().lower().startswith("long")


def _one(job):
    scenario, ssod = job
    seed = os.path.basename(ssod)
    try:
        ind = om.read_individuals_data(ssod)
        phylo = om.read_phylogenetic_data(ssod)
        phi = pre.phi_day(ssod)
        end = float(om.read_final_time(ssod))
    except Exception as exc:
        return scenario, seed, None, f"read: {exc}"

    nd = int(np.floor(end)) + 1
    lg = np.array([_is_long(h) for h in ind["type"]], bool)
    par = ind["parent"].astype(str).to_numpy()
    tinf = ind["t_infection"].astype(float).to_numpy()
    # the index is the individual id that `parent` and `individual_infected` refer to
    pos = {str(i): j for j, i in enumerate(ind.index)}

    A = {c: np.zeros(nd, np.int64) for c in CELLS}
    B = {c: np.zeros(nd, np.int64) for c in CELLS}

    def cell(tx_long, rx_long):
        return ("l" if tx_long else "s") + ("l" if rx_long else "s")

    # route A: the recipient's own record of who infected it
    starting = 0
    for j in range(len(ind)):
        p = par[j]
        if p == "root" or p not in pos:
            starting += 1
            continue
        d = int(np.floor(tinf[j]))
        if 0 <= d < nd:
            A[cell(lg[pos[p]], lg[j])][d] += 1

    # route B: the transmitter's own record of whom it infected
    for j, evs in enumerate(ind["new_infections"]):
        if not isinstance(evs, (list, tuple)):
            continue
        for e in evs:
            r = pos.get(str(e.get("individual_infected")))
            if r is None:
                continue
            d = int(np.floor(float(e.get("time_infection"))))
            if 0 <= d < nd:
                B[cell(lg[j], lg[r])][d] += 1

    # the jump a transmitter adds to what it passes on (fig3 row 3's violin)
    lin2gen = dict(zip(phylo["Lineage_name"], phylo["Genome"])) if not phylo.empty else {}
    dist, J = {}, {t: ([], []) for t in JUMP_TYPES}
    for typ, inh, evs in zip(ind["type"], ind["inherited_lineage"], ind["new_infections"]):
        typ = str(typ)
        if typ not in J or inh not in lin2gen or not isinstance(evs, list):
            continue
        for e in evs:
            tl = e.get("transmitted_lineage") if isinstance(e, dict) else None
            if tl in lin2gen:
                if (inh, tl) not in dist:
                    dist[(inh, tl)] = hamming_iw(lin2gen[inh], lin2gen[tl])
                J[typ][0].append(int(np.floor(float(e.get("time_infection")))))
                J[typ][1].append(dist[(inh, tl)])
    jumps = {}
    for t, (jd, jv) in J.items():
        jd, jv = np.array(jd, int), np.array(jv, int)
        ok = (jd >= 0) & (jd < nd)
        D = int(jv.max()) + 1 if len(jv) else 0
        H = np.zeros((nd, D), np.int64)
        np.add.at(H, (jd[ok], jv[ok]), 1)
        if H.size and H.max() > 65535:
            return scenario, seed, None, f"{t} jump count overflows uint16"
        jumps[t] = dict(D=D, n=int(ok.sum()), h=_b64(H.astype(np.uint16)))

    bad = [c for c in CELLS if not np.array_equal(A[c], B[c])]
    if bad:
        gap = {c: int(np.abs(A[c] - B[c]).sum()) for c in bad}
        return scenario, seed, None, f"routes disagree on {bad}: events differing {gap}"

    tot = int(sum(A[c].sum() for c in CELLS))
    if tot + starting != len(ind):
        return scenario, seed, None, f"events {tot} + starting infected {starting} != infected {len(ind)}"
    mx = max(int(A[c].max()) for c in CELLS)
    if mx > 65534:
        return scenario, seed, None, f"daily count {mx} overflows uint16"

    rec = dict(seed=seed, phi=None if phi is None else round(phi, 2),
               end=round(end, 2), n_days=nd,
               n_infected=int(len(ind)), n_long=int(lg.sum()),
               n_standard=int((~lg).sum()), n_starting_infected=starting, n_events=tot,
               **{c: _b64(A[c].astype(np.uint16)) for c in CELLS},
               jumps=jumps)
    return scenario, seed, rec, None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--exp-num", type=str, default="1")   # a stamp, or an older number
    ap.add_argument("--exp-name", type=str, default=EXP_NAME)
    ap.add_argument("--out", required=True)
    ap.add_argument("--seeds", type=int, default=50)
    ap.add_argument("--procs", type=int, default=2)
    a = ap.parse_args()

    present, _ = resolve_scenarios(a.exp_name, a.exp_num, required=SCEN_ORDER)
    jobs = []
    for sc in [s for s in SCEN_ORDER if s in present]:
        for s in dm.get_seeded_simulation_output_dirs(one_sod(a.exp_name, sc, a.exp_num))[:a.seeds]:
            jobs.append((sc, s))
    print(f"[tx] {len(jobs)} simulations", flush=True)

    os.makedirs(a.out, exist_ok=True)
    per_scen, failed = {}, []
    with Pool(a.procs) as pool:
        for i, (sc, sd, rec, err) in enumerate(pool.imap_unordered(_one, jobs, chunksize=1), 1):
            if err:
                failed.append((sc, sd, err))
            else:
                per_scen.setdefault(sc, []).append(rec)
            if i % 25 == 0 or i == len(jobs):
                print(f"[tx] {i}/{len(jobs)}", flush=True)

    try:
        meta = scenario_meta(a.exp_name, a.exp_num)
    except Exception as exc:
        print(f"[tx] scenario_meta unavailable: {exc}")
        meta = {}
    try:
        for sc, on in onset_meta(a.exp_name, a.exp_num).items():
            if sc in meta:
                meta[sc]["onset"] = on
    except Exception as exc:
        print(f"[tx] onset_meta unavailable, meta gets no onset: {exc}")
    content = {}
    for sc in per_scen:
        per_scen[sc].sort(key=lambda r: r["seed"])
        content[f"tx_{sc}.json"] = dump_atomic({"scenario": sc, "cells": CELLS, "runs": per_scen[sc]},
                                               os.path.join(a.out, f"tx_{sc}.json"))

    import kinds
    idx = {"scenarios": [s for s in SCEN_ORDER if s in per_scen], "cells": CELLS,
           "code": code_hash(), "kind": "transmission_table", "version": kinds.version("transmission_table"),
           "counts": {s: len(v) for s, v in per_scen.items()},
           "seeds": {s: [r["seed"] for r in v] for s, v in per_scen.items()}, "content": content, "meta": meta,
           "failed": [{"scenario": s, "seed": d, "why": w} for s, d, w in failed]}
    dump_atomic(idx, os.path.join(a.out, "index.json"), indent=1)

    print(f"\n[tx] wrote {sum(len(v) for v in per_scen.values())} simulations to {a.out}")
    for s in idx["scenarios"]:
        rs = per_scen[s]
        ev = sum(r["n_events"] for r in rs)
        print(f"  {s:12s} {len(rs):3d} simulations  {ev:9,d} events  "
              f"{sum(r['n_starting_infected'] for r in rs):5,d} starting infected")
    if failed:
        print(f"\n[tx] {len(failed)} FAILED")
        for s, d, w in failed[:10]:
            print(f"  {s} {d}: {w}")
    else:
        print("\n[tx] both routes agree on every simulation, every cell, every day")


if __name__ == "__main__":
    main()
