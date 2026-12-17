#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Export per-seed data for the interactive clade explorer.

The browser must be able to reproduce the pipeline's clustering EXACTLY, so
what gets shipped is the clustering's own decisions, not an approximation:

  parent / host / nedge / depth / tem   one row per lineage
  egain_ptr / egain, eloss_ptr / eloss  the mutations each lineage's edge gains
                                        and loses against its parent, as CSR
                                        (base64 Uint32, n+1 pointers); ids are
                                        run-local, from the same lin2mut as
                                        the clustering's edge_muts
  sib_rank                              each lineage's rank under the key the
                                        clustering orders siblings by,
                                        (Time_emergence, name)
                                        (clustering.py:476); `tem` is whole
                                        days and cannot break same-day ties
  starts[ct]                            the nodes that START a clade at that
                                        shared-mutation threshold, taken from
                                        cluster_lin_into_clades_with_meta
  total_tx                              the run's transmission events,
                                        cl.transmission_total: the m_T floor's
                                        total in the clade build, which can
                                        exceed the sum of `hosts`
  ninf                                  infected hosts at each kept sample,
                                        from simulation_trajectory.csv
  in_daily                              one Uint8 per lineage: 1 when it has
                                        any row in lineage_frequency (the
                                        daily record), at any time and any
                                        frequency, else 0; the clade build
                                        keeps a clade only when one of its
                                        lineages has (compute.run_context
                                        `seen`), which the 120 kept samples
                                        cannot tell

From those the page rebuilds clade membership, definer sets, the majority vote
(with or without the parent-root leak), size-merging and colours -- all exact.
A depth-only shortcut was tested and rejected: it puts 11% of lineages in a
different clade on edge_case seed_0001, where back-mutations and second hits
make net divergence non-monotone.

Frequencies are downsampled in time and quantised to uint16; they feed a
stacked area plot, nothing numerical.

  python -I figures_data_processing/export_clade_explorer.py --stamp 1 --out <store>/runs
"""
import os
import sys
import base64
import argparse
from multiprocessing import Pool

import numpy as np
import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path[:0] = [os.path.join(ROOT, 'figures_data_processing'), os.path.join(ROOT, 'figures_data_processing', 'prep'), ROOT]   # this checkout's simplicity/

import simplicity.dir_manager as dm
import simplicity.output_manager as om
import simplicity.clustering as cl
import burnin as pre
from _scenarios import EXP_NAME, resolve_scenarios, one_sod, scenario_meta
from atomic_json import dump_atomic
import storefile as sf

SCEN_ORDER = ["control", "SOT", "HIV_low", "HIV_high", "edge_case"]
THRESHOLDS = [0, 3, 5, 7, 10, 15, 20]
N_TIMES = 120


def _b64(a):
    return base64.b64encode(np.ascontiguousarray(a).tobytes()).decode("ascii")


def _csr(key, rows):
    """{key_ptr, key}: per-row id lists as CSR, base64 Uint32."""
    ptr = np.zeros(len(rows) + 1, np.uint32)
    ptr[1:] = np.cumsum([len(r) for r in rows])
    return {f"{key}_ptr": _b64(ptr),
            key: _b64(np.array([x for r in rows for x in r], np.uint32))}


def sample_index(n):
    """Which of a run's n frequency samples the export keeps."""
    return np.unique(np.linspace(0, n - 1, min(N_TIMES, n)).astype(int))


def sib_order(ph):
    """Row positions of ph sorted by the clustering's sibling key,
    cluster_lin_into_clades_with_meta's (lin2time.get(c, inf), str(c))."""
    lin2time = dict(zip(ph["Lineage_name"], ph["Time_emergence"]))
    key = [(lin2time.get(c, float("inf")), str(c)) for c in ph["Lineage_name"]]
    return sorted(range(len(key)), key=key.__getitem__)


def infected_at(traj, t):
    """Infected hosts at each time in t: the trajectory's `infected` column at
    its last row on or before t."""
    tt = traj["time"].to_numpy(float)
    j = np.searchsorted(tt, np.asarray(t, float), side="right") - 1
    return traj["infected"].to_numpy()[np.clip(j, 0, None)].astype(np.uint32)


def _export_seed(job):
    scenario, ssod, outdir = job
    sys.setrecursionlimit(200000)
    seed = os.path.basename(ssod)
    tag = f"{scenario}__{seed}"
    try:
        ph = om.read_phylogenetic_data(ssod)
    except Exception as exc:
        return tag, 0, f"read failed: {exc}", None

    # ---- lineage table, ordered parents-before-children -------------------
    ph = ph.sort_values("Time_emergence", kind="mergesort").reset_index(drop=True)
    names = ph["Lineage_name"].tolist()
    idx = {n: i for i, n in enumerate(names)}
    n = len(names)
    if n < 2:
        return tag, 0, "fewer than 2 lineages", None

    par = np.full(n, -1, np.int32)
    for i, p in enumerate(ph["Lineage_parent"]):
        if p is not None and not (isinstance(p, float) and np.isnan(p)):
            j = idx.get(p, -1)
            if j != i:
                par[i] = j
    # a parent must precede its child; emergence order should guarantee it
    bad = int(np.sum(par >= np.arange(n)))

    lin2mut = cl.build_lineage_to_mutation_dict(ph)
    depth = np.array([len(lin2mut[m]) for m in names], np.uint16)
    nedge = np.zeros(n, np.uint8)
    mid, gain, loss = {}, [], []
    for i, m in enumerate(names):
        pm = lin2mut[names[par[i]]] if par[i] >= 0 else frozenset()
        g = lin2mut[m] - pm
        nedge[i] = min(255, len(g))
        gain.append(sorted(mid.setdefault(x, len(mid)) for x in g))
        loss.append(sorted(mid.setdefault(x, len(mid)) for x in pm - lin2mut[m]))
    host = np.array([1 if str(h).strip().lower().startswith("long") else 0
                     for h in ph["Host_type"]], np.uint8)
    tem = np.clip(ph["Time_emergence"].to_numpy(float), 0, 65535).astype(np.uint16)
    sib_rank = np.empty(n, np.uint32)
    sib_rank[sib_order(ph)] = np.arange(n, dtype=np.uint32)

    # ---- clade boundaries, from the pipeline's own clustering -------------
    starts = {}
    for ct in THRESHOLDS:
        _c2l, _l2c, _pcm, meta = cl.cluster_lin_into_clades_with_meta(
            ph, shared_mut_threshold=ct)
        roots = [idx[r] for r in meta["root_lineage"] if r in idx]
        starts[str(ct)] = _b64(np.sort(np.array(roots, np.uint32)))

    # ---- infections attributable to each lineage --------------------------
    # Clade size in lineages counts intra-host diversification; long shedders
    # produce that by construction. The epidemiological size is how many
    # individuals carry the clade, so ship it alongside. Transmission events
    # only, as the build counts them: the starting infected had no transmitter.
    try:
        ind = om.read_individuals_data(ssod)
        per = cl.transmitted_lineages(ind).value_counts()
        hosts = np.array([int(per.get(m, 0)) for m in names], np.uint32)
        total_tx = cl.transmission_total(ind)      # the build's m_T floor total, not sum(hosts)
    except Exception as exc:
        return tag, 0, f"individuals_data failed: {exc}", None

    # ---- frequency, downsampled and quantised -----------------------------
    try:
        lf = om.read_lineage_frequency(ssod)
        in_daily = pd.Index(names).isin(lf["Lineage_name"].unique()).astype(np.uint8)
        all_t = np.unique(lf["Time_sampling"].to_numpy(float))
        pick = sample_index(len(all_t))
        # only the kept samples are pivoted: the dense frame is times x lineages
        lf = lf[lf["Time_sampling"].isin(all_t[pick])]
        F = lf.pivot(index="Time_sampling", columns="Lineage_name",
                     values="Frequency_at_t").sort_index()
        if len(F) != len(pick):
            raise ValueError(f"{len(F)} sample times kept, expected {len(pick)}")
        times = np.clip(all_t[pick], 0, 65535).astype(np.uint16)
        F = F.reindex(columns=names).fillna(0.0)
        M = np.clip(F.to_numpy(float), 0, 1)
        q = np.rint(M * 65535).astype(np.uint16)          # time x lineage
        nzt = q > 0
        first = np.where(nzt.any(axis=0), nzt.argmax(axis=0), -1)
        last = np.where(nzt.any(axis=0),
                        len(pick) - 1 - nzt[::-1].argmax(axis=0), -2)
        f_start = first.astype(np.int32)
        f_len = (last - first + 1).clip(0).astype(np.uint16)
        vals = np.concatenate([q[f_start[i]:f_start[i] + f_len[i], i]
                               for i in range(n) if f_len[i] > 0]) \
            if (f_len > 0).any() else np.zeros(0, np.uint16)
    except Exception as exc:
        return tag, 0, f"frequency failed: {exc}", None

    # ---- infected hosts at the same samples, and the burn-in day ----------
    try:
        traj = om.read_simulation_trajectory(ssod)
        ninf = infected_at(traj, all_t[pick])
        phi = pre.phi_of(traj)
        end = float(om.read_final_time(ssod))
    except Exception as exc:
        return tag, 0, f"trajectory failed: {exc}", None

    obj = {
        "scenario": scenario, "seed": seed, "n": int(n),
        "thresholds": THRESHOLDS,
        "parent": _b64(par), "host": _b64(host), "nedge": _b64(nedge),
        **_csr("egain", gain), **_csr("eloss", loss),
        "depth": _b64(depth), "tem": _b64(tem), "sib_rank": _b64(sib_rank), "hosts": _b64(hosts),
        "total_tx": int(total_tx),
        "starts": starts,
        "times": _b64(times),
        "f_start": _b64(f_start), "f_len": _b64(f_len),
        "f_vals": _b64(vals.astype(np.uint16)),
        "ninf": _b64(ninf), "in_daily": _b64(in_daily),
        "order_ok": bad == 0,
    }
    path = os.path.join(outdir, f"{tag}.json")
    content = dump_atomic(obj, path, separators=(",", ":"))
    return tag, sf.digest(path)[0], None, dict(
        phi=None if phi is None else round(phi, 2), end=round(end, 2), content=content)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--stamp", default="latest")
    ap.add_argument("--exp-name", type=str, default=EXP_NAME)
    ap.add_argument("--out", required=True)
    ap.add_argument("--seeds", type=int, default=50)
    ap.add_argument("--procs", type=int, default=4)
    a = ap.parse_args()
    from _scenarios import resolve_stamp
    a.stamp = resolve_stamp(a.stamp, a.exp_name)
    os.makedirs(a.out, exist_ok=True)

    present, _ = resolve_scenarios(a.exp_name, a.stamp, required=SCEN_ORDER)
    jobs, index = [], []
    for sc in [s for s in SCEN_ORDER if s in present]:
        seeds = dm.get_seeded_simulation_output_dirs(one_sod(a.exp_name, sc, a.stamp))
        jobs += [(sc, s, a.out) for s in seeds[:a.seeds]]
    print(f"[export] {len(jobs)} seeds x {len(THRESHOLDS)} thresholds")

    total, failed = 0, []
    with Pool(a.procs) as pool:
        for i, (tag, size, err, run) in enumerate(
                pool.imap_unordered(_export_seed, jobs, chunksize=1), 1):
            if err:
                failed.append((tag, err))
            else:
                total += size
                index.append({"tag": tag, "scenario": tag.split("__")[0],
                              "seed": tag.split("__")[1], "bytes": size, **run})
            if i % 25 == 0 or i == len(jobs):
                print(f"[export]   {i}/{len(jobs)}  {total/1e6:.1f} MB", flush=True)

    meta = scenario_meta(a.exp_name, a.stamp)
    sys.path.insert(0, os.path.join(ROOT, "figures_data_processing"))
    import kinds
    dump_atomic({"exp_name": a.exp_name, "stamp": a.stamp,
                 "kind": "per_seed_export", "version": kinds.version("per_seed_export"),
                 "thresholds": THRESHOLDS, "n_times": N_TIMES,
                 "scenarios": {s: {"ratio": meta.get(s, {}).get("ratio", 0.0),
                                   "duration": meta.get(s, {}).get("duration")}
                               for s in SCEN_ORDER if s in present},
                 "seeds": sorted(index, key=lambda r: (r["scenario"], r["seed"]))},
                os.path.join(a.out, "index.json"), separators=(",", ":"))
    print(f"[export] total {total/1e6:.1f} MB in {len(index)} files")
    for t, e in failed[:10]:
        print(f"[export][warn] {t}: {e}")
    if failed:
        print(f"[export][warn] {len(failed)} of {len(jobs)} seeds failed; index.json lists the rest")
    if failed or not index:
        sys.exit(1)
