"""The record-kind registry: per kind of saved record, the function that
computes it, the names left out of its code digest and the record kinds it reads.

    digests()            {kind: codehash.closure_digest(entry, outside(kind))}
    fixture_run(kind)    the fixture recomputation versions.prove_with needs

An entry is the top-level function whose closure holds the record's maths.
Where today's code computes a record in a nested function, the entry is the
enclosing function until the keys move (`nested`).
"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
for _p in (ROOT, os.path.join(HERE, "prep"), HERE):
    if _p not in sys.path:
        sys.path.insert(0, _p)

import codehash as ch
import compute
import clades
import explore
import export_clade_explorer
import export_transmissions
import outbreaks
import panels

# Outside every digest: where a record is kept, how its key is made, which
# experiment it belongs to -- never what it holds. A bare name matches a global
# of that name in any repository file, `module.name` an attribute read through it.
OUTSIDE = {
    "_memo": "panels' memo read/write",
    "_xmemo": "explore's memo read/write",
    "explore._xmemo": "the same, from outbreaks and clades",
    "write_memo": "atomic memo write",
    "panels.write_memo": "the same, from explore",
    "dump_atomic": "atomic file write (per-seed export)",
    "_served": "attaches NOTES and the cached flag after the memo",
    "_panel_cache_path": "memo file name",
    "layout.memo_dir": "memo folder",
    "scoped_hash": "key-making",
    "_deps": "key-making: resolves MEMO_DEPS",
    "MEMO_DEPS": "key-making table",
    "MEMO_INFRA": "key-making table",
    "LEGACY": "key aliases",
    "OWN_DEPS": "key-making table",
    "code_hash": "key-making: whole-file digests",
    "compute.code_hash": "the same, through compute",
    "own_hash": "key-making: names_hash over OWN_DEPS",
    "outbreaks.own_hash": "the same, from clades",
    "_panel_deps": "key-making: explore_panel's deps read off its source",
    "_key_parts": "key-making: outbreaks' memo parts",
    "_file_id": "key-making: an input file's content digest",
    "TAG": "memo tag (clades)",
    "COUNTS_TAG": "memo tag (clades)",
    "ch": "codehash: digest functions",
    "clean_params": "request parser; its output is the key's parts",
    "read_mf": "request parser",
    "read_params": "request parser (explore)",
    "explore.read_params": "the same, from outbreaks",
    "read_rules": "request parser (outbreaks)",
    "_read": "request parser (clades)",
    "pick_fields": "request parser, applied after the memo",
    "tx_stamp": "key part: the transmission table's identity",
    "values_on_disk": "key part: which m_T builds exist",
    "_build_dir": "location of a clade build",
    "compute.params_key": "location: a clade build's folder name",
    "_run_path": "location of a per-seed export file",
    "ssod_for": "location: a simulation's output folder",
    "compute.ssod_for": "the same, through compute",
    "one_sod": "location: a scenario's output folder",
    "dm": "simplicity.dir_manager: folder layout",
    "_data_dir": "location: Data/, from the working directory",
    "EXP_NUM": "experiment identity, set at run time",
    "EXP_NAME": "experiment identity",
}

KINDS = {
    "clade_build": dict(entry=compute._one, inputs=()),
    "daily": dict(entry=panels._daily_series, inputs=(), nested="build"),
    "anchors": dict(entry=explore._run_meta_build, inputs=()),
    "transmission_table": dict(entry=export_transmissions._one, inputs=()),
    "per_seed_export": dict(entry=export_clade_explorer._export_seed, inputs=()),
    "p1": dict(entry=panels.panel1, inputs=("clade_build",)),
    "p1c": dict(entry=panels.panel1_clades, inputs=("clade_build",)),
    "p1h": dict(entry=panels.panel1_hosts, inputs=("clade_build", "transmission_table")),
    "p2": dict(entry=panels.panel2, inputs=("transmission_table",)),
    "p3": dict(entry=panels.panel3, inputs=("clade_build",)),
    "p3b": dict(entry=panels.panel3_breakouts, inputs=("clade_build",)),
    "across": dict(entry=panels.across_the_set, inputs=("clade_build",)),
    "across_ci": dict(entry=panels._across_ci_of, inputs=("across",)),
    "across_size": dict(entry=panels._across_size_of, inputs=("across",)),
    # the seed list comes from the per-seed export's and the transmission table's indexes
    "explore_panel": dict(entry=explore._panel_build,
                          inputs=("daily", "anchors", "per_seed_export", "transmission_table"),
                          outside={"panels._daily_series": "input record kind daily",
                                   "run_meta": "input record kind anchors"}),
    "outbreak_grid": dict(entry=outbreaks.outbreak_grid, inputs=("explore_panel",), nested="build",
                          outside={"explore.explore_panel": "input record kind explore_panel"}),
    "outbreaks": dict(entry=outbreaks.outbreaks, inputs=("explore_panel",), nested="build",
                      outside={"explore.explore_panel": "input record kind explore_panel"}),
    "run_clades": dict(entry=clades.run_clades, inputs=("per_seed_export",), nested="lambda"),
    "clade_counts": dict(entry=clades.clade_counts, inputs=("per_seed_export",), nested="build"),
}


def outside(kind):
    return tuple(sorted(set(OUTSIDE) | set(KINDS[kind].get("outside", {}))))


def digest(kind):
    return ch.closure_digest(KINDS[kind]["entry"], outside(kind))


def names(kind, bare=False):
    """The closure's keys; bare: without `outside`."""
    return ch.closure_names(KINDS[kind]["entry"], () if bare else outside(kind))


def digests():
    return {k: digest(k) for k in KINDS}


def fixture_run(kind):
    raise NotImplementedError("fixture_run arrives when the record keys move to records.py")
