"""The record-kind registry: per kind of saved record, the function that
computes it (`entry`), the record kinds it reads (`inputs`), the function that
gives those by content for one request (`reads`) and the names left out of its
code digest.

    digests()            {kind: codehash.closure_digest(entry, outside(kind))}
    version(kind)        the ledgered version of that digest, else dev-<digest>
    inputs(kind, ...)    {name: content digest} of what one record reads
    fixture_run(kind)    the fixture recomputation versions.prove_with needs

An entry is a top-level function called with (store or Experiment, *parts), so
every argument that can move its result is in the key. records.py keys a
record on kind, version, parts and inputs.

Derived values (views.py) are in no closure: no entry reaches a function of
views.py, which test_record_keys.py and test_import_rules.py hold.
"""
import functools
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

import versions

# Outside every digest: where a record is kept, how its key is made, which
# experiment it belongs to -- never what it holds. A bare name matches a global
# of that name in any repository file, `module.name` an attribute read through it.
OUTSIDE = {
    "_memo": "panels' door to records.py",
    "_xmemo": "explore's door to records.py",
    "explore._xmemo": "the same, from outbreaks and clades",
    "records": "the reader and writer of saved records",
    "kinds": "this registry",
    "versions": "the ledger",
    "_content": "key-making: a saved record's content digest",
    "_build_content": "key-making: a clade build's content digest",
    "_tx_content": "key-making: the transmission table's content digest",
    "run_contents": "key-making: the per-seed export's content digests",
    "panel_content": "key-making: an explore_panel record's content digest",
    "_panel_content": "the same, from outbreaks",
    **{n: "key-making: a kind's inputs by content" for n in (
        "_in_build", "_in_build_tx", "_in_tx", "_in_across", "_in_runs", "_in_panel",
        "_in_run", "_in_scenario")},
    "dump_atomic": "atomic file write (exports)",
    "code_hash": "the clade build's directory token",
    "compute.code_hash": "the same, through compute",
    "TAG": "record kind's name (clades)",
    "COUNTS_TAG": "record kind's name (clades)",
    "ch": "codehash: digest functions",
    "clean_params": "request parser; its output is the key's parts",
    "read_mf": "request parser",
    "read_params": "request parser (explore)",
    "explore.read_params": "the same, from outbreaks",
    "read_rules": "request parser (outbreaks)",
    "_read": "request parser (clades)",
    "_build_dir": "location of a clade build",
    "compute.params_key": "location: a clade build's folder name",
    "ssod_for": "location: a simulation's output folder",
    "compute.ssod_for": "the same, through compute",
    "one_sod": "location: a scenario's output folder",
    "dm": "simplicity.dir_manager: folder layout",
    "_data_dir": "location: Data/, from the working directory",
}

KINDS = {
    "clade_build": dict(entry=compute._one, inputs=()),
    "daily": dict(entry=panels._daily_build, inputs=()),
    "anchors": dict(entry=explore._run_meta_build, inputs=()),
    "transmission_table": dict(entry=export_transmissions._one, inputs=()),
    "per_seed_export": dict(entry=export_clade_explorer._export_seed, inputs=()),
    "p1": dict(entry=panels.panel1, inputs=("clade_build",), reads=panels._in_build),
    "p1c": dict(entry=panels.panel1_clades, inputs=("clade_build",), reads=panels._in_build),
    "p1h": dict(entry=panels.panel1_hosts, inputs=("clade_build", "transmission_table"),
                reads=panels._in_build_tx),
    "p2": dict(entry=panels.panel2, inputs=("transmission_table",), reads=panels._in_tx),
    "p3": dict(entry=panels.panel3, inputs=("clade_build",), reads=panels._in_build),
    "p3b": dict(entry=panels.panel3_breakouts, inputs=("clade_build",), reads=panels._in_build),
    # one per clade build; the across answer is a derived value over them (panels.across)
    "across_rows": dict(entry=panels.across_rows, inputs=("clade_build",), reads=panels._in_build),
    "across_ci": dict(entry=panels._across_ci, inputs=("across_rows",), reads=panels._in_across),
    "across_size": dict(entry=panels._across_size, inputs=("across_rows",), reads=panels._in_across),
    # the seed list is in the key as the inputs' names
    "explore_panel": dict(entry=explore._panel_build, inputs=("daily", "anchors"), reads=explore._in_runs,
                          outside={"panels._daily_series": "input record kind daily",
                                   "run_meta": "input record kind anchors"}),
    "outbreak_grid": dict(entry=outbreaks._grid_build, inputs=("explore_panel",), reads=outbreaks._in_panel,
                          outside={"explore.explore_panel": "input record kind explore_panel"}),
    "outbreaks": dict(entry=outbreaks._outbreaks_build, inputs=("explore_panel",), reads=outbreaks._in_panel,
                      outside={"explore.explore_panel": "input record kind explore_panel"}),
    "run_clades": dict(entry=clades._run_answer, inputs=("per_seed_export",), reads=clades._in_run),
    "clade_counts": dict(entry=clades._counts_build, inputs=("per_seed_export",), reads=clades._in_scenario),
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


@functools.lru_cache(maxsize=None)
def code(kind):
    """digest(kind), computed once per process: what the doors key and stamp with."""
    return digest(kind)


def version(kind):
    """The kind's version for a key: ledgered, else dev-<digest>."""
    return versions.version_of(kind, code(kind), _ledger())


@functools.lru_cache(maxsize=1)
def _ledger():
    return versions.load()


def token(kind):
    """The version as a file-name token: v<n>, or dev-<digest>."""
    v = version(kind)
    return v if v.startswith("dev-") else f"v{v}"


def entry(kind):
    """The kind's entry as its module holds it now."""
    e = KINDS[kind]["entry"]
    return getattr(sys.modules[e.__module__], e.__name__)


def inputs(kind, where, parts):
    """{name: content digest} of the records one record of `kind` at `parts` reads."""
    r = KINDS[kind].get("reads")
    return getattr(sys.modules[r.__module__], r.__name__)(where, *parts) if r else {}


def fixture_run(kind):
    raise NotImplementedError("fixture_run arrives when the record keys move to records.py")
