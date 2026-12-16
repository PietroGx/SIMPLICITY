# figures_data_processing -- the studio's data code

The data side of the paper's figures: clade builds, panel computations, the
exploration measurements, Figure 1's model frames, and the scripts that prepare
and pack them on the cluster. What the studio kept from the retired
`scripts/nature_plots` is in `prep/`: the scenario list, the clade build's
episode rules, the burn-in day and Figure 1's modules.

The studio itself (its server and pages) and the experiment settings tool
moved to the SIMPLICITY-suite project in v2.6.21 (`tools/studio`,
`tools/settings`). The suite imports this directory's modules from a
SIMPLICITY checkout, so the modules here keep their names and entry points.
Running the page, its tabs and its browser checks are documented there.

Vocabulary: `GLOSSARY.md` at the repo root.
Design and the decisions behind each panel: `tests/artifacts/STUDIO_PLAN.md`.

## Data

```
Data/figures/<name>_<stamp>/    one experiment (layout.py, sweep.py --print-paths)
  exploration/                  the store: what panels.py and explore.py read
    cache/<build>/              clade builds, keyed by parameters and the version
                                of the record kind clade_build (kinds.py)
    cache/_explore/ _panels/    the exploration tabs' saved records (<kind>_<key>.rec)
    runs/     55 MB             phylogeny + sparse lineage frequency, 250 runs (120 time points),
                                export_clade_explorer.py
    tx/                         per-day 2x2 transmission counts by host type, and per-day
                                jump tables per transmitter type (export_transmissions.py)
  fig1_model/                   Figure 1's model frames + index.json (fig1_model.py export), packed
  fig1/                         fig1.json + index.json, Figure 1's data (fig1.py build), local only
  fig3/ fig4/ fig5/ cache/      each figure's saved records (layout.MEMO_HOME)
```

The builds stay at `exploration/cache/<build>`. A saved record that reads a
build is keyed by the build's content, not by its place or its file times.
`python -I figures_data_processing/layout.py migrate [--apply] [--prune]` moves a
pre-v2.5.21 store into this layout; `--prune` deletes builds at another version,
`.json` memos from before `records.py`, and saved records at another version of
their kind or keyed on a clade build that is no longer there.

**`runs/` is not deletable.** It is the only source for the phylogeny, the
Muller plot and the episode grid. The artifact-era `clades/` store and
`runs/formation.json` were deleted in v2.5.4; `formation.json` is regenerable
with `tests/clade_formation_grid.py --json`.

A clade build's key is
`k7_m0.01_w15_p0.1_lo0.1_hi0.9_post__<version of clade_build>`
(`compute.code_hash()`): `v<n>` once the version ledger (`versions.py`) holds
the kind, `dev-<digest>` until then. The digest covers every function the build
calls, in `compute.py`, `prep/clade_preprocess.py` and `simplicity/clustering.py`
alike: an uncommitted one-line change to the clade walk once altered what a
clade is while `compute.py` was untouched, and 24 builds carried the new maths
under a key claiming the old. Its `index.json` names the kind and version, the
seeds of each scenario and the content digest of each scenario file, taken when
the file is written; `tx/index.json` and `runs/index.json` do the same.

Every other saved record is one file `<kind>_<key>.rec` written by `records.py`
(each figure's `cache/`; exploration tabs: `exploration/cache/_panels/` and
`_explore/`): line 1 says what made it, line 2 is the data. The key is the
record kind (`kinds.py`), the kind's version, the request, and the content
digests of the records it reads. No file time and no upstream code is in it: a
build recomputed to the same content keeps every record that reads it, and an
edit re-keys only the kinds whose own functions changed.

### Versions

A record kind's version comes from the ledger, `versions.json`: each version
holds the code digests (`codehash.closure_digest` of the kind's entry, with the
Python version beside each) that compute the same records. An edit inside a
kind's closure moves its digest; until it is ledgered the kind's records key as
`dev-<digest>` and are recomputed, never served from an older version.

```bash
python -I figures_data_processing/versions.py check          # which kinds are unledgered; the drivers run it
python -I figures_data_processing/versions.py prove [KIND]   # here, on the fixture; none: every unledgered kind
python -I figures_data_processing/versions.py files          # the repository files in any kind's closure
```

`prove` recomputes every record kind on the refactoring fixture
(`make_test_refactor_fixture.py`) and compares each record's content with the
reference in `test_reference_refactor/_record_digests.json`. Identical records,
and every changed closure function called on the fixture: the digest joins the
kind's version, nothing is recomputed. Identical records but a changed function
that never ran: refused. Different records: a new version; only that kind's
records, and those that read content that changed, are recomputed.
`run_precompute.sh`, `pack_cache.sh` and `scripts/launchers/run_pipeline_and_grid.sh`
refuse an unledgered digest and modified or untracked closure files.

The AST dump behind a digest can differ between Python versions. If the
cluster's interpreter is not the one `prove` ran under, `versions.py check`
fails there; on the cluster, at the same clean commit,
`python -I figures_data_processing/versions.py digests > F`, then here
`python -I figures_data_processing/versions.py add --from F` and commit the ledger.

`/api/index` (`panels.index`) serves the version marker (`versions.marker()`:
package version, `api`, each kind's version, the ledger's digest) as `versions`,
and the simulations per scenario as `n_seeds`. The pack manifest records the
marker; `layout.py unpack` warns when this checkout's kind versions differ.
`api` in `versions.json` goes up when the surface the suite relies on moves
(the parameters of the functions it calls, the key paths of the pinned fixture
answers): `versions.py surface` says whether it moved, `--record` stores it,
and `test_versions.py` fails while it has moved and `api` has not.

**`runs/` is not good enough for episodes.** It is downsampled to 120 time
points about 9 days apart; episode rise times land at 30-39 days, so a whole
rise would be 3-4 samples. The clade pass therefore reads the raw run output at
daily resolution and clusters with `simplicity.clustering`'s own function
rather than reimplementing it.

The Sweep time tab used to measure on `runs/` anyway, which showed it one
number and panel 3 another -- 275 emergence episodes against 13 on one run.
Since v2.5.4 it reads `/api/run_daily`, which serves the daily record, and the
episodes are detected once in python (`panels.run_daily` calling
`compute.episodes_of` and `compute.rise_of`); the browser draws what it is
given. `runs/` is still what the phylogeny and the Muller plot are drawn from --
those are shapes, not numbers.

It now reads `/api/explore` (`explore.py`) instead, which measures on the same
daily record with no clade build behind it, so every detection rule moves:
smoothing kernel, window and log space; relative and absolute prominence,
minimum separation and width, censored peaks; the episode start (last trough,
below a fraction of the peak, prominence base); hidden time from emergence in
host or from first transmission; first or largest breakout. Its settings are
its own (`sd*`), never the build parameters. At Figure 5's rules it returns
exactly what `/api/run_daily` does, which `check_explore.py` asserts clade by
clade. `explore()` itself saves nothing, so editing it re-keys nothing.

Figure 5 (the studio's tab 5) always measures with the detection tabs'
rules (`/api/explore_panel`, every simulation). The clade build's own episodes
(`/api/panel?n=3b`) are equal to them at Figure 5's rules for every clade of
every run, which `check_explore.py` asserts.

The only slow step is clustering, which depends on k and m_T alone. Per run it
is cached on disk -- the daily record in `cache/_panels/`, the hidden-time
anchors and long-born definer counts in `cache/_explore/` -- by
`warm_explore.py` (about 6 min for 250 runs on 3 local cores), and on the
cluster by `slurm_explore.sh`, which `run_precompute.sh` submits after tx and
runs (it reads their index files), also when the launcher calls it for a
stamped experiment. After that a new
rule set costs one detection pass over every run, cached on disk per rule set. At the
operating point the warm also stores each run's `/api/run_clades` answer and,
after the default Figure 5 panel, its `/api/outbreaks` answers as the pages ask
at their defaults (every scenario, each one, each run).

## Rebuilding


```bash
# the transmission table. Reads each run's phylogeny for the jump tables,
# ~1.5 s a run; 250 runs took 1 min 40 s at --procs 4
python -I figures_data_processing/export_transmissions.py --out <store>/tx --procs 2   # <store> = .../exploration

# one clade build -- clades, composition, burden, episodes at one k. ~12 min
python -I figures_data_processing/compute.py --out Data/figures/impact_long_shedders_1/exploration/cache --procs 2 \
    --k 7 --win 15 --prom 0.10 --window post
```

Every studio script puts its own checkout's root first on `sys.path`, so
under `-I` it imports that checkout's `simplicity/`, not the editable install's
(whichever checkout ran `pip install -e`).

`fig1.py build --stamp N --store <experiment>` writes `<experiment>/fig1/`: one
process, ~6 min, ~1 GB. The studio's Figure 1 tab starts it on its own (below).

Use `--procs 2`. The box has 4 cores and about 4 GB free with swap already in
use; the exporter costs roughly `0.15 + procs x 0.9` GB.

## Preparing the figure data

One command runs every step after the simulations, on the cluster or here:

```bash
python -I figures_data_processing/prepare.py --stamp 2 --slurm [--pack] [--dry-run]    # Slurm jobs
python -I figures_data_processing/prepare.py --stamp 2 --local [--procs 2] [--pack]    # here, in order
#   --local: --only tx,runs  --skip check  --all-builds (the whole grid, 21 groups)
#   --slurm: anything after `--` goes to run_precompute.sh (--limit N, --resubmit, ...)
```

A pipeline run does the same once its experiments are sealed:
`run_impact_long_shedders_pipeline.py --prepare-figures [--pack-results]`
(Slurm jobs under `--runner slurm`, `--local` otherwise). `--pack-results`
packs the run's data into its run export, `Data_Export/<name>_#<stamp>/`
(`calibration/`, `experiment/`), and with `--prepare-figures` also the figure
data (`figures/`). Both are off by default.
`scripts/launchers/run_pipeline_and_grid.sh` runs `prepare.py --slurm` as its stage 2 and
packs both unless `--no-compress`; see "The run export" below.

| step | `--local` runs | `--slurm` job | depends on |
|---|---|---|---|
| check | `run_precompute.sh --check-only` | the same checks, on the login node | -- |
| tx | `export_transmissions.py` | `slurm_tx.sh` (30 min, 8G, 4 cpu) | -- |
| runs | `export_clade_explorer.py` | `slurm_runs.sh` (1 h, 16G, 4 cpu) | -- |
| fig1_model | `fig1_model.py export` | `slurm_fig1_model.sh` (1 h, 8G, 1 cpu) | -- |
| explore | `warm_explore.py` at the operating point (with each run's `run_clades`), its Figure 5 panel and S3's levels, and the default panel's `outbreaks` per scenario and per run | `slurm_explore.sh` at every (k, m_T) of the grid (4 h, 16G, 4 cpu), then one task for the Figure 5 panels at each pair and at S4's levels (6 h) | tx, runs |
| grid | `compute.py` at the operating point; `--all-builds`: `sweep.py` | `slurm_precompute.sh`, one (k, m_T) group of 8 builds a task, 21 tasks (3 h, 16G, 4 cpu) | -- |
| warm | `warm_panels.py` | `slurm_warm.sh`, 32 shards by a hash of each job (1 h, 16G, 4 cpu) | grid, tx, runs, explore |
| pack | `pack_cache.sh --here` (`--partial` unless `--all-builds`) | `pack_cache.sh` (3 h, 16G, 8 cpu) | everything, afterany |

`--slurm` is `run_precompute.sh` with `--no-pack` unless `--pack`; calling it
directly still works (`--dry-run`, `--warm-shards 0`, `--resubmit`, `--limit N`,
`--calibrate`, `--check-only`). `--local` skips a step whose prerequisite
failed and exits nonzero if any step failed or was skipped.

**Figure 1 itself is not a step; its model frames are.** `fig1_model` computes
the four frames that need only the simulation output (panels A and B, the model
global and intra-host clocks) into `fig1_model/`, which is packed. Figure 1
also reads patient data in `Data/RealWorldData/` that is not on the cluster and
cannot be on git, so the studio builds `fig1/` here from `fig1_model/` and those
files: opening Figure 1 with `fig1/` missing, or stale (its code, its input
files or `fig1_model/` changed, `fig1.load`), starts `fig1.py build` as a job
and redraws when it ends. Without `fig1_model/` the
build computes the frames from the simulation output, if it is here, and its
log says which. `fig1/` is never packed (`layout.LOCAL`), because it holds
values derived from the patient data; `layout.py pack` refuses a patient file
in any section and any file in `fig1_model/` other than `fig1_model.FILES`.

The pack job (`layout.py pack`) writes `Data_Export/<name>_#<stamp>/figures/`
(`Data_Export/figures/<name>_<stamp>/` until v2.6.33, still `--out`):
one `.tar.gz` per section (exploration, fig2..fig5, fig1_model), only
builds at the current clade_build version, split into `_partNN` files of at most 1 GB that each
unpack on their own, plus a manifest with checksums, the version marker and the extract line. A
missing `tx/` or `runs/` is a warning, a partial grid is a refusal (exit 3).
The warm pass skips a saved record only if its file exists, and the key in the
file name holds the version of its record kind, so a changed panel re-warms itself.

## The run export

A production run ends as one folder, `Data_Export/<name>_#<stamp>/`
(`scripts/run_export.py`; `<name>` is `impact_long_shedders`, `_amx` for argmax):

```
calibration/   calibration_partN.tar.xz: the cal_1 and cal_2 groups, the auto calibration experiment
experiment/    experiment_partN.tar.xz: the production groups, the sanity grid
figures/       the studio pack (above) and records/: setup_data/ (settings, code_version.json,
               the calibration table), Fit_results/, the pipeline logs, fit and sanity plots
MANIFEST.txt   what each folder holds, every archive's size, member count and sha256, the restore command
```

An experiment directory's `02_Simulations`, `03_Repeats` and `04_Output`
entries go to the folder of their group (`calib_long__*`, `calib_std__*` to
calibration, `exp__*` to experiment); everything else in it (`01_Settings`,
`setup_data`, `Fit_results`, `05_Plots`, `experiment_state.json`, `slurm/`)
is copied into both, so either restores on its own into a usable experiment.

Stage 1's pack job writes calibration/ and experiment/ (`run_export.py pack`),
stage 2's pack job figures/, and the finalize job (`finalize_#<stamp>`, after
the check job, `scripts/launchers/stage2_check.sh`) the records and
MANIFEST.txt. It then deletes the run's experiment directories
(`run_export_dirs`) and its figure store `Data/figures/<name>_<stamp>/`, by
their computed paths, only if the run summary and the stage 2 summary are
PASS and every archive verified: the pack's full decompression and member
count, every checksum again, and the source counted again. `Data/logs/` stays;
patient files and `fig1/` are never deleted. Anything else keeps Data/, and
`===== export summary #<stamp>` in the pipeline log says why. `--keep-data` on
the launcher keeps it anyway.

```bash
bash scripts/restore_run.sh Data_Export/impact_long_shedders_#S              # all
bash scripts/restore_run.sh Data_Export/impact_long_shedders_#S experiment   # or calibration, figures
bash scripts/repack_run.sh --stamp S [--delete-data] [--no-warm]              # a run packed before v2.6.33
bash figures_data_processing/slurm_refresh_runs.sh --stamp S                  # runs/ exported before v2.6.42
```

`slurm_refresh_runs.sh` re-exports only `runs/` from the raw output in Data/,
into the store the repack packs (`Data/figures/<name>_<stamp>/exploration/runs`),
so a run exported before v2.6.42 gains `sib_rank`, the clustering's sibling
order, and one exported before v2.6.46 gains `egain`/`eloss`, each lineage's
edge mutations, from which clades.py takes the clustering's defining mutations
(`export_clade_explorer.py`), and one exported before v2.6.54 gains
`in_daily`, which lineages have a row in the daily record, from which
clades.py drops the clades the clade build drops (without it, at m_T = 0,
run_clades keeps them and only flags `never_sampled`). Run it before `repack_run.sh`, while Data/
still holds the run; it refuses when the raw output is gone (restore it with
`restore_run.sh ... experiment` first). On a login node it only submits itself,
sized as stage 2's runs job; the job swaps the new `runs/` in only if every
seed exported.

Both submit themselves as Slurm jobs on a login node (`--here` runs them in
the shell). restore checks every checksum and refuses to overwrite anything in
Data/ (a shared file already there and identical is left alone). repack packs
from Data/, runs `pack_cache.sh --here` (its warm pass computes what failed
warm shards left; a partial grid is refused), and with `--delete-data` deletes
the run's Data/ if the export verified and the run summary is PASS. It never
touches an export in the old layout.

## Checks

```bash
python -I tests/check_clustering_module.py      # 31  the clade rules against what they replaced
python -I tests/check_manipulation.py           # 28  equal R, equal susceptibility
python -I tests/panel_denominators.py           #     what each panel's denominator is
python -I tests/rise_window_effect.py           #     is the rise the trajectory or the window?
node    tests/artifacts/check_sentinel.js       # 11  "not measurable" survives packing
python -I tests/check_transmissions.py          # 18  the transmission table, against a separate script
python -I figures_data_processing/check_explore.py         #     /api/explore IS run_daily, explore_panel IS n=3b, at Figure 5's rules
```

The checks that drive the pages (`check_app.js`, `check_episodes.js`,
`test_sa_tabs.js`, the studio API checks) moved with them to the suite.

## What the numbers are checked against

Nothing here is trusted because it looks plausible:

- the transmission table is assembled twice per run, from each individual's
  `parent` and from each individual's `new_infections`, and the two must agree
  on every cell and every day
- host counts match `tests/_prevalence_window.csv`, written by a different
  script on a different code path, on all 250 runs
- episodes per clade at the operating point come to 1.51-1.96, against the
  1.78-2.17 `tests/artifacts/rise_lab.html` measured independently
- the browser's emergence rise times match `compute.py`'s clade by clade,
  within 0.010 d (`check_episodes.js`, now in the suite)
- the clade rules in `simplicity/clustering.py` produce one partition from two
  different walks, on real runs (`check_clustering_module.py`)
- clades per run come to 10.1-20.6, against the 10-21 recorded in BACKLOG
- control carries zero burden in every composition class that requires a
  long-born defining mutation, and zero transmission events involving a long
  shedder
- composition classes sum to 100% of each run, because the founding clade is
  kept as the `wt` class rather than dropped
