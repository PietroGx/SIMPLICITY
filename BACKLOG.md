# SIMPLICITY — Backlog

Work not yet done, nothing else. Findings, measurements and decisions already
taken do not belong here: `CHANGELOG` records what shipped, and the numbers
behind a choice live in the code that implements it.

Every item names the file and the fix. **Recalibration required** means doing
it invalidates output produced before it.

------------------------------------------------------------------------

## Blockers (before next production rerun)

- [ ] (2026-12-17, v2.7.24) **The m_T tab's reference moves when m_T = 0 is
  not built.** `panels._across_size_of` takes `ref_m`, the denominator of
  `kept_pct` in the "what is left" table, as the first m_T value with a build:
  0 until now, 0.001 on a store without the m_T = 0 builds (every store
  precomputed from v2.7.24, and #20261211-1730 once
  `compress_store.py --drop-off-grid` has run). The across answer's `values`
  lose 0.0 the same way. Decide whether the table should say so, or whether
  the across_rows records at m_T = 0 should be kept (they are small) and read
  without their builds.
- [ ] (2026-12-17, v2.7.24) **Saved records made at m_T = 0 without a clade
  build among their inputs stay on disk** after `--drop-off-grid` and
  `layout.py prune`: daily, anchors, explore_panel and the outbreak records
  over them. `layout._stale` only knows a record by its kind's version and its
  clade_build input; deleting these needs each kind's `parts` read for m_T.

- [x] (2026-12-16, v2.7.21) **k_d came from a search that did not converge.**
  `get_k_d_from_diagnosis_rate` returned k_d off by +3.4% (tau_3 48.23) and
  -2.7% (tau_3 350.23) and outside its own tolerance; now a root finder
  (`K_D_RULE = "brentq-v1"`). **Recalibration required**: every run so far is
  `linear-search-v0`; the final rerun redoes calibration and experiment.
  - [x] (v2.7.22) each run writes `k_d.json` to its output folder, and the
    figure store's `experiment.json` carries `k_d_rule`.
- [ ] **UNCONFIRMED: cal_2's global clock is mostly not NSR x t (Test_R_switch
  #20261208-1819).** Mean OSR 0.000597 at NSR 4.8e-6 (about 125x NSR), power
  exponent 0.40, target 0.0013 crossed at NSR 1.22e-4, where NSR alone would
  give about a tenth of it. Diagnostic: tests/global_clock_floor.py (Curta:
  tests/global_clock_floor.sh, CHANGELOG 2.7.1). The smoke run (300 people,
  365 d) shows OSR 0 at NSR 0, mutation events equal to NSR x L x slot-years,
  and OSR about NSR when fitness is held constant: the hypothesis is
  between-host selection in `fitness_from_distance`
  (simplicity/phenotype/update.py:37), not a sampling artefact. If the full
  run confirms it, the owner decides whether that selection strength is
  intended. Either way `NSR` (fitted on a selected global clock) and
  `NSR_long` (fitted on the intra-host clock, where slots are not selected)
  are not the same kind of rate, so their ratio is not a mutation-rate ratio.
  Recalibration required only if the model changes.
  - [ ] Run tests/global_clock_floor.sh on Curta; read
    Data/test_global_clock_floor_report_1/test_global_clock_floor_summary.csv.

- [x] (2026-12-08: runs/ re-exported by the v2.6.51 re-precompute, then repacked) **runs/ of #20261204-2136 (N3000) and BIG predate `sib_rank` and
  `total_tx` (v2.6.42).** Without them the studio's clade names can swap
  same-day siblings against the clade build, and the m_T floor's total is
  sum(hosts), not the build's. Before scripts/repack_run.sh, while Data/
  still holds each run: `bash figures_data_processing/slurm_refresh_runs.sh
  --stamp <stamp>`. No recalibration required.
- [ ] **Every built fig1/ is "stale: code" (v2.6.42, panel A daily).** Rebuild
  where the patient files are: `python -I figures_data_processing/fig1.py build
  --stamp S --store Data/figures/<name>_<stamp>` (or open Figure 1 in the
  studio). No recalibration required.
- [x] (2026-12-08: N3000 and BIG, 168/168 builds each, explore/panel/warm COMPLETED, repacked with --delete-data, export PASS) **Re-precompute every clade build: one definition of defining mutations
  (v2.6.44).** clustering.py changed, so compute.code_hash orphans every build.
  Rerun figures_data_processing/run_precompute.sh on the HPC for N3000 and BIG
  (Test_R_switch does it itself). No recalibration required.
  - [x] The first attempt (2026-12-08) lost every explore task to the tx/runs
    race and 9 of 64 warm shards to OUT_OF_MEMORY (both fixed in v2.6.51). Pull
    v2.6.51 on the HPC and rerun run_precompute.sh for those runs; finished
    builds are skipped.
  - [x] (done by the supervisor with the owner's approval, 2026-12-05) GLOSSARY.md "defining mutations" / "`n_defining`": now the root's
    mutations minus the parent root's, each at its last gain; `n_defining` is
    no longer "events", it equals the root's divergence from the parent root
    (>= k for non-founding clades). Needs the owner's approval to edit.

- [x] **cal_2 OOMed at N=10000 and the stage walked on (Test_R_switch
  #20261205-0731).** Resolved v2.6.32. slurm.mem_cal2 is 4G in
  Test_R_switch.json and impact_long_shedders_BIG_N10000_T1825.json; a group
  whose every simulation failed raises in simplicity/runners/slurm.py; a
  range-finder group with no data raises in
  scripts/experiments_pipeline/nsr_range_finder.py instead of sweeping the
  settings range; a resume may change slurm.mem, mem_cal2 and qos. No
  recalibration required.
  - [x] scripts/launchers/run_pipeline_and_grid.sh printed "(cal_2 profiles at
    301 MB)"; now "floor ~1.05 GB at N=10000; slurm.mem_cal2" (v2.6.33).

- [x] **The intra-host clock was biased, and cal_1 calibrated `NSR_long`
  against it. Recalibration required.** Resolved v2.6.18.
  `evolutionary_rate.extract_ih_regression_data` put one point per lineage at
  its `ih_birth`, which made a floor that does not depend on `NSR_long`.
  Then, read on fixed days, one point per distinct lineage still overweighted
  one-slot mutants. It now reads each long shedder every 10 days, one point
  per slot, from the new `copies` history (CHANGELOG 2.6.18 has the table).
  Every cal_1 calibration before v2.6.18 is invalid. On #2 the calibrated
  `NSR_long` was 6.5e-4 (SOT), 1.1e-3 (HIV_low+HIV_high) and 1.7e-3
  (edge_case) against a 2.05e-3 target. If the slot-weighted OSR tracks
  `NSR_long` near the target, as it does at 3.6e-4 and 9e-3, those values are
  about 3x, 2x and 1.2x too low (a reading, not a refit). Figure 1 panel F's
  model series changes. An output made before v2.6.18 has no `copies`, falls
  back to distinct lineages (still biased, and it prints so), and must be
  rerun, not re-read.
  - [ ] Rerun cal_1, then the experiment and its studio data, on v2.6.18.
  - [ ] individuals_data.csv grows ~32-38% per seed in 100%-long-shedder runs
    (CHANGELOG 2.6.18). Check the cluster's disk budget for cal_1 before
    launching.

- [ ] **First cluster run of the orchestrator job (v2.6.25).** Check on
  Curta with Test_R_switch `--seeds 2`:
  - [ ] sbatch accepts both jobs (`--qos`, `--open-mode=append`,
    `--kill-on-invalid-dep=yes`, `--chdir`), and arrays submitted from inside
    the job get `--qos` and run.
  - [ ] the conda python resolves inside the job (`--export=ALL` carries PATH).
  - [ ] progress reaches `impact_long_shedders_orchestrator_#S.out` line by line.
  - [ ] the cal fits use 4 workers with one BLAS thread each, no fork failure,
    peak memory under 8G (`sacct -j <job> -o MaxRSS`).
  - [ ] `scancel <orchestrator>` cancels its arrays (KillWait long enough for
    the trap) and the prepare job is dropped.
  - [ ] a resume with `--stamp S` after a scancel mid-cal_1: completed
    repeats kept, the loops' decisions unchanged, no refusal.
  - [ ] a resumed phase's array has only the unfinished positions (v2.6.30:
    `[resume] ... running N` == the array size in squeue), nothing left
    JobHeldUser after the phase.
  - [ ] the prepare job runs run_precompute.sh's checks inside 8G / 4 h.

- [ ] **First smoke test on Curta (v2.6.26).** `--smoke` with Test_R_switch:
  - [ ] wall time end to end (target 10-15 min) and per-simulation time at
    1000 hosts / 365 days (the local measurement was at 300 hosts).
  - [ ] the R switch fires before day 365 in the experiment scenarios and
    long shedders appear after it (individuals_data.csv).
  - [ ] range-finder loop 1 with 5 points x 2 seeds yields a usable window
    or falls back to the settings range with a warning, without failing.
  - [ ] run_precompute.sh's checks (check_clustering_module.py, the seed
    gate) accept a 2-seed experiment; the grid, warm and pack finish.
  - [ ] both summaries appear at the end of the pipeline log; sacct lists
    array tasks with -X on Curta.
  - [ ] stage-2 jobs and logs still lack `test` under --smoke: the
    `fig2_*`/`fig1_model` jobs and `Data/logs/precompute/*`
    (figures_data_processing/). The stage-1 pack job is `test_smoke_pack_#S`
    with its log `Data/logs/packaging/test_smoke_impact_long_shedders_pack_#S_<id>.out`
    since v2.6.33.
- [x] **A phase's release found its array by job name and died when another
  array of that name was queued.** Resolved v2.6.31: released by the id
  `sbatch --parsable` returned (CHANGELOG 2.6.31). Killed Test_R_switch
  #20261204-2135 at cal_2.
  - [ ] On Curta, run `python tests/check_slurm_interface.py` once: the
    `--parsable` reply parses, `squeue --jobs=<id> --noheader` lists the held
    array, and after `scancel <id>` it replies empty or "Invalid job id"
    (either raises; a cancelled array still listed would be retried every
    pass instead).
- [ ] **The run export on Curta (v2.6.33).** Smoke first, then production:
  - [ ] `--smoke`: `test_smoke_finalize_#S` runs after the check job, the
    pipeline log ends with `===== export summary #S: PASS =====`, "Data/
    deleted", "smoke restore of calibration/: identical".
  - [ ] nothing in stage 2 writes into the run's experiment directories after
    stage 1's pack: the finalize job counts the source again and keeps Data/
    on any difference ("the source has N entries now").
  - [ ] the finalize job's 6 h / 8G suffice at BIG's size (sha256 of every
    archive, a full gzip read of the studio pack).
  - [ ] repack N3000 (#20261204-2136): `bash scripts/repack_run.sh --stamp
    20261204-2136`, check MANIFEST.txt, then again with `--delete-data`; then
    BIG. Delete the old-layout copies by hand afterwards.
- [x] **`panels.episode_view` at m_F = 0 bootstraps every emergence episode
  of a build pooled** (figures_data_processing/panels.py:801-812, `_boot`
  :282): an NBOOT x n matrix, 2000 x n draws, the likely cause of N3000's
  warm OOM (CHANGELOG 2.6.33; not measured on N3000's builds). The warm-up no
  longer runs it, but the studio's Episodes tab still does, on a 7.6 GB box.
  It also pools clades as independent draws, which panel 3 stopped doing
  (panels.py:663-668). Bootstrap per-simulation means, or in chunks; changes
  that tab's intervals. Owner's decision.
  Resolved v2.6.45: no bootstrap, means over simulations only (owner's
  decision; CHANGELOG 2.6.45).
- [ ] **First production run with the stage 2 check (v2.6.30).**
  `check_#S` runs after every stage-2 job and appends
  `===== stage 2 summary #S: PASS|FAIL =====` to the pipeline log.

## Bugs

- [x] **`scripts/archive_paper_runs.sh` ships the patient data.** Resolved
  v2.6.10: it drops `patient_global_clock.csv`, every `fig1/`, `Figure_1_*` and
  `figures/storyline/` from its staging, and `package_simplicity_data.sh` refuses
  any selection holding one. Was: Line 79 copies
  all of `Data/RealWorldData` into its archive, which on a machine that holds
  `patient_global_clock.csv` (non-public, gitignored) would put it in a file
  meant to be shared. Line 78 collects all of `Data/figures`, which includes
  each experiment's `fig1/` (values derived from that file). Exclude the
  gitignored `patient_global_clock.csv` and every `fig1/`, or collect only
  tracked inputs. The script also still uses the pre-stamp bound/unbound
  numbering.

------------------------------------------------------------------------

## To do

- [ ] **`scenario_clades` off the operating point is not warmed** (audit,
  v2.7.31): the Clustering tab's whole-scenario request (`/api/scenario_clades`,
  built from `run_clades` records) is warmed only at k 7, m_T 0.01
  (`warm_explore.py`, the `op` flag of its jobs); a first request at another
  m_T took about 112 s on a production store. Warming every (k, m_T) of the
  build grid: 17 more pairs x 5 scenarios x 50 simulations = 4,250 `run_clades`
  jobs, about 17 x 5 x 112 s = 2.6 core-hours at that measured point, on the
  `slurm_explore.sh` shards that already pool every pair at `--pairs all`. Store
  size: about 17 times today's `run_clades` records at (7, 0.01) (on the fixture
  61 kB for 10 simulations, a fifth of its runs/; a production store not
  measured; lower m_T keeps more clades, so larger records). Not added: owner's call.
  Also not warmed: S7/S8's m_T walk at m_T 0, which `tab_sa.js` asks when
  `/api/index`'s `mt_values` lists 0 (stores with builds at 0, made before
  v2.7.24); `grid_pairs` holds `compute.MT_GRID` only.

- [ ] **run_clades at m_T = 0 on stores exported before v2.6.54** (#20261204-2136,
  #20261204-2137, #20261208-1819): their runs/ records have no `in_daily`, so
  `clades.run_clades` keeps every clade and only flags `never_sampled`, a
  superset of what the clade build drops (store 2136, k=7, m_T=0, 30 runs: 4168
  flagged, 351 dropped by the build). Exports from v2.6.54 carry `in_daily` and
  drop exactly the build's clades. Accepted as is, no re-export: m_T = 0 is not
  used. If it ever is, `bash figures_data_processing/slurm_refresh_runs.sh
  --stamp S` while Data/ still holds the run. No recalibration required.
  v2.6.54 also re-keys `run_clades` and `clade_counts` memos (clades.own_hash
  0174c1acd211 -> 6134962b8b5c): those already warmed are recomputed on first
  request (~0.06 s a run on N3000), or by the warm in the item below.

- [ ] **Warm the v2.6.53 answers into stores warmed before it** (N3000
  #20261204-2136, BIG #20261204-2137): until a v2.6.53 warm runs on a store,
  its `run_clades` and default `outbreaks` answers are computed and saved on
  first request. One `PANEL_ONLY=1 --array=0-0` task of
  figures_data_processing/slurm_explore.sh does both (it reads every run back,
  run_clades included, then the panels); it needs the store's runs/ and tx/,
  no clade build.

- [ ] **The launcher's console on the cluster** (v2.6.23): the first run under
  `scripts/launchers/run_pipeline_and_grid.sh F` is the first time the progress
  lines meet real Slurm output. Check that nothing between the milestones is
  missing from the console that should be there.
  - [x] each array submission shows its job id. Resolved v2.6.31:
    simplicity/runners/slurm.py prints `Submitted batch job <id>` itself from
    the parsed `--parsable` reply, so `run_stage`'s pairing no longer depends
    on what Curta's sbatch prints.

- [ ] **Figure 1's model frames: compare the cluster's export of #2 with the
  local one** (v2.6.17, proposal check step 3), before any simulation output of
  #2 is deleted here. After the cluster's prepare, compare its
  `Data/figures/impact_long_shedders_2/fig1_model/` frames (`fig1_model.read_frame`)
  with a local `python -I figures_data_processing/fig1_model.py export --stamp 2 --store
  <scratch root>`; seed order and library versions may differ between the
  machines. Then build #20261127-1353's fig1/ from its unpacked fig1_model/
  (it has no simulation output here).

- [x] **Clade builds take scenario durations and ratios from the active settings
  file, not the run's.** Resolved v2.6.10: compute.py and export_transmissions.py
  pass the stamp to `scenario_meta`, which reads the run's
  `setup_data/experiment_settings.json` (warns and falls back to the active file
  when the run recorded none). Changes the build hash and the tx stamp: every
  build and the tx table must be redone. Was: `figures_gui/compute.py:446` calls
  `scenario_meta(a.exp_name)` without the stamp, so a build made under another
  settings file labels the run with that file's values; `panels._prev`/`_dur`
  read them. Pass `a.exp_num` at the next intentional rebuild (editing compute.py
  changes the build hash). `figures_gui/export_transmissions.py:179` likewise,
  left alone because it re-stamps the tx table.

- [x] **The studio reads `long_shedders_ratio` as the long-shedder share of
  infections, which is wrong once `long_shedder_onset` > 0.** Resolved in the
  r-switch release (CHANGELOG top section, "Prevalence after onset and total
  prevalence"): the design value is labelled after onset (`prevalence_scope`),
  and the measured total prevalence is served beside it (`prevalence_total`).
  Open (moved to the suite, v2.6.21): the suite's studio pages must show both (text in that CHANGELOG
  entry), and `tx/` must be re-exported for the onset record (below).
  `figures_data_processing/panels.py:434` (`_prev`) passes the config's ratio through as
  the scenario's prevalence, and the studio labels it against infected hosts.
  With an onset every host infected before it is standard, so the share of
  infections is below the ratio (GLOSSARY.md: prevalence, long-shedder onset).
  Read the share from the simulation's own `individuals_data.csv` `type`
  column, or label it as the design value among hosts not yet infected at the
  onset. Not edited on branch `r-switch-onset`: its `figures_gui/` changes
  (since v2.6.10: the grid by (k, m_T) group, build metadata from the run's
  recorded settings, the suite, prepare.py, `run.py`) leave `_prev` as it was.

- **Rebuild the studio grid at `378a7672e3e2`, the transmission table at
  `7c53170704c8`** (v2.6.22 moved them from `c5502e4250cf`/`154631523dfd`: the
  folder rename, and the hashed files no longer name their folder; the
  r-switch release had moved the tx stamp from `260c776c895a`: tx/index.json's
  meta records each scenario's onset). v2.6.16 moved both (compute.py and export_transmissions.py
  put their checkout first on sys.path and read `codehash.ALIASES`; compute.py
  says "simulations" for "runs"; export_transmissions.py writes `n_starting_infected` for `n_seeded`), as
  v2.6.10 had (compute.py: one task per (k, m_T) group, `--pairs`; meta from
  the run's recorded settings; byte-identical builds otherwise), so the
  builds, `tx/` and every memo warmed from them are redone by the same command
  below. The array is now 21 tasks; its
  `--time` (3 h) is unmeasured at N=10000: `run_precompute.sh --calibrate`
  first. Earlier: v2.5.16 (censored episodes),
  v2.5.20 (the move to `figures_gui/`), v2.5.24 (`mt_seeded_fix`: the starting
  infected are not transmissions), v2.5.25 (`prom_peak_fix`: the
  prominence bar is a fraction of each peak's own height) and v2.6.1 (the
  unused `keep_clades_by_transmission` deleted from `clustering.py`) all
  change the build hash, so no build on disk is readable. On the HPC:
  `python -I figures_data_processing/prepare.py --stamp 2 --slurm --pack`, which also
  re-exports `runs/` (v2.5.27: its host counts no longer include the 90
  starting infected, so the browser's clades match the build's). Then run
  `figures_data_processing/check_explore.py`, then the suite's studio checks
  (`check_app.js`, `check_episodes.js`; the studio moved to SIMPLICITY-suite
  `tools/studio` in v2.6.21, and `test_censored_episodes.py` was removed with
  its `web/episodes.js`). **Recalibration required** for every
  figure-2 number taken from a build before v2.5.25. Figure 1 rebuilds itself
  locally when its tab is opened (v2.5.27).

- **Auto calibration (v2.6.19): first HPC run, and one gap.** Run one
  pipeline with `auto_calibration.enabled` and compare each group's recap
  (`<run>_auto_calibration_#<stamp>/05_Plots/*_recap.txt`) with test
  #20261204-0017, remembering that test measured the pre-v2.6.18 intra-host
  clock: its stage-1 crossings are expected to move (Recalibration required). Gap: a `--skip-cal1` relaunch after cal_2's loops already ran is
  refused by `write_experiment_settings` (group `loop1__calib_std__standard_only`
  exists), as cal_2's own group would be.

- **`check_completed_simulations` counts a seed valid whose end time is
  unknown.** `check_seeded_simulation_output` tests `os.path.isfile` only, so a
  seed with a zero-byte `final_time.csv` is reported under `Valid simulations:
  N/N` while the same run separately lists it as a skip. The count and the skip
  line disagree about the same seed.

- [x] **Packing an experiment destroys its Slurm logs.** Resolved v2.6.10:
  `slurm/` is archived with the rest and deleted from the source only after
  its archive verifies. Was:
  `scripts/package_simplicity_data.sh:115` runs `rm -rf "$folder/slurm"` on the
  caller's real directories unless `SIMPLICITY_KEEP_SLURM_LOGS=1`. Documented in
  the file's header and presumably intended, but it means the export step is
  destructive to its input, and it is why the packer must never be exercised
  against `Data/` directly.


- **Recalibrate figures 2, 3 and 4 under rule B.** Every per-clade metric is
  computed on the merged frequency frame, so every panel number moves. Rule B
  folds a refused lineage into its surviving ancestor where the old path
  dropped it, which is why the clade counts barely change and the coverage
  does.

- **Label the composition shares as shares of NON-founding clades when the
  figures are regenerated.** `tests/export_fig2_builder.py:208` (deleted in
  v2.5.20; find where the studio applies the same exclusion) keeps only
  clades with a parent and `n_defining > 0`, which excludes exactly the
  founding clade. The exclusion is intended, the labelling was not: the
  figures reported 2026-10-31 (edge_case 33.7 / 17.7 / 26.9 / 21.7) are
  non-founding shares presented as totals. Re-measured under rule B
  2026-11-18, the excluded burden is 0.0-23.0% of a run depending on the seed,
  not the 21-42% measured under the old partition.

------------------------------------------------------------------------

## Technical debt

- **Env variables are set in `dir_manager`.** Set them elsewhere, or rename
  `dir_manager`.

- **A tree node stores only the first of its intra-host lineages.**
  `simplicity/tree/tree_builder.py:47` takes `row.IH_lineages[0]`, which is what
  makes tree lineage colouring well defined. If several
  are stored, a colouring strategy has to be decided.
