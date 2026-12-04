# SIMPLICITY 2.0+

**Stochastic sIMulation of Viral sPreading and evoLutIon aCcountIng for wiThin-host dYnamics**

SIMPLICITY is a multi-layer, agent-based stochastic framework designed to bridge the gap between intra-host viral replication and population-level transmission. Version 2.2.4 introduces mixed populations (standard and long shedder individuals), allowing for modeling of chronic infections and their impact on viral evolution.

[![Documentation Status](https://readthedocs.org/projects/simplicity/badge/?version=latest)](https://simplicity.readthedocs.io/en/latest/)
[![License](https://img.shields.io/github/license/PietroGx/SIMPLICITY)](LICENSE)
[![Python Version](https://img.shields.io/badge/python-3.12+-blue.svg)](https://www.python.org/)

---

## 🚀 New in Version 2.2.4: Heterogeneous Evolution

The 2.2.x release transitions the model from acute-only dynamics to a generalized framework for population heterogeneity.

* **Host-Specific Dynamics ($g \in \{stan, long\}$):** Model "Standard" and "Long-Shedder" host populations with distinct infectiousness windows and mutation rates.
* **Automated Calibration:** A pipeline to target empirical Observed Substitution Rates ($OSR$) across mixed populations by solving for the required $NSR_{base}$.

---

## 📖 Documentation

[https://simplicity.readthedocs.io](https://simplicity.readthedocs.io)

---

## Getting Started

### Installation

> 🐍 Requires **Python 3.11 or later**

Clone the repository and install dependencies:

```bash
git clone https://github.com/PietroGx/SIMPLICITY.git
cd SIMPLICITY
pip install -r docs/requirements.txt
```
or use the `simplicity.yml` file to create the conda environment:

```
conda env create -f environment.yml -n simplicity
```
Then install the package (-e for editable install)
```
pip install -e .
```
Test the installation:
```
python tests/test_local_runme.py 
```
---

## SIMPLICITY Usage and Output

### Usage

Before running a simulation, it's important to understand the following terminology:

| Term               | Definition                                                                         |
|--------------------|------------------------------------------------------------------------------------|
| **Experiment** | A set of parameter points, each repeated over several seeds, to investigate a specific question. |
| **Simulation** | One seed of one parameter point (in the long-shedder experiment, of one scenario), written to its own `seed_NNNN/` directory. |
| **Seed** | The random seed of one simulation; a parameter point is repeated with `n_seeds` different seeds. |

To execute an experiment, use the `runme.py` script with the following parameters:

- `experiment_name`: **str**, name of the experiment
- `experiment_settings`: **function**, specifies or loads experiment settings
- `simplicity_runner`: **module**, runner for the experiment
  
You can run an example via:
```bash
python scripts/experiments_pipeline/00_example_experiment_runme.py
```

### The Calibration Pipeline
To initialize a simulation that matches specific empirical data (e.g., $OSR_{target} = 0.0008$ and multiplier $M=2$), use the calibration utility:

```bash
python scripts/tuning/fit_OSR_mixed_pop.py --target-osr 0.0008 --M 2 --verify
```

### Production run (HPC)
The settings file is the run. On the login node, in the shell
`bash scripts/launchers/start_simplicity_session.sh` opens (conda env and
`SBATCH_QOS`), from the repo root:

```bash
bash scripts/launchers/run_pipeline_and_grid.sh scripts/experiments_settings/Test_R_switch.json --check-only
bash scripts/launchers/run_pipeline_and_grid.sh scripts/experiments_settings/Test_R_switch.json --smoke    # first: ~10-15 min
bash scripts/launchers/run_pipeline_and_grid.sh scripts/experiments_settings/Test_R_switch.json            # then: check, ask, submit
bash scripts/launchers/run_pipeline_and_grid.sh scripts/experiments_settings/Test_R_switch.json --seeds 2  # a short test
```

The launcher only checks and submits, then exits: nothing computational runs on
the login node. Stage 1 runs in the **orchestrator job** (`orchestrator_#<stamp>`;
CPUs, memory and time from the file's `slurm.orchestrator_cpus`/`_mem`/`_time`,
default 4, 8G, 3-00:00:00), stage 2 (`prepare.py`) in `prepare_#<stamp>`, which
starts only if the orchestrator job succeeds. It prints both job ids and:

```bash
tail -f Data/logs/pipeline/impact_long_shedders_orchestrator_#<stamp>.out   # progress
tail -f Data/logs/pipeline/impact_long_shedders_pipeline_#<stamp>.log       # everything
squeue -u $USER
scancel <orchestrator job>     # stop: cancels its arrays, drops the prepare job
bash scripts/launchers/run_pipeline_and_grid.sh <same file> --stamp <stamp> [same overrides]   # resume
```

Smoke test first: `--smoke` runs the same path on a shrunk copy of the file
(1,000 hosts, 365 days, 2 seeds, one range-finder loop), every name
`test_smoke_*`, figure store `Data/test_smoke_figures`. Its verdict, stage 1's
run summary and stage 2's check, is at the end of the pipeline log:
`sed -n '/===== run summary/,$p' Data/logs/pipeline/test_smoke_impact_long_shedders_pipeline_#<stamp>.log`.
Launch the full run once it says PASS twice.

A resume keeps every completed simulation and re-runs the rest; it is refused
while a job of that stamp is still queued, once the run is sealed, or when the
overrides differ from the first launch's. `--seeds N` sets the calibration,
experiment, range-finder and grid-gate seeds together; `--help` lists the
single-value overrides. The full checks, settings and both sbatch lines are in
the launcher's log.

---

## Model Components

### Intra-host Dynamics 
We employ a 21-state Markov model to track individual infectiousness and detectability. The residency time in each compartment is controlled via $\tau$ parameters.
* **Standard Hosts:** Optimized for acute infection profiles.
* **Long Shedders:** Configurable via `tau_3_long` to model chronic infections.

### Multi-Lineage Evolution ($k_v$)
Unlike simple SIR models, SIMPLICITY simulates **viral compartmentalization**. The $k_v$ parameter controls the rate at which new intra-host dominant lineages emerge. Version 2.2.4 accounts for the "Evolutionary Weight" ($W_g$) generated by these increasing lineages over the course of a long infection.

### Phenotypic model (infection fitness)
Two models are available:
1. **Baseline**: Fitness based on average Hamming distance from wild-type.
2. **Immune waning**: Accounts for immune memory decay and population exposure (antibody pharmacokinetic).

---

## Model Output

Each simulation generates:

| File Name                        | Description |
|----------------------------------|-------------|
| `final_time.csv`                 | Simulation end time |
| `fitness_trajectory.csv`         | Avg. fitness over time |
| `individuals_data.csv`           | Metadata for each individual |
| `lineage_frequency.csv`          | Frequency of viral lineages |
| `phylogenetic_data.csv`          | Information about lineages |
| `sequencing_data_regression.csv` | Data for estimating OSR |
| `sequencing_data.fasta`          | Simulated sequences |
| `simulation_trajectory.csv`      | SIRD compartment data |

---

## Project Structure

```plaintext
SIMPLICITY/
├── figures_data_processing/            # The figures' data code: clade builds, panels, cluster prep and packing
├── scripts/                # Experiments and calibration tools
│   └── archive/            # Legacy code from the original publication
├── simplicity/             # Core framework modules
│   ├── evolution/          # Mutational logic (Poisson-based)
│   ├── phenotype/          # Fitness & Immune escape models
│   ├── runners/            # Local, Multiprocessing, and SLURM support
│   └── tuning/             # OSR/NSR calibration & Diagnosis rate logic
└── tests/                  # standalone HPC diagnostics (not a suite the pipeline uses)
```

---
## 📊 Figures (`figures_data_processing/`)

The paper's figures are drawn by the studio, which lives in the separate
SIMPLICITY-suite project (`tools/studio`, with the experiment settings tool in
`tools/settings`) and imports `figures_data_processing/` from a SIMPLICITY checkout.
`figures_data_processing/` computes what the studio reads: an experiment's simulation
output plus a precomputed cache of clade builds:

```bash
bash figures_data_processing/run_precompute.sh            # on the HPC login node: builds and packs the cache
```

In the studio:

* **Data exploration** tabs set every data rule (clade definition, burn-in,
  outbreak detection) and save/load named sets of them.
* **Figures** tabs only change how each figure looks.
* **Export** writes a figure as PNG, JPEG or PDF at a journal column width
  and resolution.

`figures_data_processing/README.md` has the details.

---

## Contributing

Contributions are welcome! If you’d like to report a bug or propose a feature contact me!

---

## 📄 License

This project is licensed under the GPL3 licence. See the [LICENSE](LICENSE) file for details.

---

## 👥 Authors

- Pietro Gerletti
- Jean-Baptiste Escudié
