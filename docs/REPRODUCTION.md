# Reproduction

This page covers the environments, the five levels at which the results can be reproduced, and
the command that rebuilds each saved result CSV. The commands for each experiment are in
[CORAL.md](CORAL.md), [PROBING.md](PROBING.md) and [MUSIC.md](MUSIC.md). Data preparation is
in [DATA.md](DATA.md).

## Environments

**Reproducing results from the saved outputs** (any OS, CPU, Python 3.13):

```bash
python3.13 -m venv .venv && source .venv/bin/activate
python -m pip install -r requirements-figures.txt   # numpy 2.3.5, pandas 2.3.3, matplotlib 3.10.6, scipy 1.17.1
```

**Data preparation, analysis and tests** (Linux, [pixi](https://pixi.sh), Python 3.12):

```bash
pixi install --frozen
pixi run python -m pytest -q
```

**GPU environments for training and inference** (Linux, NVIDIA GPU, conda, Slurm). The model
stacks need different PyTorch and CUDA versions, so each has its own environment:

| Environment | Specification | Used for |
|---|---|---|
| `coral` | [`envs/coral.yml`](../envs/coral.yml) | released CORAL; frozen DNABERT-2 and RiNALMo-mega heads |
| `coral-rna-fm` | [`envs/coral-rna-fm.yml`](../envs/coral-rna-fm.yml) | frozen RNA-FM head, context experiments, HydraRNA head training |
| `coral-hydra-rna` | [`envs/coral-hydra-rna.yml`](../envs/coral-hydra-rna.yml), `sbatch scripts/slurm/install_hydra_rna_env.sbatch` | HydraRNA embeddings |
| `music` | [`envs/music.yml`](../envs/music.yml) (Python 3.11, torch 2.1.0 + CUDA 11.8, flash-attn 2.3.2) | MuSIC |
| pixi `gpu` | `pixi install -e gpu` (PyTorch, CUDA 12) | probe embeddings, ProtT5 |

```bash
conda env create -f envs/coral.yml
conda env create -f envs/coral-rna-fm.yml
conda env create -p "$RNA_BENCHMARK_ROOT/envs/music" -f envs/music.yml
```

**Paths.** All locations are set in [`conf/paths/default.yaml`](../conf/paths/default.yaml) and
can be overridden by environment variables:

```bash
export RNA_BENCHMARK_ROOT=/path/to/rna_benchmark     # prepared data, weights, outputs (default ~/rna_benchmark)
export RNA_BENCHMARK_EXTERNAL=/path/to/reference     # genome, annotation, eCLIP GFFs
export RNA_BENCHMARK_SCRATCH=/path/to/scratch        # large temporary caches (MuSIC)
```

**Slurm.** The scripts under `scripts/slurm/` and the CORAL overlay jobs contain account- and
partition-specific `#SBATCH` lines. Adapt them to your cluster.

## Reproduction levels

The results can be reproduced at five levels. Each level needs more than the one before:

| Level | Reproduces | Requires | Available to |
|---|---|---|---|
| 1. Summaries and figures | derived CSVs, statistics and figures from the input CSVs in `figures/` | this repository, CPU, < 1 min | anyone |
| 2. Input CSVs from saved model outputs | `figures/` input CSVs from saved predictions, scores and logs | lab results tree (the CORAL predictions alone are ~160 GB) | lab members |
| 3. Inference | predictions from the released checkpoints | prepared data (lab), weights, GPU | all weights public; prepared data from the lab |
| 4. Training | the CORAL heads, probes and MuSIC models | prepared data (lab), GPU cluster | lab members |
| 5. Dataset | the eCLIP site tables | processed eCLIP GFFs and rbpkit (lab); the rbpkit commit was not recorded | lab members |

### Level 1: summaries, statistics and figures

```bash
python analysis/reproduce.py
```

Using only the files in this repository, this command:

1. Checks the input CSVs against [`conf/figures.sha256`](../conf/figures.sha256) and fails if
   one is missing or altered.
2. Recomputes the summaries and consistency checks: matched populations, selected epochs, panel
   sizes, the released checkpoint's fold-2161 metrics from its predictions, and per-RBP means
   against the saved headline values.
3. Recomputes the statistics: paired differences with 95% t- and bootstrap intervals, effect
   sizes, Wilcoxon and sign tests with Holm correction, and Spearman associations
   (`figures/06_statistics_*.csv`).
4. Draws all figures (`figures/*.pdf`, `*.png`).

It needs no GPU, model weights or network access, and never trains, scores or embeds.

### Level 2: input CSVs from saved outputs

Each input CSV is written by one command from the saved outputs of its experiment:

| Input CSV | Command | Reads |
|---|---|---|
| `01_validation_{history,predictions,released}.csv`, `03_transfer_supplement.csv` | `python scripts/export_coral_results.py` | head training `metrics.csv`, fold-2161 predictions, eCLIP classification metrics |
| `03_transfer_units.csv` | `python analysis/rescore.py "$SEQUENCES_DIR" "$CORAL_STATE_ROOT/results" <out>` (writes `units.csv`) | eight CORAL prediction trees, prepared L1001 test sites |
| `02_probing_per_rbp.csv` | `python scripts/probing/report.py --root "$RNA_BENCHMARK_ROOT/linear_probing" --out figures/02_probing_per_rbp.csv` | probe `predictions.parquet` |
| `04_context_{units,absolute,contrasts}.csv` | `python scripts/export_context_results.py` | context comparison tables |
| `05_music_{per_rbp,headline,calibration,training}.csv` | `python scripts/music/export_results.py` | MuSIC `heldout_scores*.json`, `history.json` |
| `05_music_regions.csv` | `python scripts/music/align_predictions.py`, then the same `export_results.py` run (it writes both) | saved per-window scores, the RNA caches and the prepared site tables |
| `05_music_metrics_{per_rbp,summary}.csv` | `python analysis/music_metrics.py` (defaults to `$RNA_BENCHMARK_ROOT/predictions/music`) | the three `heldout_predictions.npz` score files |

`align_predictions.py` recovers which held-out window each saved MuSIC prediction belongs to.
Scoring stored the predictions by position only, so the mapping is replayed from the scoring
data loader and checked three ways before anything is written. The regional result therefore
rests on a reconstructed mapping, unlike every other result here, which is recorded directly.

After changing an input CSV, update `conf/figures.sha256` by running `sha256sum` on the input
CSVs inside `figures/`.

### Levels 3 to 5

| Level | Where |
|---|---|
| 3. Inference | [CORAL.md](CORAL.md) (released model, published heads, context), [PROBING.md](PROBING.md) (embedding), [MUSIC.md](MUSIC.md#reproduce) (scoring) |
| 4. Training | [CORAL.md](CORAL.md#2-retraining-with-frozen-rna-encoders), [PROBING.md](PROBING.md#commands), [MUSIC.md](MUSIC.md#reproduce) |
| 5. Dataset | [DATA.md](DATA.md) |

## Computational cost

From the job logs:

| Job | Cost |
|---|---|
| CORAL head training, 10 epochs | 2.2 GPU-h (DNABERT-2), 5.5 (RNA-FM), 18.6 (RiNALMo-mega), 1.8 (HydraRNA, H100) |
| RNA-FM / HydraRNA context runs | 10.5 / 12.0 GPU-h |
| Linear probes | 12.4 GPU-h embedding + 7.4 CPU-h fitting |
| MuSIC training | ≈11.7 h (gpool-5k), 2.6 h (centre-5k), 9.6 h (centre-20k) on one GPU |
| MuSIC held-out scoring | ≈9 min per model (RTX 4090) |
