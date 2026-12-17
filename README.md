# RNA–RBP binding-site benchmark

This repository holds the code, configurations and saved numerical results for a benchmark of
pretrained RNA language models and RNA–protein interaction models on **local binding-site
prediction**: given an RNA window, an RNA-binding protein (RBP) and a candidate nucleotide,
predict whether that RBP crosslinks at that nucleotide in vivo. The sites come from processed
ENCODE eCLIP data for 98 RBPs in two human cell lines (HepG2 and K562). Each crosslinked
nucleotide is paired with a control from the same gene, transcript region, relative position and
centre nucleotide, and genes are split 80/10/10 into training, validation and test sets, so a
model cannot succeed on gene identity or region composition alone.

Three approaches are implemented, each as a self-contained pipeline with its own configurations,
cluster jobs and result export. **CORAL** (Catalano et al., 2026), a pair-level RNA–protein
interaction model, is applied zero-shot to eCLIP windows and then retrained with alternative
frozen RNA encoders, including experiments that give the encoder more sequence context than the
scored window. **Linear probes** fit one L2 logistic regression per RBP on the frozen embedding
of the target nucleotide from four RNA language models, against a positional one-hot baseline.
**MuSIC** (He et al., 2026), published as one model per RBP, is adapted into a single supervised
model shared across 63 RBPs, with two readouts and a protein-permutation control. A CPU-only
analysis layer turns the saved per-RBP results into the summary tables, statistics and figures.

## Quick start

Regenerating every summary table, statistic and figure from the saved results needs only this
repository, Python 3.11 or later and a CPU (about 10 s, offline after installation):

```bash
git clone https://github.com/MishkaNastia/rna-rbp-benchmark.git
cd rna-rbp-benchmark
python3 -m venv .venv && source .venv/bin/activate
python -m pip install -r requirements-figures.txt
python analysis/reproduce.py      # checks the saved inputs, recomputes statistics, redraws figures/
```

The script fails if a saved input CSV is missing or altered. It rewrites the derived CSVs and
figures in `figures/` in place. In the pixi environment (`pixi run python analysis/reproduce.py`)
they come out byte-identical to the committed files; with the pip pins above, the numbers agree to
floating-point precision (see [Analysis and reproducibility](#analysis-and-reproducibility)) and
only the figure files differ byte-wise.

Everything upstream of the saved results (inference, training, dataset construction) needs GPUs
and, for the eCLIP sites, lab-internal data; see [Reproducibility limitations](#reproducibility-limitations).

## Experiments

| Experiment | Configuration | Entry points | Weights (`download_weights.py --experiment`) | Result CSVs in `figures/` |
|---|---|---|---|---|
| Released CORAL, fold-2161 check | overlay job | `jobs/validate_released.sbatch` | `coral` | `01_validation_{predictions,released}` |
| Released CORAL on eCLIP, 101–1,001-nt windows | overlay jobs | `jobs/predict_released.sbatch`, `jobs/coral_eclip_length_classification_metrics.sbatch`, `analysis/rescore.py` | `eclip` | `03_transfer_{units,supplement}` |
| CORAL heads on frozen DNABERT-2, RNA-FM, RiNALMo-mega, HydraRNA | [`conf/coral_runs/`](conf/coral_runs), [`conf/coral_hydra_rna.yaml`](conf/coral_hydra_rna.yaml) | `jobs/train_frozen.sbatch`, `scripts/slurm/train_coral_hydra_rna.sbatch`; eCLIP: `jobs/predict_frozen.sbatch`, `jobs/score_frozen.sbatch` | `coral` | `01_validation_history`, `03_transfer_*` |
| Context, RNA-FM | [`conf/coral_rna_fm_context.yaml`](conf/coral_rna_fm_context.yaml) | `scripts/slurm/{predict,compare}_coral_rna_fm_context.sbatch` | `context` | `04_context_*` |
| Context, HydraRNA | [`conf/coral_hydra_rna_context.yaml`](conf/coral_hydra_rna_context.yaml) | `scripts/prepare_coral_hydra_rna_context.py`, `scripts/slurm/hydra_rna_context.sbatch`, `scripts/compare_coral_hydra_rna_context.py` | `context` | `04_context_*` |
| Target-nucleotide linear probes and one-hot baseline | [`conf/probing/`](conf/probing) | `scripts/probing/*.py`, `scripts/slurm/probing/*.sbatch` | `probing` (none to fit) | `02_probing_per_rbp` |
| MuSIC, joint 63-RBP model | [`scripts/slurm/music/`](scripts/slurm/music) (`env.sh`, `train.sbatch` variants) | `scripts/music/*.py`, `scripts/slurm/music/*.sbatch` | `music` | `05_music_*` |
| Statistics and figures | [`conf/figures.sha256`](conf/figures.sha256) | `analysis/reproduce.py` | none | all derived CSVs, `06_statistics_*`, every figure |

`jobs/` is the CORAL overlay ([`external/coral_overlay/rna_fm_overlay/jobs/`](external/coral_overlay/rna_fm_overlay/jobs)),
installed into a CORAL clone as described under [CORAL](#coral).

## Repository structure

```text
rna-rbp-benchmark/
├── analysis/            CPU-only analysis of the saved results
│   ├── reproduce.py     entry point: checks, statistics and all figures
│   ├── verify.py        input-CSV checksums and consistency checks
│   ├── tables.py        per-RBP summaries and derived tables
│   ├── statistical_tests.py   paired tests, intervals, effect sizes
│   ├── figures.py       every figure in figures/
│   ├── metrics.py       shared metric helpers (AUROC, bootstrap)
│   ├── rescore.py       matched-site metrics from CORAL prediction trees
│   └── music_metrics.py accuracy and MCC from the saved MuSIC scores
├── figures/             saved result CSVs and the figures drawn from them
├── src/                 library code
│   ├── data/            rbpkit site tables → fixed-length windows
│   ├── verify/          independent re-derivation of every window
│   ├── proteins/        RBP → UniProt sequence resolution
│   ├── coral_pipeline/  CORAL encoders, heads, inference, context experiments
│   ├── probing/         site selection, embedding, probe fitting
│   ├── music/           joint multi-RBP dataset, training loop, checkpointing
│   └── embedding/       ProtT5 protein embeddings
├── scripts/             command-line entry points
│   ├── prepare_*.py     data and protein preparation
│   ├── download_weights.py   checkpoint download and verification
│   ├── export_*.py      run outputs → result CSVs
│   ├── probing/         probe pipeline
│   ├── music/           MuSIC pipeline
│   ├── hydrarna/        HydraRNA environment and state caching
│   └── slurm/           cluster jobs for every GPU step
├── conf/                Hydra configurations, checkpoint manifest, result checksums
├── external/            CORAL overlay and vendored MuSIC code, with upstream licences
├── envs/                conda environments for the GPU model stacks
├── metadata/            resolved RBP protein identifiers
├── docs/                dataset provenance, checkpoint inventory, MuSIC notes
└── tests/               pytest suite
```

## Installation and setup

```bash
git clone https://github.com/MishkaNastia/rna-rbp-benchmark.git
cd rna-rbp-benchmark
```

Three environments are needed, depending on how far into the pipeline you go.

**1. Analysis only** (any OS, CPU, no network, no weights, no private data). Enough to
regenerate every statistic and figure from the saved results:

```bash
python3.13 -m venv .venv && source .venv/bin/activate
python -m pip install -r requirements-figures.txt   # numpy, pandas, matplotlib, scipy
python analysis/reproduce.py
```

**2. Data preparation, analysis and tests** (Linux, [pixi](https://pixi.sh), Python 3.12):

```bash
pixi install --frozen
pixi run python -m pytest -q
```

**3. Training, embedding extraction and inference** (Linux, NVIDIA GPU, Slurm). The model stacks
need incompatible PyTorch and CUDA versions, so each has its own conda environment:

| Environment | Specification | Used for |
|---|---|---|
| `coral` | [`envs/coral.yml`](envs/coral.yml) | released CORAL; frozen DNABERT-2 and RiNALMo-mega heads |
| `coral-rna-fm` | [`envs/coral-rna-fm.yml`](envs/coral-rna-fm.yml) | frozen RNA-FM head, context experiments, HydraRNA head training |
| `coral-hydra-rna` | [`envs/coral-hydra-rna.yml`](envs/coral-hydra-rna.yml), installed by `sbatch scripts/slurm/install_hydra_rna_env.sbatch` | HydraRNA embeddings |
| `music` | [`envs/music.yml`](envs/music.yml) (Python 3.11, torch 2.1.0 + CUDA 11.8, flash-attn 2.3.2) | MuSIC |
| pixi `gpu` | `pixi install -e gpu` (PyTorch, CUDA 12) | probe embeddings, ProtT5 |

```bash
conda env create -f envs/coral.yml
conda env create -f envs/coral-rna-fm.yml
conda env create -p "$RNA_BENCHMARK_ROOT/envs/music" -f envs/music.yml
```

**Paths.** Nothing is hardcoded: every data, checkpoint and output location is resolved from
[`conf/paths/default.yaml`](conf/paths/default.yaml) through three environment variables.

```bash
export RNA_BENCHMARK_ROOT=/path/to/rna_benchmark     # prepared data, weights, outputs (default ~/rna_benchmark)
export RNA_BENCHMARK_EXTERNAL=/path/to/reference     # genome, annotation, eCLIP GFFs
export RNA_BENCHMARK_SCRATCH=/path/to/scratch        # large temporary caches (MuSIC, probe embeddings)
```

**Cluster.** The jobs under `scripts/slurm/` and in the CORAL overlay carry account-, partition-
and GPU-type-specific `#SBATCH` lines from the cluster they ran on. Adapt them before submitting.

## Data acquisition and preprocessing

**Source.** Processed ENCODE eCLIP crosslink data (Van Nostrand et al., 2016, 2020) for 98 RBPs:
63 in HepG2 and 77 in K562, 140 RBP × cell-line experiments. Coordinates are GRCh38.p14 with
GENCODE v44 annotation; protein sequences are canonical human UniProtKB entries. The raw eCLIP
experiments are public on the ENCODE portal, but the processed crosslink files used here were
supplied by the Luisier Lab (University of Bern) and are lab-internal.

**Built by `rbpkit`** (the lab's private dataset builder,
`github.com/AI-for-RNA-Biology/rbpkit`). It maps crosslinks onto strand-oriented gene sequences,
draws matched controls and splits by gene:

- **Positives:** nucleotides with at least one replicate-1 crosslink. `max_pos: 150000` caps
  positives and controls together, so at most 75,000 positives per RBP and cell line were
  targeted; 21,450–65,212 were kept after control matching.
- **Controls:** nucleotides at least 512 nt from any crosslink of the same RBP and cell line in
  either replicate, drawn within (gene, region, relative region position, centre nucleotide)
  groups, giving 1:1 classes by construction. They are assay-derived, not verified non-binding
  sites.
- **Splits:** genes assigned 80/10/10 to train/validation/test with seed 42, per RBP and cell
  line.

Its configuration is archived in [`conf/rbpkit/`](conf/rbpkit) and its output layout is
`$RNA_BENCHMARK_ROOT/clip_processed/eCLIP_<cell_line>/<RBP>/rep1_{train,val,test}.parquet`, which
is the only layout this repository reads.

**Built in this repository.** [`src/data/`](src/data) cuts a window of odd length `L = 2W + 1`
around each candidate nucleotide from the gene sequence, shifting the window at gene ends while
keeping the true site offset, and [`src/verify/`](src/verify) re-derives every window
independently from the genome as a check. [`src/proteins/`](src/proteins) resolves each RBP to
its canonical UniProt sequence (111 of them fit ESM-2's 1,024-residue limit).

```bash
for length in 101 201 401 801 1001; do                      # CORAL window sweep (test split)
  pixi run python scripts/prepare_sequences.py data.split=test data.length="$length"
  pixi run python scripts/verify_sequences.py data.split=test data.length="$length"
done
for split in train val; do                                  # probing and MuSIC (201 nt)
  pixi run python scripts/prepare_sequences.py data.split="$split" data.length=201
done
pixi run python scripts/prepare_proteins.py 'proteins.steps=[validate]' \
  proteins.registry_dir=metadata/rbp_registry
```

Windows are written to `$RNA_BENCHMARK_ROOT/sequences/`.

**Access.** Authorised researchers and course evaluators can request the processed crosslink
files, the `rbpkit` repository and the prepared site tables from the Luisier Lab. Request the
lab's prepared `clip_processed/` rather than rebuilding it: the `rbpkit` commit that produced the
reported datasets was not recorded, so a rebuild is not guaranteed to reproduce the same sites.
[docs/DATA.md](docs/DATA.md) documents the sources and versions, the `rbpkit` configuration and
command, how the build commit was bracketed from timestamps, and the window panel of each
experiment.

## Model checkpoints

Every model is described in one manifest, [`conf/checkpoints.json`](conf/checkpoints.json), with
its source, pinned revision, SHA-256, licence and local destination. No weights are stored in
Git.

- **Pretrained, fetched from upstream:** DNABERT-2-117M, RNA-FM, RiNALMo-mega and HydraRNA (RNA
  encoders), RiNALMo-giga (MuSIC's RNA input), ESM-2 150M and ProtT5-XL-UniRef50 (protein
  towers), plus the released CORAL checkpoint and its pair-level folds from Zenodo.
- **Trained here, published:** four CORAL interaction heads (on frozen DNABERT-2, RNA-FM,
  RiNALMo-mega and HydraRNA) and three MuSIC models, released as assets of
  [`weights-v1`](https://github.com/MishkaNastia/rna-rbp-benchmark/releases/tag/weights-v1)
  (0.80 GB in total, all seven publicly downloadable).
- **Not saved:** the 315 linear probes. Neither the classifiers nor the feature scalers were
  serialised, so they must be refitted (see [Linear probing](#linear-probing)).

One script downloads everything into `$RNA_BENCHMARK_ROOT`, puts each file exactly where the code
expects it, and verifies its checksum:

```bash
python scripts/download_weights.py --list                 # what each experiment needs and what exists
python scripts/download_weights.py --experiment probing   # coral | eclip | context | probing | music
python scripts/download_weights.py --trained-only         # the seven models trained here
python scripts/download_weights.py                        # everything
```

Files already present with the right checksum are skipped; mismatches and unreachable sources are
reported by name and the script exits non-zero. Hugging Face and Google Drive sources need
`pip install huggingface_hub gdown`. Zenodo has been observed to refuse automated downloads
(HTTP 403); if that happens, fetch the two archives by hand and pass `--archives /path/to/folder`.
[docs/CHECKPOINTS.md](docs/CHECKPOINTS.md) lists each checkpoint's architecture, training data,
selection criterion, size, licence and local path, and which checkpoints each experiment needs.

## CORAL

CORAL predicts whether a whole RNA and a protein interact, from DNABERT-2 and ESM-2 joined by
bidirectional cross-attention. The pipeline lives in [`src/coral_pipeline/`](src/coral_pipeline),
with the frozen-encoder and cached-inference workflows added to a clone of upstream CORAL by the
overlay in [`external/coral_overlay/`](external/coral_overlay), so the upstream clone stays
unmodified. Set the overlay up once; all `jobs/*.sbatch` commands below run inside it:

```bash
python scripts/download_weights.py --experiment coral --experiment eclip
export BENCH="$PWD" SEQUENCES_DIR="$RNA_BENCHMARK_ROOT/sequences"
export CORAL_REPO="$RNA_BENCHMARK_ROOT/overlay-work/coral"
export CORAL_STATE_ROOT=/path/to/new/coral_outputs              # keep away from earlier results
native="$RNA_BENCHMARK_ROOT/Models/Coral"
git clone --local "$native" "$CORAL_REPO"
git -C "$CORAL_REPO" checkout 2ad656c8b4cb85697920d9241c2baa43a7a39357
ln -s "$native/data/datasets" "$CORAL_REPO/data/datasets"
ln -s "$native/checkpoints" "$CORAL_REPO/checkpoints"
ln -s "$native/DNABERT-2-117M/pytorch_model.bin" "$CORAL_REPO/DNABERT-2-117M/pytorch_model.bin"
python external/coral_overlay/install_rna_fm_overlay.py --coral-repo "$CORAL_REPO"
cd "$CORAL_REPO"
sbatch --wait jobs/setup_coral_ubelix.sbatch && sbatch --wait jobs/setup_rna_fm_coral_ubelix.sbatch
```

### Original CORAL and benchmark evaluation

The released checkpoint `coral-epoch-9` and the component-wise 60/80 folds come from the
authors' Zenodo records (upstream code pinned at `2ad656c8`). Before using the model on eCLIP
data, it is scored on the 4,196 public fold-2161 validation pairs with the original protein tower
(`01_validation_predictions.csv`). These pairs overlap CORAL's training data, so this is an
implementation check, not a generalisation result. A second pass with cached protein token
states, the path used on eCLIP, agreed to a maximum probability difference of 1.0e-6 with no
changed prediction; that comparison was run with scripts not included here, and only its record
(lab-internal `parity.json`) remains. The job writes `results/validation_2161/direct.csv`;
`scripts/export_coral_results.py` reads the reported copy from
`CORAL/results/public_componentwise_fold2161_final_checkpoint_parity/direct.csv`.

```bash
cd "$CORAL_REPO" && sbatch --wait jobs/validate_released.sbatch
```

### Inference on eCLIP data

CORAL scores whole RNA–protein pairs, so each eCLIP window is paired with its RBP's protein and
the window-level interaction probability is used as the site score. The RNA side is CORAL's
LoRA-adapted DNABERT-2; the protein side is the token states of its LoRA-adapted ESM-2, cached
once for the 111 RBPs within the length limit. Windows of 101, 201, 401, 801 and 1,001 nt are
scored in separate runs — *windowing before embedding*, since the encoder sees only the window.
Metrics are computed per RBP × cell line on the sites common to every run, then averaged over
cell lines within an RBP and over RBPs.

```bash
cd "$CORAL_REPO"
sbatch --wait jobs/cache_all_rbp_finetuned_esm2.sbatch             # protein states, 111 RBPs
for length in 101 201 401 801 1001; do
  WINDOW_LENGTH="$length" sbatch --wait jobs/predict_released.sbatch
done
sbatch --wait --array=0-4 jobs/coral_eclip_length_classification_metrics.sbatch  # full-population metrics
cd "$BENCH"
pixi run python analysis/rescore.py "$SEQUENCES_DIR" "$CORAL_STATE_ROOT/results" generated/rescored
```

Predictions land in `$CORAL_STATE_ROOT/results/eclip_l<length>_test_attention_profiles/<RBP>/`.
`analysis/rescore.py` writes the matched-site metrics (`03_transfer_units.csv`); the metrics job
writes each run's full-population metrics with gene-bootstrap intervals (1,000 resamples, seed
42) to `eclip_l<length>_test_classification_metrics/`, which `scripts/export_coral_results.py`
collects into `03_transfer_supplement.csv`. Windows of more than 512 DNABERT-2 tokens are skipped,
as in the original runs (14 sites at 1,001 nt).

### Retraining CORAL with alternative RNA encoders

The RNA encoder is replaced by a frozen pretrained model — DNABERT-2, RNA-FM, RiNALMo-mega or
HydraRNA — while the protein states stay frozen too, taken from the released CORAL's LoRA ESM-2.
Only the interaction head is trained (about 40 M parameters): an RNA projection to 768
dimensions, two bidirectional cross-attention layers, the pooler and the classifier. For
DNABERT-2, RNA-FM and RiNALMo-mega, long RNAs are tiled into 1,001-nt windows with stride 500
and a pair's margin is the log-mean-exp of its window margins; HydraRNA encodes every RNA whole
(at most 10,240 nt; the longest in the fold is 5,999 nt). The loss is binary cross-entropy on the
pair margin. Training uses CORAL fold 256 (24,100 training and 3,744 validation pairs), one pair
per step, AdamW (PyTorch default weight decay 0.01) at learning rate 1e-5 with linear decay and
5% warm-up, bf16 autocast, 10 epochs, and the checkpoint with the highest validation MCC is
selected (epochs 3, 4, 4 and 3). The configured seed is 42; importing `multimolecule` reseeds
PyTorch to 1016, so the effective seed of the RNA-FM and RiNALMo-mega runs is 1016 (the runs are
still deterministic). The exact arguments of all four runs are archived in
[`conf/coral_runs/`](conf/coral_runs).

The four selected heads are published in release `weights-v1` and are placed by
`download_weights.py --experiment coral`, so eCLIP inference can be run without retraining:

```bash
export CHECKPOINT_ROOT="$RNA_BENCHMARK_ROOT/checkpoints"
cd "$CORAL_REPO"
for model in dnabert2 rna_fm rinalmo_mega; do
  sbatch --wait jobs/predict_frozen.sbatch "$model"   # eCLIP scores, 1,001-nt windows
  sbatch --wait jobs/score_frozen.sbatch "$model"     # full-population metrics
done
```

To retrain them from scratch:

```bash
cd "$CORAL_REPO"
sbatch --wait jobs/cache_rna_fm_coral_proteins.sbatch
for model in dnabert2 rna_fm rinalmo_mega; do sbatch --wait jobs/train_frozen.sbatch "$model"; done
cd "$BENCH"
sbatch --wait scripts/slurm/cache_hydra_rna_states.sbatch      # HydraRNA needs its own environment
sbatch --wait scripts/slurm/train_coral_hydra_rna.sbatch
```

Overlay runs write to `$CORAL_STATE_ROOT/results/<run>/componentwise_splits_60_80/fold_256/`
(`epoch-<N>.pt`, `metrics.csv`); the HydraRNA runs write under
`$RNA_BENCHMARK_ROOT/{checkpoints,results}/coral_hydra_rna/`.

### Sequence context experiments

These separate the scored window from the sequence the encoder sees.

| Strategy | Implementation |
|---|---|
| Windowing before embedding | the released model on 101–1,001-nt windows (above): context and scored length change together |
| Embedding before windowing, RNA-FM | encode 1,001 nt, slice out the central 201-nt embeddings and score those with the RNA-FM head, against direct 201-nt encoding of the same sites |
| Embedding before windowing, HydraRNA | the same contrast with HydraRNA, which takes far longer inputs: for genes of 1,001–10,240 nt, full-gene vs 1,001 nt vs 201 nt; for longer genes, 1,001, 4,095 and 10,239 nt vs 201 nt |

Every comparison is paired within a cohort, on sites all arms scored. Configurations are
[`conf/coral_rna_fm_context.yaml`](conf/coral_rna_fm_context.yaml) and
[`conf/coral_hydra_rna_context.yaml`](conf/coral_hydra_rna_context.yaml); required weights come
from `--experiment context`.

```bash
sbatch --wait --array=0-62 scripts/slurm/predict_coral_rna_fm_context.sbatch
sbatch --wait --array=0-76 scripts/slurm/predict_coral_rna_fm_context.sbatch 'data.cell_lines=[K562]'
sbatch --wait scripts/slurm/compare_coral_rna_fm_context.sbatch
for cohort in full_length increasing_context_100k; do
  pixi run python scripts/prepare_coral_hydra_rna_context.py context.experiment="$cohort"
  sbatch --wait --array=0-139 scripts/slurm/hydra_rna_context.sbatch "$cohort"
  pixi run python scripts/compare_coral_hydra_rna_context.py context.experiment="$cohort"
done
```

## Linear probing

The probes test how much binding-site information is linearly accessible in frozen RNA language
model embeddings, using 201-nt HepG2 windows for all 63 HepG2 RBPs on the `rbpkit`
train/validation/test splits. Five representations are kept, one probe per RBP and
representation:

- the final-layer embedding of the **target nucleotide** from **DNABERT-2**, **RNA-FM**,
  **RiNALMo-mega** and **HydraRNA**, all frozen. DNABERT-2 is byte-pair encoded, so the token
  containing the target nucleotide is located through the tokeniser's offset mapping
  ([`src/probing/tokens.py`](src/probing/tokens.py));
- a **positional one-hot** encoding of the whole window (201 × 4 = 804 features), which needs no
  pretrained model.

Each probe is an L2-regularised logistic regression (lbfgs) on features standardised on the
training split, with the regularisation strength chosen by validation AUROC. Evaluation is per
RBP on the test split — AUROC, balanced accuracy, macro-F1 and MCC with gene-bootstrap intervals
— and representations are compared on the same RBPs with paired tests. Embedding needs a GPU;
fitting is CPU-only. Configurations are in [`conf/probing/`](conf/probing).

```bash
python scripts/download_weights.py --experiment probing
pixi run python scripts/probing/select_rbps.py          # 15-RBP pilot (seed 42)
pixi run python scripts/probing/select_sites.py
for group in 0 1 2 3; do                                # the remaining 48 RBPs
  pixi run python scripts/probing/build_extension_sites.py --group "$group"
done
for model in dnabert2 rna_fm rinalmo_mega hydra_rna; do
  sbatch --wait scripts/slurm/probing/embed.sbatch "$model"
  for group in 0 1 2 3; do sbatch --wait scripts/slurm/probing/embed.sbatch "$model" --group "$group"; done
done
sbatch --wait --array=0-74  scripts/slurm/probing/probe.sbatch
sbatch --wait --array=0-239 scripts/slurm/probing/probe.sbatch --extension
pixi run python scripts/probing/report.py --root "$RNA_BENCHMARK_ROOT/linear_probing"
```

Outputs go to `$RNA_BENCHMARK_ROOT/linear_probing/results/<RBP>/<features>/` as `metrics.json`,
`predictions.parquet` and `sweep.csv`.

**Refitting.** `run_probe` keeps the classifier and the fitted scaler in memory and writes only
those three files, so **no probe or scaler was serialised** and there is nothing to download;
there is also no fitted decision threshold to restore, since `report.py` thresholds the logit at 0
and AUROC needs none. Refitting is deterministic (lbfgs, scikit-learn 1.9.1 and numpy 2.5.5 as
pinned in `pixi.toml`) but needs the site tables under `linear_probing/sites/` and
`linear_probing/extension/sites/group_{0..3}/` together with the frozen `target.npy` embeddings
(about 119 GB, on purgeable scratch — if they are gone, the embedding step has to run again on a
GPU). Each `metrics.json` carries the `table_hash` of the site table it was fitted on, so a refit
can be checked against the right table. Refit with `--overwrite` into a `results_dir` other than
the reported one. The one-hot baseline is rebuilt from the window sequences alone.

## MuSIC

MuSIC is published as one model per RBP for cross-species transfer. Here it is adapted into a
**single model shared across all 63 HepG2 RBPs**, where the RBP enters only through its protein
embedding. Inputs are frozen **RiNALMo-giga** per-nucleotide embeddings (1,280-d) plus two RNAfold
base-pairing channels on the RNA side, and **ProtT5-XL-UniRef50** residue embeddings (1,024-d) on
the protein side; the whole MuSIC network (CNN, cross-attention, head) is trained with
`BCEWithLogitsLoss` on the centre-site label, selecting on validation AUROC. The upstream model
code is vendored in [`external/music/`](external/music) with its diffs recorded in
[`MODIFIED_FROM_UPSTREAM.md`](external/music/MODIFIED_FROM_UPSTREAM.md); the joint dataset,
loader, training loop and checkpointing are in [`src/music/`](src/music). Three upstream changes
were made: a `readout` argument, a fixed relative path to the RNAfold parser, and the replacement
of upstream's two-pass cross-species loop with a single pass (within one species the second pass
reduces to plain BCE).

**Readouts.** `gpool` is upstream's `AdaptiveAvgPool1d(1)` over the window; `centre` keeps all
201 positions through cross-attention and reads position 100. The readout adds no parameters, so
a checkpoint loads strictly into either variant and a mismatch is silent — **always pass the
readout**. Three models are reported: `gpool_5k` and `centre_5k` at 5,000 windows per class and
RBP, and `centre_20k` at a 20,000 cap. `score.py --identity-control` rescores the same windows
with protein embeddings permuted across RBPs (seed 0), testing whether the shared model uses the
protein at all; `--calibrate` reports balanced accuracy at a shared and a per-RBP threshold.

```bash
python scripts/download_weights.py --experiment music
# Paths come from scripts/slurm/music/env.sh; override any of them with --export.

# Scoring the published checkpoints (one GPU, ~9 min each; readout is derived from the name)
for m in gpool_5k centre_5k centre_20k; do
  sbatch --export=ALL,MODEL=$m scripts/slurm/music/score.sbatch
done
pixi run python scripts/music/compare_rescored.py        # 514 values per model against figures/

# Full pipeline from the rbpkit site tables
sbatch scripts/slurm/embed_prott5.sbatch                              # ProtT5 protein embeddings
pixi run python scripts/music/to_fasta.py \
  --sequences-dir "$SEQUENCES_DIR" --out-dir "$MUSIC_DATA" \
  --rbp-list conf/music/rbps.txt --n-per-class 5000 --val-per-class 1250 \
  --splits train val test
pixi run python scripts/music/to_fasta.py \
  --sequences-dir "$SEQUENCES_DIR" --out-dir "$MUSIC_DATA_20K" \
  --rbp-list conf/music/rbps.txt --n-per-class 20000 --val-per-class 1250 \
  --splits train val test                                            # centre_20k data set
g++ -O2 -o external/music/data_gerenate/fold_str_annotion/parse_secondary_structure_v2 \
       external/music/data_gerenate/fold_str_annotion/parse_secondary_structure_v2.cpp
sbatch --array=0-62 scripts/slurm/music/fold_rna.sbatch               # RNAfold dot-brackets
sbatch --array=0-62 scripts/slurm/music/embed_rna.sbatch              # RiNALMo-giga window caches
sbatch --array=0-62 scripts/slurm/music/rechunk_h5.sbatch             # one chunk per window
for v in gpool_5k_pretrain gpool_5k centre_5k centre_20k; do
  sbatch --wait --export=ALL,VARIANT=$v scripts/slurm/music/train.sbatch
done
```

`gpool_5k` is the second phase of a two-phase schedule and reads phase 1's checkpoint, so
`gpool_5k_pretrain` must finish first; the two centre runs are independent. The training
subsample is drawn once (seed 0), not per epoch; at the 20k cap EIF3D, GRWD1 and UCHL5 have
fewer than 20,000 windows per class. The training loop skips batches with non-finite gradients:
this happened only in `centre_20k` (about 12% of steps), and the `gpool_5k` and `centre_5k` runs
used a version of the loop without the skip. Scoring writes
`heldout_scores[_control].json` and `heldout_predictions.npz` without touching the reported
outputs, and fails on its own if the pooled AUROC has moved from the published value.
Retrained checkpoints will not reproduce the published numbers digit for digit, because the
original runs were preempted and resumed. The RNA caches are large (627 GB at the 5k cap,
1.29 TB at 20k); the held-out and validation caches were preserved off scratch, so **scoring
needs no regeneration**, while retraining does. [docs/MUSIC.md](docs/MUSIC.md) covers the
upstream modifications, the two AUROC definitions, the preserved caches, the determinism of
rescoring and the recovery of per-window identities.

## Analysis and reproducibility

[`figures/`](figures) holds the saved numerical results as CSVs. The **input CSVs** are exported
from the experiments' own outputs and are checksummed in
[`conf/figures.sha256`](conf/figures.sha256); every other CSV and figure is **derived** from them
by the analysis layer and is regenerated in place.

```bash
python analysis/reproduce.py
```

Using only the files in this repository, on a CPU, offline, in under a minute, this verifies the
input CSVs against their checksums and fails if any is missing or altered; recomputes the
summaries and consistency checks (matched populations, selected epochs, panel sizes, per-RBP
means against the saved headline values); recomputes the statistics (paired differences with 95%
t- and bootstrap intervals, effect sizes, Wilcoxon and sign tests with Holm correction, Spearman
associations); and redraws every figure. It never trains, scores or embeds.

The checksums cover the input CSVs, which are the saved experimental results. The derived CSVs
and figures are rewritten in place on every run, and their last digits depend on the versions of
numpy, scipy and pandas in use: between the two environments above, every derived value agrees to
about 1e-13, apart from one Wilcoxon *p*-value that moves by 1e-6 relative. A `git diff` after
regenerating is therefore expected to be empty or to show differences at that scale, and nothing
larger.

Three things can be reproduced, each needing more than the last:

**1. Summaries, statistics and figures from the saved results** — the command above. Public: it
needs nothing but this repository.

**2. Predictions from the trained checkpoints** — all seven trained models and every pretrained
encoder are publicly downloadable, but inference also needs the prepared eCLIP site tables, which
are lab-internal, and a GPU. The commands are in the pipeline sections above.

**3. The complete pipeline** — dataset construction (`rbpkit`, lab-internal; the build commit was
not recorded), embedding extraction, training and scoring. See the limitations below.

Each input CSV is written by one export command from its experiment's saved outputs:

| Input CSV | Written by |
|---|---|
| `01_validation_{history,predictions,released}.csv`, `03_transfer_supplement.csv` | `python scripts/export_coral_results.py` |
| `03_transfer_units.csv` | `python analysis/rescore.py "$SEQUENCES_DIR" "$CORAL_STATE_ROOT/results" <out>` |
| `02_probing_per_rbp.csv` | `python scripts/probing/report.py --root "$RNA_BENCHMARK_ROOT/linear_probing" --out figures/02_probing_per_rbp.csv` |
| `04_context_{units,absolute,contrasts}.csv` | `python scripts/export_context_results.py` |
| `05_music_{per_rbp,headline,calibration,training,regions}.csv` | `python scripts/music/align_predictions.py`, then `python scripts/music/export_results.py` |
| `05_music_metrics_per_rbp.csv` | `python analysis/music_metrics.py` |

After replacing an input CSV, update its line in `conf/figures.sha256` with `sha256sum`.

The test suite covers the data preparation, window re-derivation, probing, MuSIC and analysis
code, and is the quickest check that an environment is sound:

```bash
pixi run python -m pytest -q
OPENBLAS_NUM_THREADS=1 python -m pytest tests/music -q    # in the MuSIC environment
python -m pytest -m coral -q                             # in the coral environment, real weights
```

## Computational requirements

| Step | Hardware | Cost (from the job logs) |
|---|---|---|
| Statistics and figures | any CPU | about 10 s |
| Test suite | CPU | about 2 min |
| CORAL heads, training | 1 GPU (RTX 4090 or H100 requested) | 2.2–18.6 GPU-hours per head |
| Context experiments | 1 GPU | 10.5 (RNA-FM) and 12.0 (HydraRNA) GPU-hours |
| Linear probes | 1 GPU for embedding, then CPU | 12.4 GPU-hours, 7.4 CPU-hours |
| MuSIC, training | 1 GPU (RTX 4090 for `gpool`, H100 NVL for `centre`) | 2.6–11.7 GPU-hours per model |
| MuSIC, scoring | 1 GPU | about 9 min per model |

Storage: the CORAL prediction trees are about 160 GB, the probe embeddings about 119 GB and the
MuSIC RNA caches 627 GB (5k) and 1.29 TB (20k).

## Reproducibility limitations

- **Data.** The processed eCLIP crosslink files, the `rbpkit` builder and the prepared site
  tables are lab-internal (available on request from the Luisier Lab). The `rbpkit` commit that
  built them was not recorded, so request the prepared `clip_processed/` rather than rebuilding
  it. Everything from inference onwards therefore needs that data.
- **Training code.** The HydraRNA head was trained from a version of
  `src/coral_pipeline/train_hydra_rna.py` that was not committed at the time, and the RNA-FM
  head from an earlier revision of the overlay trainer. Their saved arguments match the tracked
  code and configurations, but the exact files that ran cannot be shown.
- **Seeds and determinism.** The CORAL heads ran with effective PyTorch seed 42 (DNABERT-2,
  HydraRNA) or 1016 (RNA-FM, RiNALMo-mega; see above). The MuSIC runs were preempted and resumed,
  so retraining will not reproduce their numbers digit for digit, and the tracked training loop
  skips non-finite-gradient batches, which the `gpool_5k` and `centre_5k` runs did not.
  Scoring from the published checkpoints is deterministic.
- **Not recorded.** The GPU model of the CORAL head runs (only the request is recorded), the
  ProtT5 revision used and a checksum of the RiNALMo-giga weights at embedding time.
- **Not saved.** The linear probes and their scalers (refit them, see [Linear probing](#linear-probing)).
- **Not tracked.** The fold-2161 cached-protein comparison (see
  [Original CORAL](#original-coral-and-benchmark-evaluation)).

## References and acknowledgements

**Models and code**

- **CORAL:** Catalano et al., *bioRxiv* 2026. `github.com/MarioCatalano99/Coral` (Apache-2.0).
- **MuSIC:** He et al., *Nature Communications* 2026. `github.com/GALE1228/MuSIC_pretrain` (MIT).
- **DNABERT-2:** Zhou et al., ICLR 2024.
- **RNA-FM:** Chen et al., 2022.
- **RiNALMo:** Penić et al., *Nature Communications* 2025. The `multimolecule` ports of RNA-FM
  and RiNALMo-mega are AGPL-3.0.
- **HydraRNA:** Li et al., *Genome Biology* 2025. `github.com/GuipengLi/HydraRNA` (MIT).
- **ESM-2:** Lin et al., *Science* 2023.
- **ProtT5:** Elnaggar et al., *IEEE TPAMI* 2022.
- **ViennaRNA:** Lorenz et al., 2011.

**Data**

- **ENCODE eCLIP:** Van Nostrand et al., 2016, 2020.
- **GENCODE v44**, **GRCh38.p14**, **UniProtKB**.
- **`rbpkit`:** Luisier Lab, University of Bern (private).

This work was carried out with the Luisier Lab, University of Bern, which provided the processed
eCLIP data, the `rbpkit` dataset builder and the compute environment.
