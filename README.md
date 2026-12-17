# RNA–RBP binding-site benchmark

Code, configurations and saved results for benchmarking pretrained RNA and protein language
models on **local RNA-binding protein (RBP) binding-site prediction**: given an RNA window,
an RBP and a candidate nucleotide, predict whether the RBP crosslinks there in vivo (eCLIP).

RBPs control splicing, localisation, stability and translation, and the effect of binding depends
on its position in the transcript. Most deep RNA–protein models predict whether a whole RNA and a
protein interact. This project tests how well such models, and the pretrained representations
they build on, resolve the binding *site*. The experiments use ENCODE eCLIP data for 98 RBPs in
HepG2 and K562 and fall into four groups:

- **CORAL** (Catalano et al., 2026), a pair-level RNA–protein interaction model built from
  DNABERT-2 and ESM-2 with cross-attention:
  - we evaluate the released checkpoint on its own benchmark and on eCLIP windows of several
    lengths
  - we retrain its interaction head with frozen DNABERT-2, RNA-FM, RiNALMo-mega and HydraRNA
    encoders
  - we test longer encoder context
- **Linear probing**: L2 logistic regression per RBP on frozen target-nucleotide embeddings
  of the four RNA language models, compared with positional one-hot encoding.
- **MuSIC** (He et al., 2026): one model trained jointly over 63 HepG2 RBPs. It combines
  RiNALMo-giga embeddings, RNAfold structure and ProtT5 protein embeddings. We compare two
  readouts and test protein usage by permutation.
- **Statistical analysis**: every comparison is made per RBP, with paired tests, confidence
  intervals and multiple-testing correction.

## Repository structure

```text
rna-rbp-benchmark/
├── analysis/                 CPU-only analysis of the saved results (no models, no private data)
│   ├── reproduce.py          single entry point: checks, statistics, tables, figures
│   ├── verify.py, tables.py  checksum and consistency checks, summary tables, paired tests
│   ├── statistical_tests.py  per-RBP paired tests, effect sizes, associations
│   ├── latex_tables.py      LaTeX versions of the summary tables
│   ├── figures.py            all figures
│   └── rescore.py, metrics.py  matched-site rescoring of saved CORAL predictions
├── figures/                  saved per-RBP results (CSV, checksummed) and generated figures
├── src/
│   ├── data/, verify/        eCLIP site tables → fixed-length RNA windows, and an independent check
│   ├── proteins/             RBP protein sequences (UniProt) and the ESM-2 input FASTA
│   ├── embedding/            ProtT5 residue embeddings
│   ├── coral_pipeline/       CORAL inference, frozen RNA-FM / HydraRNA heads, context experiments
│   ├── probing/              target-token features, one-hot baseline, logistic probes
│   └── music/                joint MuSIC dataset, loader, training loop, checkpointing
├── scripts/                  command-line entry points
│   ├── prepare_*.py, verify_sequences.py       data preparation
│   ├── predict_*.py, train_*.py, evaluate_*.py, *_context.py   CORAL experiments
│   ├── probing/              linear probing (site selection, embedding, probes, report)
│   ├── music/                MuSIC (FASTA export, embedding, training, scoring, export)
│   ├── hydrarna/             HydraRNA environment and state cache
│   ├── download_weights.py   downloads every checkpoint listed in conf/checkpoints.json
│   └── slurm/                cluster jobs for the GPU steps (slurm/probing/, slurm/music/)
├── conf/                     Hydra configurations
│   ├── paths/default.yaml    all data, model and output locations (environment variables)
│   ├── checkpoints.json      manifest of all model weights: source, revision, SHA-256
│   ├── rbpkit/               rbpkit preprocessing configurations used to build the data
│   ├── coral_runs/           training arguments of the four retrained CORAL heads
│   ├── probing/, music/, embedding/, fold/, data/   experiment settings
│   └── figures.sha256        checksums of the saved result CSVs
├── external/
│   ├── coral_overlay/        adds the frozen-encoder workflows to an upstream CORAL clone
│   └── music/                vendored MuSIC_pretrain subset (MIT) with documented patches
├── envs/                     conda environments for the GPU stacks
├── metadata/rbp_registry/    resolved RBP protein identifiers
├── appendix/                 supplementary analyses (failure modes, RBP heterogeneity, motifs)
├── docs/                     DATA.md, CHECKPOINTS.md, MUSIC.md
├── tests/                    pytest suite
├── pixi.toml, pixi.lock      CPU environment for preparation, analysis and tests
└── requirements-figures.txt  minimal pinned environment for reproducing the results
```

Not tracked: `$RNA_BENCHMARK_ROOT` (default `~/rna_benchmark`) holds prepared data, downloaded
weights, predictions and model outputs.

## Installation and setup

```bash
git clone https://github.com/MishkaNastia/rna-rbp-benchmark.git
cd rna-rbp-benchmark
```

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
| `coral` | [`envs/coral.yml`](envs/coral.yml) | released CORAL; frozen DNABERT-2 and RiNALMo-mega heads |
| `coral-rna-fm` | [`envs/coral-rna-fm.yml`](envs/coral-rna-fm.yml) | frozen RNA-FM head, context experiments, HydraRNA head training |
| `coral-hydra-rna` | [`envs/coral-hydra-rna.yml`](envs/coral-hydra-rna.yml), `sbatch scripts/slurm/install_hydra_rna_env.sbatch` | HydraRNA embeddings |
| `music` | [`envs/music.yml`](envs/music.yml) (Python 3.11, torch 2.1.0 + CUDA 11.8, flash-attn 2.3.2) | MuSIC |
| pixi `gpu` | `pixi install -e gpu` (PyTorch, CUDA 12) | probe embeddings, ProtT5 |

```bash
conda env create -f envs/coral.yml
conda env create -f envs/coral-rna-fm.yml
conda env create -p "$RNA_BENCHMARK_ROOT/envs/music" -f envs/music.yml
```

**Paths.** All locations are set in [`conf/paths/default.yaml`](conf/paths/default.yaml) and can be
overridden by environment variables:

```bash
export RNA_BENCHMARK_ROOT=/path/to/rna_benchmark     # prepared data, weights, outputs
export RNA_BENCHMARK_EXTERNAL=/path/to/reference     # genome, annotation, eCLIP GFFs
export RNA_BENCHMARK_SCRATCH=/path/to/scratch        # large temporary caches (MuSIC)
```

The Slurm scripts contain account- and partition-specific `#SBATCH` lines. Adapt them to your
cluster.

## Data acquisition and preprocessing

**Sources.**

- ENCODE eCLIP (Van Nostrand et al., 2016, 2020) for 98 RBPs: 63 in HepG2 and 77 in K562,
  140 RBP × cell-line experiments in total. We used the processed crosslink-count GFFs supplied
  by the Luisier Lab.
- Reference genome GRCh38.p14 and annotation GENCODE v44.
- Protein sequences from UniProt canonical entries.

**rbpkit.** The site tables were built with the Luisier Lab's private `rbpkit` repository
(`github.com/AI-for-RNA-Biology/rbpkit`). Authorised researchers and course evaluators can
request access to rbpkit, the processed GFFs and the prepared site tables from the Luisier Lab
(University of Bern). rbpkit does the following:

- maps crosslinks to strand-oriented gene sequences and annotates CDS, UTR and intron regions
- defines positives: nucleotides with a replicate-1 crosslink, capped at 150,000 per experiment
- samples controls at least 512 nt from any crosslink of the same RBP (either replicate),
  matched on gene, region, relative position in the region and centre nucleotide, 1:1 with
  positives
- splits genes 80/10/10 into train/validation/test, independently per RBP and cell line
  (seed 42)

The configurations used are in [`conf/rbpkit/`](conf/rbpkit). The rbpkit commit that built the
data was not recorded (the reports store `git_commit: null`, version 0.1.0). Rebuilding from
rbpkit may therefore not reproduce the exact sites. Use the lab's prepared `clip_processed/`
copy and do not regenerate the splits.

**This repository** turns rbpkit's per-RBP site tables into fixed-length windows. Each window is
centred on the candidate nucleotide and shifted at gene ends, with the true offset kept. Every
window is re-derived independently from the genome as a check. The repository also resolves the
RBP protein sequences.

```bash
# rbpkit output expected at $RNA_BENCHMARK_ROOT/clip_processed/eCLIP_<cell_line>/<RBP>/rep1_*.parquet
for length in 101 201 401 801 1001; do
  pixi run python scripts/prepare_sequences.py data.split=test data.length="$length"
  pixi run python scripts/verify_sequences.py data.split=test data.length="$length"
done
for split in train val; do
  pixi run python scripts/prepare_sequences.py data.split="$split" data.length=201
done
pixi run python scripts/prepare_proteins.py 'proteins.steps=[validate]' proteins.registry_dir=metadata/rbp_registry
```

The outputs go to `$RNA_BENCHMARK_ROOT/sequences/L<length>/<RBP>/`. The rbpkit command,
file formats and evaluation panels are described in [`docs/DATA.md`](docs/DATA.md).

## Model weights and checkpoints

All weights are listed in one manifest, [`conf/checkpoints.json`](conf/checkpoints.json), with
source, pinned revision, SHA-256, licence and the experiments that use them. Weights are never
stored in Git. They are downloaded to `$RNA_BENCHMARK_ROOT`:

```bash
python scripts/download_weights.py --list                  # all entries
python scripts/download_weights.py --model rna_fm          # one entry
python scripts/download_weights.py --experiment probing    # coral | eclip | context | probing | music
python scripts/download_weights.py                         # everything
```

Hugging Face and Google Drive sources need `pip install huggingface_hub gdown`. The script does
three things:

- skips files that are already present with the right checksum
- verifies every download
- names any missing or inaccessible entry at the end and exits non-zero

| Model | Type | Source | Availability | Used by |
|---|---|---|---|---|
| CORAL (LoRA DNABERT-2 + ESM-2, epoch 9) and CORAL folds | released by the CORAL authors | Zenodo 24465806, 24466337; code MarioCatalano99/Coral `2ad656c` | public | CORAL evaluation, eCLIP inference |
| CORAL heads on frozen DNABERT-2, RNA-FM, RiNALMo-mega, HydraRNA | trained in this project | GitHub release `weights-v1` | public | CORAL retraining, eCLIP inference, context |
| MuSIC gpool-5k, centre-5k, centre-20k | trained in this project | lab storage | **not yet publicly hosted**; available on request | MuSIC |
| DNABERT-2-117M | pretrained | HF `zhihan1996/DNABERT-2-117M` `7bce263` | public | CORAL, probing |
| RNA-FM, RiNALMo-mega | pretrained | HF `multimolecule/rnafm` `7d6e73a`, `multimolecule/rinalmo-mega` `5e3a682` | public | CORAL, context, probing |
| HydraRNA | pretrained | `GuipengLi/HydraRNA` `2a3f5a2` + authors' Google Drive | public | CORAL, context, probing |
| ESM-2 150M | pretrained | HF `facebook/esm2_t30_150M_UR50D` `a695f60` | public | CORAL protein states |
| RiNALMo-giga | pretrained | authors' Google Drive | public | MuSIC RNA embeddings |
| ProtT5-XL-UniRef50 | pretrained | HF `Rostlab/prot_t5_xl_uniref50` `973be27` | public | MuSIC protein embeddings |

Notes:

- RiNALMo-mega (150 M parameters, 640-d) and RiNALMo-giga (650 M parameters, 1,280-d) are
  different models.
- The linear probes were not saved. Refitting them is deterministic.
- Zenodo sometimes refuses automated downloads. If it does, download the two archives in a
  browser and pass `--archives /path/to/folder`.
- Details per checkpoint (training data, selection, size, licence) are in
  [`docs/CHECKPOINTS.md`](docs/CHECKPOINTS.md).

## CORAL: released model and eCLIP inference

**Released model on its own benchmark.** We used the CORAL checkpoint `coral-epoch-9` and the
component-wise 60/80 folds from the authors' Zenodo records. The released model was scored on
the public fold-2161 validation pairs in two ways: with the original protein tower, and with
cached protein states. This checks that the cached inference used below reproduces the original
predictions.

**Inference on eCLIP windows.** CORAL predicts at pair level. To score sites, each eCLIP window
is paired with its RBP's protein, and the window-level interaction probability is used as the
site score.

- RNA side: CORAL's LoRA-adapted DNABERT-2.
- Protein side: token states of CORAL's LoRA-adapted ESM-2, cached once for the 111 RBPs with at
  most 1,024 residues.
- Windows of 101, 201, 401, 801 and 1,001 nt are scored separately. This is *windowing before
  embedding*: the encoder sees only the window.
- Metrics are computed per RBP × cell line on the sites that every run scored (1,170,006). They
  are averaged over cell lines within each RBP and then over RBPs.

The overlay installs our jobs into a separate clone of upstream CORAL, so the original clone stays
unmodified:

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
sbatch --wait jobs/validate_released.sbatch                        # fold-2161 check
sbatch --wait jobs/cache_all_rbp_finetuned_esm2.sbatch             # protein states of the 111 RBPs
for length in 101 201 401 801 1001; do WINDOW_LENGTH="$length" sbatch --wait jobs/predict_released.sbatch; done
cd "$BENCH"
pixi run python analysis/rescore.py "$SEQUENCES_DIR" "$CORAL_STATE_ROOT/results" generated/rescored
```

Predictions are written to
`$CORAL_STATE_ROOT/results/eclip_l<length>_test_attention_profiles/<RBP>/`.
`analysis/rescore.py` writes matched-site metrics to `generated/rescored/`.

## CORAL: retraining with alternative RNA encoders

The RNA encoder is replaced by a frozen pretrained model: DNABERT-2, RNA-FM, RiNALMo-mega or
HydraRNA.

- **Frozen:** the RNA encoder, and the protein states, which are taken from the released CORAL's
  LoRA ESM-2.
- **Trained** (≈40 M parameters): an RNA projection to 768 dimensions, two bidirectional
  cross-attention layers, the pooler and the classifier.
- **Long RNAs** are tiled into 1,001-nt windows with stride 500. A pair's margin is the
  log-mean-exp of its window margins, and binary cross-entropy is applied to the pair margin.
- **Training:** CORAL fold 256 (24,100 training and 3,744 validation pairs), AdamW, learning rate
  1e-5 with linear decay and 5% warm-up, 10 epochs, seed 42.
- **Selection:** the checkpoint with the highest validation MCC.

The arguments of the four runs are in [`conf/coral_runs/`](conf/coral_runs). The selected
checkpoints are downloaded with `--experiment coral`.

```bash
# Using the published heads: eCLIP inference at 1,001 nt (inside $CORAL_REPO, set up as above)
cd "$CORAL_REPO"
for model in dnabert2 rna_fm rinalmo_mega; do sbatch --wait jobs/predict_frozen.sbatch "$model"; done
cd "$BENCH"

# Retraining from scratch
cd "$CORAL_REPO"
sbatch --wait jobs/cache_rna_fm_coral_proteins.sbatch
for model in dnabert2 rna_fm rinalmo_mega; do sbatch --wait jobs/train_frozen.sbatch "$model"; done
cd "$BENCH"
sbatch --wait scripts/slurm/cache_hydra_rna_states.sbatch
sbatch --wait scripts/slurm/train_coral_hydra_rna.sbatch
```

The overlay runs write to `$CORAL_STATE_ROOT/results/<run>/componentwise_splits_60_80/fold_256/`,
with checkpoints `epoch-<N>.pt` and `metrics.csv`. HydraRNA runs write to
`$RNA_BENCHMARK_ROOT/{checkpoints,results}/coral_hydra_rna/`.

## Sequence context experiments

| Strategy | Implementation |
|---|---|
| Windowing before embedding | released CORAL on windows of 101–1,001 nt (previous section); context and scored length change together |
| Embedding before windowing, RNA-FM | encode 1,001 nt, slice out the central 201-nt embeddings, score them with the RNA-FM head; compared with direct 201-nt encoding on the same sites |
| Embedding before windowing, HydraRNA | the same comparison with HydraRNA. For genes of 1,001–10,240 nt: full-gene encoding vs 1,001 nt vs 201 nt (13,398 sites). For longer genes: 1,001, 4,095 and 10,239 nt vs 201 nt (99,957 sites) |

Comparisons are paired within each cohort. Required weights: `coral_rna_fm`, `coral_hydra_rna`,
`rna_fm` and `hydra_rna` (`--experiment context`).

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

Settings: [`conf/coral_rna_fm_context.yaml`](conf/coral_rna_fm_context.yaml),
[`conf/coral_hydra_rna_context.yaml`](conf/coral_hydra_rna_context.yaml).

## Linear probing

- **Data:** 201-nt HepG2 windows for all 63 HepG2 RBPs, using the rbpkit train/validation/test
  splits. The probes started as a random 15-RBP pilot (seed 42) and were extended to all 63.
- **Representations** (one probe per RBP and representation):
  - final-layer embedding of the target nucleotide from DNABERT-2, RNA-FM, RiNALMo-mega or
    HydraRNA, all frozen; for DNABERT-2, the BPE token that contains the nucleotide, found
    through the offset mapping
  - positional one-hot encoding of the window (201 × 4 = 804 features)
- **Classifier:** L2-regularised logistic regression (lbfgs). Features are standardised on the
  training split, and the regularisation strength is chosen by validation AUROC.
- **Evaluation:** test AUROC, balanced accuracy, macro-F1 and MCC per RBP, with gene-bootstrap
  intervals. Representations are compared on the same RBPs with paired tests.

```bash
python scripts/download_weights.py --experiment probing
pixi run python scripts/probing/select_rbps.py
pixi run python scripts/probing/select_sites.py
for group in 0 1 2 3; do pixi run python scripts/probing/build_extension_sites.py --group "$group"; done
for model in dnabert2 rna_fm rinalmo_mega hydra_rna; do
  sbatch --wait scripts/slurm/probing/embed.sbatch "$model"
  for group in 0 1 2 3; do sbatch --wait scripts/slurm/probing/embed.sbatch "$model" --group "$group"; done
done
sbatch --wait --array=0-74 scripts/slurm/probing/probe.sbatch
sbatch --wait --array=0-239 scripts/slurm/probing/probe.sbatch --extension
pixi run python scripts/probing/report.py --root "$RNA_BENCHMARK_ROOT/linear_probing"
```

Settings: [`conf/probing/`](conf/probing). The pilot RBPs are in `selected_rbps.txt` and the
other 48 are in `extension.yaml`. Outputs go to
`$RNA_BENCHMARK_ROOT/linear_probing/results/<RBP>/<features>/`
(`metrics.json`, `predictions.parquet`, `sweep.csv`).

## MuSIC

- **Upstream:** MuSIC_pretrain (GALE1228, commit 69eaf9a, MIT), vendored in
  [`external/music/`](external/music). Upstream trains one model per RBP for cross-species
  transfer.
- **Our adaptation:** one model over 63 HepG2 RBPs. The RBP enters only through its protein
  embedding.
  - We added a `readout` option. `gpool` is upstream's global average pooling. `centre` keeps all
    201 positions through cross-attention and reads the centre nucleotide.
  - We replaced the two-pass cross-species loop with a single pass. Within one species it reduces
    to plain BCE.
  - We fixed a path in the RNAfold parser.

  The patches are documented in
  [`external/music/MODIFIED_FROM_UPSTREAM.md`](external/music/MODIFIED_FROM_UPSTREAM.md).
- **Inputs:**
  - RNA: 201-nt windows encoded with frozen RiNALMo-giga (1,280-d per nucleotide), plus two
    channels from RNAfold (ViennaRNA 2.7.2) dot-brackets.
  - Protein: frozen ProtT5-XL-UniRef50 residue embeddings.
  - The rbpkit splits map to the MuSIC files as follows: train → `train.fa`, validation →
    `test.fa` (early stopping), test → `heldout.fa` (scored once).
- **Configurations:** gpool-5k, centre-5k and centre-20k, at 5,000 or up to 20,000 training
  windows per class and RBP.
  - Adam, batch size 64, cosine schedule.
  - gpool-5k first ran with upstream's warm-up schedule, then was fine-tuned from its best epoch.
  - The checkpoint with the highest validation AUROC is kept.
- **Evaluation:** held-out AUROC, AUPRC, balanced accuracy and macro-F1, computed per RBP and
  averaged over the 63 (the headline numbers), alongside a pooled AUROC over all 515,398 windows
  at once. The two differ, so [`docs/MUSIC.md`](docs/MUSIC.md) names both in every table. In the
  same pass, scores are recomputed with protein embeddings permuted across RBPs, to test whether
  the model uses the protein.

```bash
python scripts/download_weights.py --experiment music        # RiNALMo-giga, ProtT5 (MuSIC heads: see above)
sbatch scripts/slurm/embed_prott5.sbatch                      # protein embeddings
pixi run python scripts/music/to_fasta.py \
  --sequences-dir "$SEQUENCES_DIR" --out-dir "$MUSIC_DATA/within_species" \
  --rbp-list conf/music/rbps.txt --n-per-class 5000 --val-per-class 1250 \
  --splits train val test                                 # rbpkit splits -> MuSIC FASTA (repo env)
g++ -O2 -o external/music/data_gerenate/fold_str_annotion/parse_secondary_structure_v2 \
       external/music/data_gerenate/fold_str_annotion/parse_secondary_structure_v2.cpp
sbatch --array=0-62 scripts/slurm/music/fold_rna.sbatch       # RNAfold
sbatch --array=0-62 scripts/slurm/music/embed_rna.sbatch      # RiNALMo-giga window caches
sbatch --array=0-62 scripts/slurm/music/rechunk_h5.sbatch     # one chunk per window
for v in gpool_5k_pretrain gpool_5k centre_5k centre_20k; do
  sbatch --wait --export=ALL,VARIANT=$v scripts/slurm/music/train.sbatch
done
for m in gpool_5k centre_5k centre_20k; do sbatch --export=ALL,MODEL=$m scripts/slurm/music/score.sbatch; done
```

Training writes to `$RNA_BENCHMARK_ROOT/retrained/music/` and scoring to
`$RNA_BENCHMARK_ROOT/rescored/music/`, so the reported outputs are never overwritten. Each
scoring job derives the readout from the model name and fails unless the pooled AUROC still
matches the reported one; a wrong readout loads without error and would otherwise pass unnoticed.

The input caches are large (several hundred GB for the 5k configuration). The held-out and
validation caches, and every FASTA and annotation file, were copied off scratch to
`$RNA_BENCHMARK_ROOT/music_cache/`, which is where the jobs look by default, so scoring can be
rerun as it stands. No training cache survives: retraining requires regenerating one with
`embed_rna` and `rechunk_h5` (folding need not be repeated).
Pipeline details, cache layout and state, and the comparison with CORAL and the probes are in
[`docs/MUSIC.md`](docs/MUSIC.md).

## Evaluation and reproduction of results

| Level | Reproduces | Requires | Status |
|---|---|---|---|
| 1. Saved results | all summary tables, statistics and figures from the saved per-RBP results in `figures/` | Python 3.13 or pixi, CPU, < 1 min | **verified** from a clean copy |
| 2. Model inference and evaluation | predictions and metrics from checkpoints | prepared data (lab), weights, GPU | weights for CORAL downloaded and loaded; MuSIC checkpoints load; inference not rerun |
| 3. Full pipeline | preprocessing, embeddings, training, evaluation | eCLIP data and rbpkit (lab), GPU cluster | code and configurations inspected and unit-tested; not rerun |

```bash
python analysis/reproduce.py
```

This command, using only the files in this repository:

1. Checks the saved result CSVs against [`conf/figures.sha256`](conf/figures.sha256).
2. Recomputes every summary and consistency check: matched populations, selected epochs, panel
   sizes, and per-RBP means against the saved headline values.
3. Recomputes the statistics: paired differences with 95% t- and bootstrap intervals, effect
   sizes, Wilcoxon and sign tests with Holm correction, and Spearman associations.
4. Writes the summary tables (CSV and LaTeX, `figures/tables/`) and all figures (`figures/*.pdf`,
   `*.png`).

It needs no GPU, model weights or network access. Running it from a fresh clone with
`requirements-figures.txt` reproduced every table and figure byte for byte.

For Level 2, the saved CORAL predictions are rescored with `analysis/rescore.py`. MuSIC
checkpoints are rescored with `scripts/slurm/music/score.sbatch`. Both need the lab's prepared
inputs. Level 3 follows the commands in the sections above.

**Computational cost** (from the job logs):

| Job | Cost |
|---|---|
| CORAL head training, 10 epochs | 2.2 GPU-h (DNABERT-2), 5.5 (RNA-FM), 18.6 (RiNALMo-mega), 1.8 (HydraRNA, H100) |
| RNA-FM / HydraRNA context runs | 10.5 / 12.0 GPU-h |
| Linear probes | 12.4 GPU-h embedding + 7.4 CPU-h fitting |
| MuSIC training | ≈11.7 h (gpool-5k), 2.6 h (centre-5k), 9.6 h (centre-20k) on one GPU |
| MuSIC held-out scoring | ≈9 min per model (RTX 4090) |

## References and acknowledgements

- **CORAL:** Catalano et al., *bioRxiv* 2026; github.com/MarioCatalano99/Coral (Apache-2.0).
- **MuSIC:** He et al., *Nature Communications* 2026; github.com/GALE1228/MuSIC_pretrain (MIT).
- **DNABERT-2:** Zhou et al., ICLR 2024.
- **RNA-FM:** Chen et al., 2022.
- **RiNALMo:** Penić et al., *Nature Communications* 2025. The multimolecule ports of RNA-FM and
  RiNALMo-mega are AGPL-3.0.
- **HydraRNA:** Li et al., *Genome Biology* 2025.
- **ESM-2:** Lin et al., *Science* 2023.
- **ProtT5:** Elnaggar et al., *IEEE TPAMI* 2022.
- **ViennaRNA:** Lorenz et al., 2011.
- **ENCODE eCLIP:** Van Nostrand et al., 2016, 2020.
- **rbpkit:** Luisier Lab, University of Bern.

This repository has no licence yet. Code under `external/` keeps its upstream licence.
