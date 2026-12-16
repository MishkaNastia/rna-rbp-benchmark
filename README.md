# RNA–RBP binding benchmark

Can models identify a crosslinked nucleotide from its RNA sequence and binding protein?
This submission separates validation on CORAL RNA–protein pairs from transfer to matched eCLIP sites.

## Start here · CPU reproduction

Use Python 3.13. Run these commands from a terminal. The checked-in scores are sufficient for this step.

```bash
git clone --depth 1 https://github.com/MishkaNastia/rna-rbp-benchmark.git
cd rna-rbp-benchmark
python3.13 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements-figures.txt
python analysis/verify.py
python analysis/figures.py
```

Verification checks the input hashes, scores, matched groups and paired tests. The ten source CSVs in [figures](figures) are listed in [the input checksum manifest](conf/figures.sha256). The two scripts regenerate seven summary CSVs and four PNGs in the same folder. They use only the CPU and work offline after installation.

| Figure | Main results | Additional data |
|---|---|---|
| [CORAL validation](figures/01_validation.png) | [Selected epochs](figures/01_validation_selected.csv) | [Training and validation history](figures/01_validation_epochs.csv) |
| [Linear probing](figures/02_probing.png) | [Summary](figures/02_probing_summary.csv) | [Per RBP](figures/02_probing_per_rbp.csv) and [paired comparisons](figures/02_probing_paired.csv) |
| [Zero-shot transfer](figures/03_transfer.png) | [Matched sites](figures/03_transfer_matched.csv) | [Per RBP](figures/03_transfer_matched_per_rbp.csv) and [full population](figures/03_transfer_full_population.csv) |
| [Broader context](figures/04_context.png) | [Paired differences](figures/04_context_paired.csv) | [Absolute metrics](figures/04_context_absolute.csv) |

### How to interpret the results

1. **Validation.** Select the maximum validation MCC on fold 256 and read accuracy and positive-class F1 at the same epoch. DNABERT-2, RNA-FM, RiNALMo-mega and HydraRNA select epochs 3, 4, 4 and 3. The published checkpoint is separate. Its fold 2161 shares 1,726 of 2,098 positive ID pairs with the released training data. Its score is not an independent comparison.
2. **Probing.** Each of the 63 proteins has a separate logistic regression for each frozen target representation and positional one-hot. Compare each encoder only against one-hot on the same RBPs. The per-protein 95% intervals use a gene bootstrap. Aggregate mean intervals use a t distribution across RBPs. The paired table retains the original bootstrap intervals and two-sided Wilcoxon tests with Holm correction across four comparisons.
3. **Transfer.** The primary table covers the common 1,170,006 sites across five released lengths and three frozen variants at 1,001 nt. Average each metric over cell lines within protein, then over 98 proteins. Undefined metrics are missing. AUPRC uses average precision. The supplementary full-population table combines sites within each RBP before scoring and uses each run's available sites. It includes up to 1,170,020 windows. The released 1,001-nt run scored 14 fewer controls.
4. **Context.** Compare the 201-nt slice of an extended encoding with direct encoding of those same 201 nt. RNA-FM covers 1,170,006 sites. HydraRNA uses two distinct cohorts. Long genes exceed 10,240 nt and contribute 99,957 scored sites. Shorter eligible genes span 1,001–10,240 nt and contribute 13,398 sites. Only this latter cohort supports the full pre-mRNA comparison. Use the paired changes within each cohort. The figure shows 95% t intervals across RBPs. The CSV applies Holm correction to the two-sided paired Wilcoxon tests within each cohort and metric. Only the 1,001-nt input on the shorter HydraRNA cohort shows an AUROC difference at adjusted p < 0.05 (Δ = +0.02670, adjusted p = 0.0000256). The full pre-mRNA comparison has adjusted p = 0.273.

## What requires additional inputs?

| Level | Starting point | Instructions |
|---|---|---|
| 1 · Figures and statistics | Tracked CSVs | Commands above |
| 2 · Rescoring | Fold 2161 scores are included. Full eCLIP and probe prediction files are external. | [Saved predictions](#saved-predictions) |
| 3 · Inference | Four released checkpoints, upstream models, token states, prepared windows and GPU | [Inference](#inference) |
| 4 · Preprocessing and training | Original data, references, RBPKit, public CORAL folds and cluster environments | [Full workflow](#environment) |

**Data access.** Contact the hosting Luisier Lab to request authorized access to the original eCLIP inputs, manifests, reference resources, processed Parquet files or saved predictions. Ubelix access is separate. Lab contact details will be supplied by the project team. The original preparation did not record an RBPKit commit.

## Code map

- [analysis](analysis) contains the CPU tables, plots, source checks and matched scorer.
- [src/data](src/data) and [src/verify](src/verify) construct and independently verify per-RBP sequence sets. [src/proteins](src/proteins) resolves protein sequences.
- [external/coral_overlay](external/coral_overlay) installs the frozen-encoder workflows into upstream CORAL. [src/coral_pipeline](src/coral_pipeline) implements the native CORAL, HydraRNA and context workflows.
- [src/probing](src/probing) contains target extraction and logistic regression. [scripts](scripts) contains entry points and job wrappers. [conf](conf) holds the settings.
- [MuSIC](final_report/music) remains an independent team workflow.

For CPU development tests use a separate Python 3.13 environment without Torch. Install `python -m pip install -e '.[dev]' 'pandas>=3.1.2' 'pyarrow>=26'` and run `python -m pytest -q`. Real-data and model tests are optional and require their own environments. The Linux Pixi and GPU paths are described below.

## Model downloads

The [four trained heads](https://github.com/MishkaNastia/rna-rbp-benchmark/releases/tag/weights-v1) are separate from the Git checkout. Run the following from the project root with Python 3.13 and curl. The default destination is outside the checkout. Use a fresh directory for the full installation.

```bash
export RNA_BENCHMARK_ROOT="$HOME/rna_benchmark"
python scripts/download_weights.py --trained-only
```

For all pretrained models and CORAL splits, also install Git and run the commands below. Allow space for several gigabytes. Existing verified checkpoints are reused. Use repeated `--model` options for a subset. Run `python scripts/download_weights.py --help` for the model names.

```bash
python -m pip install huggingface_hub gdown
python scripts/download_weights.py
```

The downloader checks [trained heads](conf/checkpoints.sha256), [CORAL assets](conf/upstream.sha256) and HydraRNA against SHA-256 digests. It pins the CORAL and HydraRNA repositories and the RNA-FM, RiNALMo-mega and ESM-2 Hugging Face snapshots. Third-party licences apply.

Zenodo returned HTTP 403 during our automated checks. If you encounter this, save [coral-epoch-9.tar.gz](https://zenodo.org/records/24465806) and [coral-benchmarks.tar.gz](https://zenodo.org/records/24466337) locally and rerun with `--archives /path/to/downloads`. If Drive limits downloads, place [HydraRNA_model.pt](https://drive.google.com/drive/folders/14ZXi_aANEEdPa_Sc2cQZtUa4dENPDTkz) in `$RNA_BENCHMARK_ROOT/Models/HydraRNA/weights/` after the clone step and rerun for verification.

To install the four RNA encoders, ESM-2 and the trained heads independently of Zenodo, use the following selection. The released CORAL adapter and public training folds still require the Zenodo files or an authorized local copy.

```bash
python scripts/download_weights.py --model dnabert2 --model rna_fm --model rinalmo_mega --model hydra_rna --model esm2
```

## Optional reruns

The remaining steps describe the original workflows for examiners with the required data and compute. They can launch substantial jobs. Set the account, partition, GPU resources and modules for your cluster. Use a separate writable output location when retraining to preserve the published heads.

## Environment

Run from the repository root on Linux with Bash, Git, Pixi, Conda and Slurm.
Replace the example paths with authorized copies. Preserve the exported variables
between steps. Each `sbatch --wait` example waits for its prerequisite outputs.

```bash
export BENCH="$PWD"
export PIXI="$(command -v pixi)"
export RNA_BENCHMARK_ROOT="${RNA_BENCHMARK_ROOT:-$HOME/rna_benchmark}"
export RNA_BENCHMARK_SCRATCH=/path/to/scratch
export RNA_BENCHMARK_EXTERNAL=/path/to/genomics
export BENCHMARK_WEIGHTS="$RNA_BENCHMARK_ROOT/checkpoints"
export CHECKPOINT_ROOT="$BENCHMARK_WEIGHTS"
export SEQUENCES_DIR="$RNA_BENCHMARK_ROOT/sequences"
export CORAL_WORKSPACE="$RNA_BENCHMARK_ROOT/overlay-work"
export CORAL_REPO="$CORAL_WORKSPACE/coral"
export CORAL_STATE_ROOT="$RNA_BENCHMARK_ROOT/CORAL"
export RBP_FASTA="$RNA_BENCHMARK_ROOT/protein_embedding_esm2raw/data/rbp_proteins_esm2_input.fasta"
mkdir -p "$CORAL_WORKSPACE" "$CORAL_STATE_ROOT" logs
pixi install --frozen
```

Complete the model downloads first. Keep the original CORAL checkout for native inference. Install the team overlay in a separate checkout that shares the downloaded assets.

```bash
conda env create -f envs/coral.yml
conda env create -f envs/coral-rna-fm.yml
sbatch --wait scripts/slurm/install_hydra_rna_env.sbatch
sbatch --wait scripts/slurm/verify_hydra_rna.sbatch
native="$RNA_BENCHMARK_ROOT/Models/Coral"
git clone --local "$native" "$CORAL_REPO"
ln -s "$native/data/datasets" "$CORAL_REPO/data/datasets"
ln -s "$native/checkpoints" "$CORAL_REPO/checkpoints"
ln -s "$native/DNABERT-2-117M/pytorch_model.bin" "$CORAL_REPO/DNABERT-2-117M/pytorch_model.bin"
git -C "$CORAL_REPO" checkout 2ad656c8b4cb85697920d9241c2baa43a7a39357
python external/coral_overlay/install_rna_fm_overlay.py --coral-repo "$CORAL_REPO"
cd "$CORAL_REPO"
sbatch --wait jobs/setup_coral_ubelix.sbatch
sbatch --wait jobs/setup_rna_fm_coral_ubelix.sbatch
sha256sum -c "$BENCH/conf/upstream.sha256"
cd "$BENCH"
```

Use the upstream v3 assets if a moving download differs from the checksums. The lab's
original CORAL dataset and checkpoint can also populate the unmodified clone.

## Data and training

Request the lab manifests, GFFs, region annotations, GRCh38.p14 FASTA with index and GENCODE v44
resources from the hosting lab. See [path settings](conf/paths/default.yaml) for the expected locations.
For a raw reconstruction use [RBPKit](https://github.com/AI-for-RNA-Biology/rbpkit/tree/e93aef9b087de534f46739480b4eae177e50834f)
with its own locked environment, lab manifest paths and both [prepare configurations](conf/rbpkit).
Copy the two YAML files to RBPKit's `configs/prepare` and run from that clone.

```bash
for config in configs/prepare/hg38_eCLIP_*_usable_rigorous.yaml; do
  for rbp in $(sed -n 's/^rbp_filter: \[\(.*\)\]$/\1/p' "$config" | tr ',' ' '); do
    pixi run --locked python -m rbpkit.prepare --config-dir configs/prepare \
      --config-name "$(basename "$config" .yaml)" "rbp_filter=[$rbp]"
  done
done
```

Skip the raw step when starting from `clip_processed`. Use replicate 1 for this benchmark.
The team originally prepared the per-RBP sets at revision `a4f5082`. For exact input
identity request the lab's prepared sets and their reports. The included writer is the
later revision from `5de6ea7`. Run preparation only for missing splits.

```bash
cd "$BENCH"
for length in 101 201 401 801 1001; do
  pixi run python scripts/prepare_sequences.py data.split=test data.length="$length"
  pixi run python scripts/verify_sequences.py data.split=test data.length="$length"
done
for split in train val; do
  pixi run python scripts/prepare_sequences.py data.split="$split" data.length=201
done
pixi run python scripts/prepare_proteins.py 'proteins.steps=[validate]' proteins.registry_dir=metadata/rbp_registry
```

For the 111-protein FASTA use the archived lab copy or resolve from manifests with `scripts/prepare_proteins.py`
with `proteins.output_dir="$RNA_BENCHMARK_ROOT/protein_embedding_esm2raw/data"`.
Expected FASTA SHA-256 is `fbdb049622f5fd20ef953c4d89cd1a9b9b14edd495f2c1f0ef63793ec0e76b5f`.
The protein registry also covers proteins outside the 98-RBP eCLIP evaluation.

For retraining on public fold 256, run the following after setup. Skip training when using
the selected heads. Cache the fold proteins also for native pair evaluation.
The HydraRNA model needs the separate RNA state cache for pair-level work.

```bash
cd "$CORAL_REPO"
sbatch --wait jobs/cache_rna_fm_coral_proteins.sbatch
for model in dnabert2 rna_fm rinalmo_mega; do
  sbatch --wait jobs/train_frozen.sbatch "$model"
done
cd "$BENCH"
sbatch --wait scripts/slurm/cache_hydra_rna_states.sbatch
sbatch --wait scripts/slurm/train_coral_hydra_rna.sbatch
```

Compare `metrics.csv` under `$CORAL_STATE_ROOT/results` for the three overlay models
and `$RNA_BENCHMARK_ROOT/results/coral_hydra_rna` for HydraRNA with the four
[training histories](figures/01_validation_history.csv). Preserve the validation MCC selection rule.
The evaluation commands below use the published epochs. To evaluate a retrained checkpoint,
adjust the checkpoint paths and selected epoch first.

## Inference

Run the fold 2161 validation job for the released checkpoint. The eCLIP jobs require the
111-protein FASTA and 98 test files at each length. They create the state cache, then
write score files under `$CORAL_STATE_ROOT/results`. See [linear probing](#linear-probing)
for the independent 63-RBP benchmark.

```bash
cd "$CORAL_REPO"
sbatch --wait jobs/validate_released.sbatch
sbatch --wait jobs/cache_all_rbp_finetuned_esm2.sbatch
for model in dnabert2 rna_fm rinalmo_mega; do
  sbatch --wait jobs/predict_frozen.sbatch "$model"
done
for length in 101 201 401 801 1001; do
  WINDOW_LENGTH="$length" sbatch --wait jobs/predict_released.sbatch
done
cd "$BENCH"
```

For native context scoring, the following commands assume the released and frozen
predictions are already present. The RNA-FM and HydraRNA heads use their respective
selected epochs.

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

## Saved predictions

For the matched comparison, supply the five released `eclip_l*_test_attention_profiles/<RBP>/part-*.parquet`
trees, the three frozen `*_coral_eclip_l1001_test/<RBP>/scores.parquet` trees and test windows.
The scorer intersects finite scores by site ID, refuses an unexpected total, then aggregates
cell lines within protein. This step reads predictions only.

```bash
cd "$BENCH"
pixi run python analysis/rescore.py "$SEQUENCES_DIR" "$CORAL_STATE_ROOT/results" "$BENCH/generated/rescored"
```

For the other aggregation convention use the installed
overlay jobs below, which score saved predictions and retain per-RBP intervals.

```bash
cd "$CORAL_REPO"
for model in dnabert2 rna_fm rinalmo_mega; do
  sbatch --wait jobs/score_frozen.sbatch "$model"
done
sbatch --wait jobs/coral_eclip_length_classification_metrics.sbatch
cd "$BENCH"
```


## Linear probing

Use 201-nt HepG2 train, val and test windows from replicate 1 under
`$RNA_BENCHMARK_ROOT/sequences/L201/<RBP>/` and the corresponding split reports.
The frozen encoders supply the last-layer vector at the target token.
`src/probing/tokens.py` maps the actual site offset, including DNABERT-2 BPE spans.
The positional one-hot vector has 804 entries. All five probes use the same eligible
sites for an RBP. Standardization fits training rows only. Validation AUROC selects
the L2 logistic regression penalty. A fit must converge before scoring test.

The commands below describe the expensive rerun on Linux Slurm. Set the variables and install
the named environments in [Environment](#environment) first. No model work is needed for the archived analysis.

```bash
cd "$BENCH"
pixi run python scripts/probing/select_rbps.py
pixi run python scripts/probing/select_sites.py
for group in 0 1 2 3; do
  pixi run python scripts/probing/build_extension_sites.py --group "$group"
done
for model in dnabert2 rna_fm rinalmo_mega hydra_rna; do
  sbatch --wait scripts/slurm/probing/embed.sbatch "$model"
  for group in 0 1 2 3; do
    sbatch --wait scripts/slurm/probing/embed.sbatch "$model" --group "$group"
  done
done
sbatch --wait --array=0-74 scripts/slurm/probing/probe.sbatch
sbatch --wait --array=0-239 scripts/slurm/probing/probe.sbatch --extension
pixi run python scripts/probing/report.py --root "$RNA_BENCHMARK_ROOT/linear_probing"
```

`conf/probing/selected_rbps.txt` names the initial 15. The four groups in
`conf/probing/extension.yaml` cover the remaining 48. Each task uses one RBP and
one feature set. Configure local data and scratch in `conf/probing/config.yaml`
or set the environment variables described in the rerun guide. Choose a fresh root
for a new run. The selection task also writes to `results/probing/selection`
in the checkout. Pass `--overwrite` only to deliberately replace an earlier selection.
