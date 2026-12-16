# Optional reruns with external inputs

Use [the CPU instructions](../README.md) to reproduce the submission from a clean clone.
The commands below document the original cluster paths for examiners who have access.
Adapt scheduler directives, environment modules and scratch paths to the host. They run
substantial workloads. Use fresh writable directories to avoid reusing earlier shards.
The full GPU pipelines were not repeated for this release.

## Environment

Run from the repository root on Linux with Bash, Git LFS, Pixi, Conda and Slurm.
Replace the example paths with authorized copies. Preserve the exported variables
between steps. Each `sbatch --wait` example waits for its prerequisite outputs.

```bash
export BENCH="$PWD"
export RNA_BENCHMARK_ROOT=/path/to/rna_benchmark
export RNA_BENCHMARK_SCRATCH=/path/to/scratch
export RNA_BENCHMARK_EXTERNAL=/path/to/genomics
export BENCHMARK_WEIGHTS="$BENCH/checkpoints"
export CHECKPOINT_ROOT="$BENCHMARK_WEIGHTS"
export SEQUENCES_DIR="$RNA_BENCHMARK_ROOT/sequences"
export CORAL_WORKSPACE="$RNA_BENCHMARK_ROOT/overlay-work"
export CORAL_REPO="$CORAL_WORKSPACE/coral"
export CORAL_STATE_ROOT="$RNA_BENCHMARK_ROOT/CORAL"
export RBP_FASTA="$RNA_BENCHMARK_ROOT/protein_embedding_esm2raw/data/rbp_proteins_esm2_input.fasta"
mkdir -p "$CORAL_WORKSPACE" "$CORAL_STATE_ROOT" logs
pixi install --frozen
git lfs pull
sha256sum -c archive/checkpoints.sha256
```

The four selected checkpoints contain trained parameters. Upstream encoders, training folds and
token caches are separate. See [WEIGHTS.md](WEIGHTS.md) for revisions and paths.
The native pipeline uses an unmodified CORAL clone under `Models/Coral` and a HydraRNA
clone under `Models/HydraRNA`. Populate their weights, dictionaries and datasets as described
there. The external overlay uses a second clone under `CORAL_WORKSPACE`.
The native wrappers use named Conda environments. The overlay creates separate environments
under its workspace. Run from the benchmark root unless a command changes directories.

```bash
bash scripts/download_pretrained_weights.sh
conda env create -f envs/coral.yml
conda env create -f envs/coral-rna-fm.yml
sbatch --wait scripts/slurm/install_hydra_rna_env.sbatch
sbatch --wait scripts/slurm/verify_hydra_rna.sbatch
git clone https://github.com/MarioCatalano99/Coral.git "$CORAL_REPO"
git -C "$CORAL_REPO" checkout 2ad656c8b4cb85697920d9241c2baa43a7a39357
python external/coral_overlay/install_rna_fm_overlay.py --coral-repo "$CORAL_REPO"
cd "$CORAL_REPO"
sbatch --wait jobs/setup_coral_ubelix.sbatch
sbatch --wait jobs/setup_rna_fm_coral_ubelix.sbatch
sha256sum -c "$BENCH/archive/upstream.sha256"
cd "$BENCH"
```

Use the upstream v3 assets if a moving download differs from the checksums. The lab's
original CORAL dataset and checkpoint can also populate the unmodified clone.

## Data and training

Request the lab manifests, GFFs, region annotations, GRCh38.p14 FASTA with index and GENCODE v44
resources from the hosting lab. [DATA.md](DATA.md) gives the schema and reference versions.
For a raw reconstruction use [RBPKit](https://github.com/AI-for-RNA-Biology/rbpkit/tree/e93aef9b087de534f46739480b4eae177e50834f)
with its own locked environment, lab manifest paths and both [prepare configurations](../conf/rbpkit).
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

For the 111-protein FASTA use the archived lab copy or [resolve from manifests](INPUT_REGISTRY.md)
with `proteins.output_dir="$RNA_BENCHMARK_ROOT/protein_embedding_esm2raw/data"`.
Expected FASTA SHA-256 is `fbdb049622f5fd20ef953c4d89cd1a9b9b14edd495f2c1f0ef63793ec0e76b5f`.
The protein registry also covers proteins outside the 98-RBP eCLIP evaluation.

For retraining on public fold 256, run the following after setup. Skip training when using
the selected heads. Cache the fold proteins also for native pair evaluation.
The HydraRNA model needs the separate RNA state cache for pair-level work.

```bash
cd "$CORAL_REPO"
sbatch --wait jobs/cache_rna_fm_coral_proteins.sbatch
sbatch --wait jobs/train_frozen_dnabert2_coral.sbatch
sbatch --wait jobs/train_rna_fm_coral.sbatch
sbatch --wait jobs/train_frozen_rinalmo_mega_coral.sbatch
cd "$BENCH"
sbatch --wait scripts/slurm/cache_hydra_rna_states.sbatch
sbatch --wait scripts/slurm/train_coral_hydra_rna.sbatch
```

Compare `metrics.csv` under `$CORAL_STATE_ROOT/results` for the three overlay models
and `$RNA_BENCHMARK_ROOT/results/coral_hydra_rna` for HydraRNA with the four
[training histories](../archive/validation). Preserve the validation MCC selection rule.
The evaluation commands below use the published epochs. To evaluate a retrained checkpoint,
adjust the checkpoint paths and selected epoch first.

## Inference

Run the fold 2161 parity job for the released checkpoint. The eCLIP jobs require the
111-protein FASTA and 98 test files at each length. They create the state cache, then
write score files under `$CORAL_STATE_ROOT/results`. See [the probing guide](PROBING.md)
for the independent 63-RBP benchmark.

```bash
cd "$CORAL_REPO"
sbatch --wait jobs/coral_public_fold2161_inference_parity.sbatch
sbatch --wait jobs/cache_all_rbp_finetuned_esm2.sbatch
for model in frozen_dnabert2 rna_fm rinalmo_mega; do
  sbatch --wait "jobs/${model}_coral_eclip_inference.sbatch"
done
for length in 101 201 401 801 1001; do
  WINDOW_LENGTH="$length" sbatch --wait jobs/coral_eclip_attention_profiles.sbatch
done
cd "$BENCH"
```

For native context scoring, the following commands assume the released and frozen
predictions are already present. The RNA-FM and HydraRNA heads use their respective
selected epochs. [CORAL sections 9 and 10](CORAL.md) explain the saved states and
the same-site checks. [HydraRNA](HYDRARNA.md) describes the environment constraints.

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

For the other aggregation convention and the 201-nt attention summary use the installed
overlay jobs below, which score saved predictions and retain per-RBP intervals.

```bash
cd "$CORAL_REPO"
for model in frozen_dnabert2 rna_fm rinalmo_mega; do
  sbatch --wait "jobs/${model}_coral_eclip_classification_metrics.sbatch"
done
sbatch --wait jobs/coral_eclip_length_classification_metrics.sbatch
sbatch --wait jobs/coral_eclip_attention_localization.sbatch
cd "$BENCH"
```

Compare exported metric files against [transfer inputs](../archive/transfer). For context
use the two native comparison entry points after the score shards exist. For probing
use [report.py](../scripts/probing/report.py). These optional stages require authorized files.
The archived CSVs remain immutable throughout a rerun.
