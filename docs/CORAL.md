# CORAL: released model, encoder substitution and sequence context

CORAL (Catalano et al., 2026) predicts whether a whole RNA and a protein interact. It is built
from DNABERT-2 and ESM-2, joined by cross-attention. This page covers the three CORAL
experiments:

1. the released checkpoint on its own benchmark and on eCLIP windows of 101–1,001 nt
2. retraining its interaction head on frozen DNABERT-2, RNA-FM, RiNALMo-mega and HydraRNA
   encoders
3. giving the encoder more sequence context than the scored window

The input data are described in [DATA.md](DATA.md), and the weights in
[CHECKPOINTS.md](CHECKPOINTS.md). How the saved outputs become the CSVs in `figures/` is in
[REPRODUCTION.md](REPRODUCTION.md).

## Setup: the CORAL overlay

The frozen-encoder workflows and cached inference are added to a separate clone of upstream
CORAL by [`external/coral_overlay/`](../external/coral_overlay). The original clone stays
unmodified. All jobs below run inside this overlay clone (`$CORAL_REPO`) unless they are under
`scripts/slurm/` of this repository.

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
cd "$BENCH"
```

The environments are `coral` and `coral-rna-fm` (see [REPRODUCTION.md](REPRODUCTION.md#environments)).

## 1. Released model

**On its own benchmark.** We used the checkpoint `coral-epoch-9` and the component-wise 60/80
folds from the authors' Zenodo records. The released model was scored on the public fold-2161
validation pairs in two ways: with the original protein tower, and with cached protein states.
This checks that the cached inference used below reproduces the original predictions.

**On eCLIP windows.** CORAL predicts at the level of whole RNA–protein pairs. To score sites,
each eCLIP window is paired with its RBP's protein, and the window-level interaction
probability is used as the site score.

- RNA side: CORAL's LoRA-adapted DNABERT-2.
- Protein side: token states of CORAL's LoRA-adapted ESM-2, cached once for the 111 RBPs with at
  most 1,024 residues.
- Windows of 101, 201, 401, 801 and 1,001 nt are scored separately. This is *windowing before
  embedding*: the encoder sees only the window.
- Metrics are computed per RBP × cell line on the 1,170,006 sites that every run scored. They
  are averaged over cell lines within each RBP, then over RBPs.

```bash
cd "$CORAL_REPO"
sbatch --wait jobs/validate_released.sbatch                        # fold-2161 check
sbatch --wait jobs/cache_all_rbp_finetuned_esm2.sbatch             # protein states of the 111 RBPs
for length in 101 201 401 801 1001; do WINDOW_LENGTH="$length" sbatch --wait jobs/predict_released.sbatch; done
cd "$BENCH"
pixi run python analysis/rescore.py "$SEQUENCES_DIR" "$CORAL_STATE_ROOT/results" generated/rescored
```

Predictions are written to
`$CORAL_STATE_ROOT/results/eclip_l<length>_test_attention_profiles/<RBP>/`.
`analysis/rescore.py` writes matched-site metrics to `generated/rescored/`.

## 2. Retraining with frozen RNA encoders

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

The arguments of the four runs are in [`conf/coral_runs/`](../conf/coral_runs). The selected
checkpoints are downloaded with `--experiment coral`, so the heads can be used without retraining.

```bash
# Using the published heads: eCLIP inference at 1,001 nt
export CHECKPOINT_ROOT="$RNA_BENCHMARK_ROOT/checkpoints"   # where download_weights.py puts them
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
with checkpoints `epoch-<N>.pt` and `metrics.csv`. The HydraRNA runs write to
`$RNA_BENCHMARK_ROOT/{checkpoints,results}/coral_hydra_rna/`. HydraRNA needs its own
environment, built with `sbatch scripts/slurm/install_hydra_rna_env.sbatch`.

## 3. Sequence context

| Strategy | Implementation |
|---|---|
| Windowing before embedding | released CORAL on windows of 101–1,001 nt (section 1); context and scored length change together |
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

Settings: [`conf/coral_rna_fm_context.yaml`](../conf/coral_rna_fm_context.yaml),
[`conf/coral_hydra_rna_context.yaml`](../conf/coral_hydra_rna_context.yaml).

## From outputs to result CSVs

`scripts/export_coral_results.py`, `analysis/rescore.py` and `scripts/export_context_results.py`
turn the run outputs above into the `01_*`, `03_*` and `04_*` CSVs in `figures/`. The exact
commands are listed in [REPRODUCTION.md](REPRODUCTION.md#level-2-input-csvs-from-saved-outputs).
