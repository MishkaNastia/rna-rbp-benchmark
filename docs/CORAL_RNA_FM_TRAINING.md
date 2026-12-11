# Reproducing frozen RNA-FM CORAL training

This benchmark repository vendors an overlay for an external checkout of the
[CORAL source repository](https://github.com/MarioCatalano99/Coral). The
overlay keeps the upstream CORAL training code intact and adds a separate,
frozen-RNA-FM workflow.

## Scope

The completed run used the public CORAL component-wise 60/80 fold 256. RNA-FM
and the protein trunk were frozen. RNA sequences were split into 1,001-nt
windows (stride 500), then window logits were normalized-log-sum-exp pooled to
one RNA--protein pair prediction. The trainable components were the RNA/protein
projections, cross-attention layers, pooler and classifier.

The frozen protein states come from the original CORAL LoRA-adapted ESM-2
checkpoint. This is not a comparison of two entirely raw pretrained trunks.

## Install the overlay

Clone CORAL separately, then install the files versioned in this repository:

```bash
git clone https://github.com/MarioCatalano99/Coral.git /path/to/coral
python scripts/misaac/coral/install_rna_fm_overlay.py --coral-repo /path/to/coral
```

The installer copies only new RNA-FM-specific files. It does not overwrite
`src/coral/model.py`, `scripts/train.py`, or the original CORAL environment.

## Ubelix jobs

The overlay expects the CORAL checkout at `$CORAL_REPO` (or a sibling named
`coral` under `$CORAL_WORKSPACE`). Set an output/cache location with
`CORAL_STATE_ROOT`; no private lab path is embedded in the jobs.

```bash
export CORAL_REPO=/path/to/coral
export CORAL_WORKSPACE=$(dirname "$CORAL_REPO")
export CORAL_STATE_ROOT=/path/to/coral-state
cd "$CORAL_REPO"
sbatch jobs/setup_rna_fm_coral_ubelix.sbatch
sbatch jobs/cache_rna_fm_coral_proteins.sbatch
sbatch jobs/train_rna_fm_coral.sbatch
```

The jobs default to `componentwise_splits_60_80`, fold `256`. Setup creates a
separate `coral-rna-fm` environment and downloads public CORAL resources.
Caching creates frozen ESM-2 token states for every protein in the selected
fold. Training writes one checkpoint per epoch.

## Released artifact

The validation-selected epoch-4 state, its `metrics.csv`, and its
`arguments.txt` are stored under:

```text
checkpoints/coral_rna_fm/componentwise_splits_60_80/fold_256/
results/coral_rna_fm/componentwise_splits_60_80/fold_256/
```

The checkpoint uses Git LFS. It contains only the trainable state dict; the
frozen RNA-FM and ESM-2 sources are recreated by the workflow above. Best
fold-256 validation metrics were accuracy `0.8032`, F1 `0.8198`, MCC `0.6170`.
They are validation-selected results from one fold, not a multi-fold or final
test claim.

SHA-256:

```text
epoch-4.pt      b0c65ca6767781bf6be0ada7b78c5167985bfc1d205b5e4cabeac151e5111d97
metrics.csv     b7e6e76572cdd5048993ecc65825af21a0cf14d4b1c63f10be8974dd36637d23
arguments.txt   60c0dfe8f145014c321eb46089cf8a745479db533ebe86a1b0b1855de2dcebfb
```
