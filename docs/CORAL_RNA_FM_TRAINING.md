# Frozen RNA-FM training

Follow the [full report workflow](../final_report/README.md) for the pinned upstream
checkout, cached inference patch, both environments, protein cache and training jobs.
The fold-256 RNA-FM run uses 1,001-nt windows, stride 500 and normalized log-sum-exp
pooling. The protein states come from the released LoRA-adapted ESM-2 model.

## Released artifact

The validation-selected epoch-4 state, its `metrics.csv`, and its
`arguments.txt` are stored under:

```text
checkpoints/coral_rna_fm/componentwise_splits_60_80/fold_256/
results/coral_rna_fm/componentwise_splits_60_80/fold_256/
```

The checkpoint uses Git LFS. It contains only the trainable state dict; the
frozen RNA-FM and ESM-2 sources are recreated by the linked workflow. Best
fold-256 validation metrics were accuracy `0.8032`, F1 `0.8198`, MCC `0.6170`.
They are validation-selected results from one fold, not a multi-fold or final
test claim.

SHA-256:

```text
epoch-4.pt      b0c65ca6767781bf6be0ada7b78c5167985bfc1d205b5e4cabeac151e5111d97
metrics.csv     b7e6e76572cdd5048993ecc65825af21a0cf14d4b1c63f10be8974dd36637d23
arguments.txt   60c0dfe8f145014c321eb46089cf8a745479db533ebe86a1b0b1855de2dcebfb
```
