# Validation comparison of the four CORAL RNA encoders

One figure: accuracy, F1 and MCC of the four CORAL variants on **CORAL's own validation fold**,
not on the eCLIP test sites. Built from the four training runs' saved `metrics.csv`; nothing is
retrained and no inference is rerun.

Moved here from the repository root (`figures/`) on 2026-12-16, to keep the analysis out of the
pipeline. Nothing in `src/`, `conf/` or `scripts/` imports from this folder.

| path | what |
|---|---|
| `plot.py` | reads `data/`, writes the table and the figure into `results/` |
| `data/metrics_<encoder>.csv` | copies of the four runs' `metrics.csv` (21 lines each) |
| `data/arguments_<encoder>.txt` | the training arguments of each run, for the comparability check below |
| `data/SHA256SUMS` | hashes of the copies, against the originals under `<root>` |
| `results/` | the figure and its plotting table (not tracked, rebuilt in seconds) |

## Re-running

From the repository root, in the pixi environment:

```bash
python appendix/coral_validation/plot.py
```

CPU only, no cluster access and no `RNA_BENCHMARK_ROOT`: the inputs are vendored here. It writes
`results/coral_validation_comparison.{csv,pdf,png,svg}` (PNG at 600 dpi).

## Where the numbers come from

`<root>` = `${RNA_BENCHMARK_ROOT}`, all under `componentwise_splits_60_80/fold_256/metrics.csv`:

| encoder | original |
|---|---|
| DNABERT-2 (frozen) | `<root>/CORAL/results/frozen_dnabert2_coral/…` |
| RNA-FM (frozen) | `<root>/CORAL/results/rna_fm_coral/…` |
| RiNALMo-mega (frozen) | `<root>/CORAL/results/frozen_rinalmo_mega_coral/…` |
| HydraRNA (frozen, full-length) | `<root>/results/coral_hydra_rna/…` |

The first three are the collaborator's runs and are byte-identical (up to line endings) to
`final_report/data/train_{dnabert2,rnafm,rinalmo}.csv`; the RNA-FM one is also copied in the
repository at `results/coral_rna_fm/…` (not tracked). HydraRNA is ours (`docs/HYDRARNA.md`).

In the vendored dumps the first three runs' absolute paths are written as `COLLAB_A/…` in
place of the producing collaborator's home directory; no hyperparameter was changed.

**Comparability.** The four `arguments_<encoder>.txt` differ only in the RNA backbone: all use
seed 42, lr 1e-5, 10 epochs, parent batch size 1, 5 % warm-up, fold 256 of
`componentwise_splits_60_80`, window 1001 / stride 500 and the same frozen ESM-2
(`facebook/esm2_t30_150M_UR50D`) protein-state cache. All four are scored on the same `val.csv`
(3,744 pairs, 1,872 positive, RNA- and protein-disjoint from `train.csv`). No test result is
involved.

## What the figure shows, and what it cannot

- **Each bar is one number**: the metric at that run's selected epoch, chosen by maximum
  validation MCC — epoch 3 for DNABERT-2 and HydraRNA, epoch 4 for RNA-FM and RiNALMo.
- **There is no distribution.** Each encoder is a single run on a single fold with a single
  seed, so there are no replicates and no error bars. The ten epochs in
  `results/coral_validation_comparison.csv` (`is_selected` marks the plotted rows) are a
  learning trajectory — validation F1 rises then falls as the head overfits — not repeated
  measurements, and must not be drawn as one.
- **No AUROC.** The training loop logs `loss, accuracy, f1, mcc` only and saves no per-pair
  validation scores, so AUROC cannot be computed from what is on disk. Getting it means
  re-scoring `val.csv` with the four selected checkpoints on a GPU (minutes each, in two
  environments); that would also give per-protein observations, the only honest route to a
  distribution figure. Not done.
- **`f1` is the positive-class F1**, not macro F1.
- **DNABERT-2 here is the frozen fold-256 arm, not the released CORAL checkpoint.** The released
  `coral-epoch-9` was trained on train + validation of `redundant_split` fold 1596 with nothing
  held out, so it has no comparable validation number. Its only scored validation fold is the
  inference-path parity run on fold 2161
  (`<root>/CORAL/results/public_componentwise_fold2161_final_checkpoint_parity/`, AUROC 0.9578,
  macro F1 0.9085), which is a sanity check of cached-vs-direct protein states, not a held-out
  estimate; it is deliberately **not** in this figure.

## Selected-epoch values

| encoder | epoch | accuracy | F1 | MCC |
|---|---:|---:|---:|---:|
| DNABERT-2 | 3 | 0.7877 | 0.8028 | 0.5822 |
| RNA-FM | 4 | 0.8032 | 0.8198 | 0.6170 |
| RiNALMo | 4 | 0.7682 | 0.7695 | 0.5364 |
| HydraRNA | 3 | 0.7543 | 0.7758 | 0.5182 |
