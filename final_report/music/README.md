# MuSIC: the numbers behind the report

Everything the report cites about MuSIC, as two flat CSVs plus the script that
draws the figure. Nothing here needs lab access or a GPU: `data/` is committed,
so a bare clone can rebuild the figure and check every number.

```bash
python scripts/vhohenesche/music/plot_per_rbp_heatmap.py
```

That writes `final_report/music/figs/per_rbp_metrics.png`, which is **not**
committed — the CSV is the source of truth and the figure is derived from it, so
the two can never drift apart.

## The three models

All three were trained on the same 201 nt windows and the same gene-grouped
split, and all three were scored on the same held-out set, so their numbers are
directly comparable. The only deliberate differences are the encoder readout and
the amount of training data.

| model | readout | windows per class per RBP | avg AUROC |
|---|---|---|---|
| `gpool 5k` | `gpool`, upstream MuSIC's | 5,000 | 0.6809 |
| `centre 5k` | `centre`, position-aware | 5,000 | 0.7631 |
| `centre 20k` | `centre`, position-aware | 20,000 | **0.7671** |

`gpool` averages the window's 201 positions into one vector *before* the
cross-attention, so the attention runs over the protein's residues alone and the
position of the site is gone by the time the protein is consulted. `centre`
keeps all 201 positions and reads the prediction from the centre one — the
position the label is actually about. That single change is worth +0.08 AUROC.

## Held-out set

515,398 windows over 63 RBPs, no gene shared with training. Classes are exactly
balanced within each RBP, so chance is 0.5 for every row of the figure. The test
split is **uncapped**, so RBPs contribute between 4,378 (GRWD1) and 13,226
(SFPQ) windows each; the 5,000 and 20,000 caps apply to training only.

## `data/headline.csv`

One row per model and variant (6 rows). Report `avg_auroc_over_rbps`, not
`auroc_pooled_all_windows`: the pooled figure throws every window into one pot,
where the large RBPs dominate, while the per-RBP average weights every RBP
equally — which is also what compares to one-model-per-RBP baselines.

`balanced_accuracy` and `f1_macro` are computed at a 0.5 threshold; `auroc` and
`auprc` are threshold-free. Calibrating the threshold moves the first two by
about 0.003, so it is not worth reporting as a result.

The `identity_control` variant is the same model scored with the protein
embeddings **permuted between RBPs** — each RBP keeps its index but receives
another protein's residues, padding mask included. It is the direct test of
whether representing RBP identity explicitly contributes anything:

| model | real | permuted | Δ |
|---|---|---|---|
| gpool 5k | 0.6809 | 0.6645 | +0.0165 |
| centre 5k | 0.7631 | 0.7636 | −0.0005 |
| centre 20k | 0.7671 | 0.7671 | +0.0001 |

The effect exists only under `gpool`. Under `gpool` the permutation also drives
the worst RBP to 0.2354, far below chance, so the protein embedding was actively
steering predictions there; under `centre` no such collapse happens. Once the
RNA pathway can use position, the protein branch stops contributing. These
numbers do not separate "the model learned to ignore the protein" from "the
model cannot use it": the residual connection around the cross-attention lets
the network drive its output to zero either way.

## `data/per_rbp.csv`

189 rows, one per model and RBP, with the four metrics that exist per RBP and
the window counts. `auroc_pooled_all_windows` has no per-RBP counterpart and is
therefore absent.

What the figure shows that the averages hide: the gain from `centre` is **not
uniform**. U2AF1 moves 0.657 → 0.799 and SMNDC1 0.639 → 0.757, while HNRNPM
barely moves (0.675 → 0.763 → 0.777) and SRSF9 is actually *worse* under
`centre 5k` (0.776) than under `gpool` (0.796) before `centre 20k` recovers it
to 0.848. The step from 5 k to 20 k is nearly invisible in AUROC but clear in
balanced accuracy, RBP by RBP: more data bought calibration, not ranking.

## Regenerating the tables

Only on a machine that has the lab's `results/` tree (git-ignored):

```bash
python final_report/music/make_tables.py
```

It reads the three `heldout_scores.json` files named at the top of that script
and rewrites both CSVs.
