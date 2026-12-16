# Sources and checks

The submission integrates the team repositories at the following immutable Git revisions.
The original branch histories remain available for attribution and comparison.

| Revision | Material retained |
|---|---|
| [66364b2](https://github.com/MishkaNastia/rna-rbp-benchmark/tree/66364b2) | Main branch, including the independent MuSIC and ProtT5 workflows |
| [5de6ea7](https://github.com/MishkaNastia/rna-rbp-benchmark/tree/5de6ea7) | Per-RBP preparation and verification, native models, probing, figure data, matched evaluation and context comparisons |
| [cab243b](https://github.com/MishkaNastia/rna-rbp-benchmark/tree/cab243b) | Protein registry, RBPKit configs, three LFS heads and the full-population evaluation |
| [a4f5082](https://github.com/MishkaNastia/rna-rbp-benchmark/tree/a4f5082) | Historical reference for the per-RBP sequence sets |

The CORAL overlay was identical at the two contributing tips. The single retained copy is
[external/coral_overlay](../external/coral_overlay), with its [license](../external/coral_overlay/CORAL_LICENSE).
The base version is [upstream CORAL](https://github.com/MarioCatalano99/Coral/tree/2ad656c8b4cb85697920d9241c2baa43a7a39357).

## Archived inputs

- **Validation** comes from `figures/data/coral_validation` and the released panel of
  `figures/fig1_coral_validation.csv` at 5de6ea7. The comparator uses fold 2161.
  `analysis/verify.py` checks all seven available released metrics against its pair scores.
  Files named `arguments_*.txt` are historical settings, including original paths.
- **Probing** joins the full-test columns of `figures/fig2_linear_probing.csv` to
  `figures/fig2_linear_probing_metrics.csv` by RBP, feature and window count.
  The four contrasts and bootstrap intervals come from `results/statistics/probing_contrasts.csv`
  where the reference is one-hot. The verifier checks the paired means and Wilcoxon tests.
- **Transfer** uses `figures/fig3_zero_shot_length_per_rbp.csv` at 5de6ea7, including
  exactly eight matched runs. The 140 cell-line observations per run are intermediate
  rows for combining scores. The supplementary inputs come from cab243b under
  `final_report/data`. Each file includes per-protein, macro and pooled values.
  `analysis/metrics.py` retains the point-metric functions from the team's
  `appendix/failure_analysis/metrics.py`. The matched scorer needs the original score
  files to verify the site intersection. Offline checks validate the published panel.
- **Context** uses the combined all-site rows of `figures/fig4_sequence_context*.csv`
  at 5de6ea7, restricted to the direct window and its matched slices. The original
  `metrics.csv` files for RNA-FM `eclip_context_l1001_test/HepG2_K562` and HydraRNA
  `eclip_context_test/{full_length,increasing_context_100k}` supply the paired per-unit
  values in `units.csv`. Only the all-site rows and required columns are included.
  The long-gene count is the sum of scored sites by RBP and cell line, 99,957.
  The verifier checks raw two-sided Wilcoxon p-values to relative tolerance 1e-5
  because CSV rounding can affect near-tied ranks. Holm families include the retained
  direct-window contrasts within each experiment and metric. Intervals and p-values
  refer to variation over proteins. The fixed-RBP interval columns describe a different
  source of variation from gene resampling.

The fourth LFS head came from the existing lab checkpoint at
`checkpoints/coral_hydra_rna/componentwise_splits_60_80/fold_256/epoch-3.pt`.
Its digest matches the one recorded in the team's 5de6ea7 weights guide.
[Checkpoint hashes](../archive/checkpoints.sha256) cover all four heads.
[Input hashes](../archive/SHA256SUMS) cover the offline CSVs, metadata and JSONs.
