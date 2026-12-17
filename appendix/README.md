# Appendix: supplementary analyses

Exploratory analyses that complement the main experiments. They read the main pipeline's
outputs. Nothing in `src/`, `scripts/`, `analysis/` or `tests/` imports from this folder, so it
can be removed without breaking the main workflow. Run every command from the repository root
in the pixi environment. None of them trains or re-runs a model.

| Folder | Content | Entry point |
|---|---|---|
| [`failure_analysis/`](failure_analysis/README.md) | Why the CORAL variants do not discriminate eCLIP sites: score agreement between runs, site features, similarity to CORAL's training data, pair-level contrasts (1,170,006 sites, eight runs) | `python appendix/failure_analysis/scripts/failure_analysis.py stage=<stage>` |
| [`heterogeneity/`](heterogeneity/README.md) | Why probe performance differs between RBPs: RBP-level covariates, prespecified confounders, embedding distances | `python appendix/heterogeneity/scripts/heterogeneity.py heterogeneity.stage=<stage>` |
| `motifs/` | 4-mer enrichment in positives over matched controls around the probe sites, with gene bootstrap and BH q-values | `python appendix/motifs/scripts/motifs.py` |

Each analysis writes only under `$RNA_BENCHMARK_ROOT/results/...` or the ignored
`appendix/*/results/`.

## Notes on the motif analysis

- The analysis is exploratory. The 4-mers are counted on the same training windows the probes
  were fitted on.
- It found a composition confound: positives are GC-richer than their matched controls in 60 of
  63 RBPs (+0.045 on average). The reason is that controls are matched on gene, region and
  centre nucleotide, but not on local composition. This limits how much of the embedding
  probes' gain over one-hot can be attributed to the representation itself.
