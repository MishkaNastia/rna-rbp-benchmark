# Manuscript results: the consolidated quantitative reference

Every number the paper reports, recomputed from the artifact it came from and written to one
set of CSVs under [`tables/`](tables/). The manuscript is **not** the source of truth: where a
reported value disagrees with the artifact behind it, the artifact wins and the disagreement is
recorded. Nothing here edits the manuscript, retrains a model, re-runs inference, or writes into
another piece of work's output tree.

This is an appendix, not part of the pipeline: it sits outside the four retained experiments and
nothing in `src/`, `conf/`, `scripts/`, `tests/` or `figures/` imports from it. It imports
`src.analysis.statistics.testing` for the shared tests and intervals, so no statistic is
reimplemented here — the dependency runs appendix → pipeline only.

## Running it

From the repository root, in the pixi environment:

```bash
# every stage
python appendix/manuscript_results/scripts/manuscript_results.py

# one stage
python appendix/manuscript_results/scripts/manuscript_results.py manuscript_results.stage=dataset
```

On the cluster, or whenever the login node is loaded:

```bash
sbatch appendix/manuscript_results/slurm/manuscript_results.sbatch manuscript_results.stage=dataset
```

Everything is CPU and takes seconds to a few minutes. `dataset` needs `paths.clip_dir`;
`coral_validation` reads only tracked files under `figures/data/` and needs no storage root.

## Stages

| stage | reads | writes |
|---|---|---|
| `dataset` | rbpkit build reports, `${paths.clip_dir}/<protocol>_<cell_line>/<RBP>/rep<N>_report.json` | `tables/dataset/` |
| `coral_validation` | `figures/data/coral_validation/` (tracked) | `tables/coral_validation/` |

### `dataset`

Benchmark composition for the Methods: RBPs per cell line, positives and negatives, genes and
sites per partition, the region distribution, and rbpkit's negative-sampling parameters. Read
from the build reports rather than the parquet tables, because the reports are the artifact that
recorded the build, so they say what was built; it also costs 279 small JSON reads instead of
897 parquet files and needs no sequence data.

`sampling_parameters.csv` records `distinct_values` and `agrees_across_reports` per parameter
instead of one assumed value, because pooling the 140 experiments is only legitimate if they
were built alike.

### `coral_validation`

Figure 1: the released checkpoint and the four frozen-encoder variants.

**No significance test is computed, and the stage says why in its own output.** `n = 1` per
encoder (one fold, one seed, one run); the published epoch is selected on the same validation
split it is reported on; and the two panels are different folds (2161 for the released
checkpoint, 256 for all four frozen variants). The ten epochs of a run are one optimisation
trajectory measured ten times, **not** replicates, so `validation_across_epochs.csv` carries
`is_confidence_interval: False` and reports `sds_above_mean` — how far the published epoch sits
above its own trajectory — rather than an interval.

AUROC and AUPRC exist for the released checkpoint only, recomputed from its saved per-pair
scores. The four frozen variants saved per-epoch summaries with no scores, so their AUROC and
AUPRC are reported as **unrecoverable without re-running inference on `val.csv`**, not left
blank.

## What is not reconstructable

- **Full-benchmark zero-shot HydraRNA-CORAL AUROC and AUPRC do not exist.** HydraRNA appears
  only in the gene-length-restricted context experiment, in `checkpoints/coral_hydra_rna/` and
  in `linear_probing/*/hydra_rna_target`. There is no HydraRNA arm among the eight zero-shot
  runs, so any such figure would require new GPU inference.
- **Validation AUROC and AUPRC for the four frozen-encoder arms**, as above.

## Conventions

- Role labels only. The build reports contain a collaborator's cluster account in
  `run.reference.region_annotation_dir`; it is deliberately not exported, so no tracked CSV
  here carries a real name.
- Counts that disagree with `docs/DATA.md` or with an earlier audit are recomputed and both
  figures are recorded with their scope, rather than one being preferred silently.
- `tables/` and not `results/`: `.gitignore` excludes `/appendix/*/results/`, and these CSVs are
  the point of the task — they must be readable from a clone, without the storage root.
