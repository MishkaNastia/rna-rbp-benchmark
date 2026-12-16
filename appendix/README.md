# Appendix

The scientific work that is **not** one of the four experiments in the paper. It is kept, not
deleted: every analysis here was run, and several of them bound how the main results may be
read.

Nothing in `src/`, `conf/`, `scripts/`, `tests/` or `figures/` **imports** from this folder.
The code dependency runs one way only, so the whole appendix can be deleted without breaking
the pipeline or the tests.

One **data** dependency remains and is deliberate: `python scripts/make_figures.py
figures.stage=collect` reads the per-run metric tables under
`${paths.root}/results/failure_analysis/baseline/`, which `failure_analysis/`'s P2 stage wrote.
Those are the published numbers of figure 3, so they are read rather than recomputed.
`figures.stage=plot`, the step a reader runs, needs only the tracked CSVs in `figures/`.

| folder | what |
|---|---|
| [`failure_analysis/`](failure_analysis/README.md) | the five-stage analysis of *why* the CORAL variants do not discriminate: unify → baseline → similarity → site features → pairs, over 1,170,006 sites and eight runs. Own code, `conf/`, `scripts/`, `slurm/`, `tests/`, notebook 05 and `docs/CORAL_FAILURE.md` |
| [`heterogeneity/`](heterogeneity/README.md) | why discrimination differs between RBPs: ten stages producing tables T1–T11 and eight figures. Own code, `conf/`, `scripts/`, `tests/` |
| [`motifs/`](#motifs) | the 4-mer enrichment follow-up to the probes, and the GC-shift confound it found |
| [`coral_validation/`](coral_validation/README.md) | the first version of figure 1, built before it was promoted into `figures/`. Kept for its caveats; the live figure is `figures/fig1_coral_validation.png` |
| `length_report/` | a collaborator's independent report on the window-length ladder: per-RBP metrics at all five lengths, the paired contrasts and the fitted length relationship (`generated/*.csv`). It agrees with figure 3 and is the per-RBP evidence behind it |
| `notebooks/` | the four analysis notebooks the release no longer uses (dataset, pipeline demo, probing results, motifs). Not tracked: `*.ipynb` is ignored |
| `research_audit/` | the 2026-12-15 audit of the whole project: 52 experiments catalogued with their status, an evidence index, the methodology, the findings and the gaps. `_notes/`, `_PROGRESS.md` and the 54 MB probe sweep are not tracked. **Read the note below before this repository is shared outside the lab** |

> **`research_audit/` is an internal document.** Its reports are written for someone with
> filesystem access, so they quote absolute cluster paths. They were written while the people
> in this group were referred to by their cluster account; on 2026-12-16 every such reference was
> replaced with a role label — "collaborator A", "collaborator B", "collaborator C" and "the
> author" — which is all the science needs, and a legend at the head of each report says who is
> who. The untracked `_notes/` tree was not rewritten: its text still quotes accounts.

## Dropped on purpose

These were run and are **not** part of the release, by the decision of 2026-12-16:

- **Mean-pooled probe representations** (`*_mean`) and the **4-mer frequency baseline**: the
  paper keeps the four target-nucleotide embeddings and positional one-hot only. Their saved
  probes are under `<root>/linear_probing/_dropped/` (217 MB, 315 folders), not deleted.
- **Protein swapping, attention localisation, similarity to CORAL's training data, the
  negative-exclusion sensitivity and the composition work**: all inside `failure_analysis/`.
- **MuSIC and the collaborator probe suite**: never in this repository; catalogued in
  `research_audit/EXPERIMENT_INVENTORY.md` (threads T5 and T6).

## Motifs

The 4-mer enrichment follow-up to the probes: per RBP and 4-mer, log2 of its frequency in
positives over matched negatives in three zones, with a gene bootstrap and BH q-values, plus
positional profiles.

| path | what |
|---|---|
| `motifs/motifs.py` | the analysis |
| `motifs/conf/motifs.yaml` | its settings (k, zone width, FDR, offsets) |
| `motifs/scripts/motifs.py`, `motifs/slurm/motifs.sbatch` | entry point and job |
| `motifs/tests/test_motifs.py` | CPU tests, part of `pixi run check` |

```bash
python appendix/motifs/scripts/motifs.py      # writes <root>/linear_probing/appendix/motifs/
```

It imports `src.probing.report` for one helper (`rbp_seed`) — the allowed direction.

### Why it matters to the main result

- The analysis is **exploratory and circular**: the 4-mers are counted on the same train
  windows the probes were fitted on, from the same eCLIP experiment that produced the labels.
  It reports associations across 63 RBPs, not causes.
- Its main finding is a **confound, not a result**: the positives are GC-richer than their
  matched negatives in 60 of 63 RBPs (+0.045 on average), because the negatives are matched on
  gene, region and the centre nucleotide but not on local composition. That bounds how much of
  the +0.035 embedding advantage in figure 2 is representation and how much is composition. A
  GC-matched re-evaluation of the saved `predictions.parquet` would answer it directly and was
  never run.
- Its second question (does motif *concentration* explain difficulty?) came out with the
  opposite sign; it is kept as a record of a dead end.

## Re-running the other appendices

From the repository root, in the pixi environment:

```bash
python appendix/failure_analysis/scripts/failure_analysis.py stage=baseline
python appendix/heterogeneity/scripts/heterogeneity.py heterogeneity.stage=rbp_level
python appendix/coral_validation/plot.py
```

Each writes only under its own output folder (`<root>/results/...` or the gitignored
`appendix/*/results/`). None of them refits a model.
