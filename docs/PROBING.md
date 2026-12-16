# Linear probing of frozen RNA/DNA encoders (HepG2 eCLIP)

**Question.** Do frozen, unmasked final-layer embeddings of DNABERT-2, RNA-FM, HydraRNA and
RiNALMo-mega separate eCLIP crosslink sites from matched negatives in a linear probe? The
embedding of the target nucleotide (the crosslinked nucleotide's token) is compared with a
positional one-hot and a 4-mer frequency baseline. One L2 logistic regression per RBP and
feature set; results are per-RBP and mean test AUROC with 95 % confidence intervals.

**Data.** 15 HepG2 RBPs drawn at random from the 63 with replicate-1 windows in every split
(`numpy.random.default_rng(42)`, without replacement), later extended to all 63. The windows are
the 201-nt windows and gene-level splits of `src/data`: test from `<root>/sequences/L201`, train
and val from the same pipeline and settings at commit `a4f5082` (`conf/probing/config.yaml` names
both). The train and val sets were read from a collaborator's own directory, which is not under
`<root>` and is no longer recorded in the config: `paths.window_sets` now defaults to
`<root>/sequences_window_sets`, which does not exist yet, so a rerun of steps 1-4 needs that
setting pointed at a copy of the two splits or the splits regenerated with
`python scripts/prepare_sequences.py data.split=train` (and `data.split=val`).
`<root>` = `${RNA_BENCHMARK_ROOT}`, `<scratch>` = `${RNA_BENCHMARK_SCRATCH}` (deleted after 30
days).

## Steps and files

Code is in `src/probing/`, settings in `conf/probing/`, entry points in `scripts/probing/`, jobs
in `scripts/slurm/probing/` (each job's header gives its usage). Run from the repository root;
steps 1, 4 and 5 in the pixi environment, the embedding steps in their model's conda environment.

Steps 1-5 are the pipeline: step 5's evaluation is what produces the per-RBP table, the
aggregates, the intervals and the paired contrasts that figure 2 plots. The **4-mer motif
follow-up and both analysis notebooks** are in `appendix/` (`appendix/README.md`), and the
dependency runs one way: the appendix imports `src.probing`, never the reverse.

| step | code | settings | output |
|---|---|---|---|
| 1 sites | `selection.py`, `sites.py`, `select_sites.py` | `selection.yaml` | `<root>/linear_probing/sites/` |
| 2-3 embeddings | `embed.py`, `embed_hydra_rna.py`, `tokens.py`, `embed.py` | `embed.yaml` | `<scratch>/linear_probing/embeddings/<model>/target.npy`, `manifest.json` |
| 4 probes | `baselines.py`, `leakage.py`, `probe.py`, `probe.py` | `probe.yaml` | `<root>/linear_probing/results/<RBP>/<feature set>/` |
| 5 evaluation | `src/probing/report.py`, `scripts/probing/report.py` | `conf/probing/report.yaml` | `<root>/linear_probing/appendix/summary/` |
| 6 figure | `src/figures/`, `scripts/make_figures.py` | `conf/figures.yaml` | `figures/fig2_linear_probing.{png,csv}`, `figures/fig2_linear_probing_vs_onehot.png` |
| extension | `extension.py`, `build_extension_sites.py` | `extension.yaml` | `<root>/linear_probing/extension/`, `<scratch>/linear_probing/extension/`, `<root>/linear_probing/appendix/summary_all63/` |

## Step 1: the site table

`src/probing/sites.py` keeps the HepG2 replicate-1 rows of each split; the train/val files also
hold K562 rows, whose split was drawn separately. It stops if the three runs' settings differ, if
a source file changed since the windows were cut, if a row is not a 201-nt window with a 0/1 label
equal to `is_crosslinked`, if a site id repeats, or if an RBP's train, val and test share a gene.

It removes only windows with a letter other than A, C, G or T, for every model alike, and measures
class balance and the matching of negatives (gene × region × target nucleotide cells) before and
after. Windows whose exact sequence also occurs in an earlier split are kept: they are mostly
positives at a crosslink shared by two overlapping genes in different splits, and dropping them
would leave their matched negatives unpaired. They are counted per RBP and split in the `dup_*`
columns of `sites_report.csv`.

Outputs in `<root>/linear_probing/sites/`:

| file | content |
|---|---|
| `sites.parquet` | the kept windows, RBP by RBP, split by split (train, val, test); every model and baseline reads its rows in this order |
| `sites.csv.gz` | the columns the encoders need, for environments without pyarrow |
| `selection.json`, `selected_rbps.txt` | the draw (seed, method, eligible RBPs, draw order) and the 15 RBPs, one per line |
| `sites_report.csv` | per RBP and split: rows read, non-ACGT removals, kept, classes, identical windows within the split, and kept windows that repeat an earlier split's sequence |
| `sites_balance.csv` | per RBP and split, before and after: positive share, unbalanced matching cells, excess share, `disrupted` |
| `sources.csv`, `gene_overlaps.csv` | source hash checks; genes shared by two splits (all 0) |
| `manifest.json` | the table's content hash (`table_hash`), checks, input hashes, config, commit |

## Protocol (the same for every RBP)

- **Samples:** the site table's 201-nt windows (positives: crosslink sites; negatives: same gene,
  region and centre letter, at least 512 nt from any crosslink; split by gene 80/10/10).
- **Features:** final-layer vector at the site's token (`target`; for DNABERT-2 the BPE token
  holding the site, 1-32 nt), one feature set per encoder. The only baseline is positional
  one-hot (804). The mean-pooled sets and the 4-mer baseline (256) were part of earlier runs and
  were dropped on 2026-12-16; their saved probes are under `<root>/linear_probing/_dropped/`.
- **Probe:** z-score on train; `LogisticRegression(penalty="l2", solver="lbfgs")`; C from
  `10^-5 … 10^2` by validation AUROC (ties: smaller C), a best C at an edge extended one decade
  at a time down to `10^-8` / up to `10^5`; a selected fit that did not converge is refitted with
  10,000 iterations, and test is scored only for a converged fit; test is scored once, no refit
  on train + val.
- **Evaluation:** per-RBP test AUROC with a 95 % CI from 1,000 resamples of whole test genes
  (seed `[42, CRC-32(RBP)]`, shared by the RBP's feature sets); mean over RBPs with a t-interval;
  paired contrasts over RBPs (each embedding − one-hot; exploratory: encoder vs encoder) with
  t-tests, Holm within each family and Wilcoxon checks.
- **Leakage sensitivity:** test AUROC again without the test windows within 201 nt of a train
  window of the same RBP and strand (overlapping genes put the same sequence in both splits).

## The extension

The 48 HepG2 RBPs not drawn in step 1 are built and run exactly as the first 15, in 4 groups of
12 (one site table and one embedding job per model and group). The first 15's files are reused
as they are. `appendix/summary_all63/` reports all 63 and, separately, the first 15 and the other 48 (an
independent replication of the first 15's conclusions).

## Re-running

```bash
python scripts/probing/select_sites.py                                       # step 1
sbatch --qos=job_gpu_preemptable --partition=gpu-invest --requeue --open-mode=append \
    scripts/slurm/probing/embed.sbatch rna_fm --resume                        # one model
sbatch --array=0-89 scripts/slurm/probing/probe.sbatch                       # the 90 probes
sbatch scripts/slurm/probing/report.sbatch                                   # summary/
sbatch --array=0-3 scripts/slurm/probing/extension_sites.sbatch              # extension tables
sbatch ... scripts/slurm/probing/embed.sbatch dnabert2 --group 0 --resume    # extension embeddings
sbatch --array=0-287 scripts/slurm/probing/probe.sbatch --extension          # extension probes
sbatch scripts/slurm/probing/report.sbatch --all63                           # summary_all63/
```

A finished probe (`metrics.json`) is skipped; an embedding run resumes from `progress.json`.
The fitted probes themselves are not saved: each result folder holds `metrics.json`,
`predictions.parquet` and `sweep.csv` only.

## Results (2026-12-14; the feature sets were reduced to five on 2026-12-16)

All 315 probes (63 RBPs × 5 feature sets) converged. Full tables and figures:
`<root>/linear_probing/appendix/summary_all63/report.md` (all 63, plus the first 15 and the
other 48 separately); the first 15 alone: `<root>/linear_probing/appendix/summary/report.md`.
The same run also fitted a mean-pooled probe per encoder and a 4-mer frequency baseline; those
five feature sets were dropped from the release on 2026-12-16 and their probe folders moved to
`<root>/linear_probing/_dropped/`. Each kept feature set's mean over RBPs is unchanged by the
removal; the Holm p-values were recomputed over the five.

| feature set | mean test AUROC, 63 RBPs (95 % t-interval) | first 15 | other 48 |
|---|---|---|---|
| RNA-FM target | 0.790 (0.778–0.802) | 0.782 | 0.793 |
| RiNALMo-mega target | 0.786 (0.774–0.799) | 0.777 | 0.789 |
| HydraRNA target | 0.783 (0.770–0.795) | 0.774 | 0.785 |
| one-hot | 0.755 (0.741–0.769) | 0.738 | 0.760 |
| DNABERT-2 target | 0.742 (0.729–0.755) | 0.731 | 0.746 |

The same table, with every column the evaluation computes, is
`figures/fig2_linear_probing_summary.csv`; per RBP, `figures/fig2_linear_probing.csv`; the
contrasts, `figures/fig2_linear_probing_contrasts.csv`.

- The three RNA models' site vector beats the one-hot baseline by 0.028–0.035 (57–62 of 63
  RBPs). DNABERT-2 is below one-hot (−0.013).
- The first 15's conclusions replicate in the other 48; DNABERT-2 − one-hot becomes significant.
- Removing the test windows that share sequence with train changes mean AUROC by ≤ 0.0013.
- Differences between RBPs are larger than between feature sets. The last computed split was
  **82 % RBP / 13 % feature set over the ten feature sets of the original run**
  (`appendix/results/03_probing_results/variance_decomposition.csv`). It has **not** been
  recomputed over the five kept sets, and the figure-2 CSVs do not contain it; treat the
  proportions as indicative of the original run, not as a number of this release.
- Not tested: homology between train and test genes (about 29 % of test genes have a train
  homologue); a nonlinear sequence baseline; an untrained-encoder control.

`appendix/notebooks/03_probing_results.ipynb` reads these outputs and adds analyses the report
does not hold (variance decomposition, best feature set per RBP, RBP ranking, agreement between
feature sets, replication of the first 15 in the other 48, one RBP in detail, a leakage
round-trip check). It is archived, not part of the release, and has not been re-run since the
feature sets were reduced.

The 4-mer motif follow-up (`appendix/motifs/`, `<root>/linear_probing/appendix/motifs/`) is the
source of the one caveat that bounds the result above: the positives are GC-richer than their
matched negatives in 60 of 63 RBPs (+0.045 on average), because the negatives are matched on
gene, region and centre nucleotide but not on local composition, so every probe can use that
difference. The dropped 4-mer frequency baseline reached 0.722 (0.706–0.737); every embedding
beat it.

## Tests

```bash
pixi run -- ruff check src/probing appendix && pixi run -- pytest tests/probing appendix/motifs/tests
```

CPU only, no real data.
