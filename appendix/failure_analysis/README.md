# Failure-mode analysis of CORAL on the eCLIP test sites

Why some RBPs, encoders and sites score better than others. The analysis is exploratory: it
reports associations on the available eCLIP annotations, not causes, and runs no model (CPU
only). It is built in stages, each approved before the next; this page grows with each stage.

Moved from `src/failure_analysis/`, `conf/`, `scripts/`, `tests/`, `notebooks/` and `docs/` into
this folder on 2026-12-16 to keep it out of the pipeline; nothing was recomputed. Run every
command from the repo root. The move changed the code stamps recorded with the per-RBP results,
so a resumed run recomputes them rather than reusing them.

| path | what |
|---|---|
| `*.py` | the package `appendix.failure_analysis` (one module per stage and its combine step) |
| `conf/failure_analysis.yaml` | the settings; `paths` and `data` come from the main `conf/` on Hydra's search path |
| `scripts/failure_analysis.py` | the entry point (`stage=...`) |
| `slurm/` | the jobs, one per stage and step |
| `tests/` | CPU-only tests, part of `pixi run check` |
| `notebooks/05_coral_failure_and_context.ipynb` | the headline numbers and the context experiments; its tables and figures go to `results/` (not tracked) |
| `docs/CORAL_FAILURE.md` | the earlier read-only investigation of why the released CORAL is non-discriminative |

## Setup

- Settings: `appendix/failure_analysis/conf/failure_analysis.yaml` (`unify:`: the arms, lengths and common subsets). The
  paths (`paths.failure_analysis_dir`, one score folder per arm, `paths.gencode_gtf`) live in
  `conf/paths/default.yaml`.
- Environment: the repository environment; the sbatch scripts activate pixi as
  `scripts/slurm/verify_sequences.sbatch` does.
- In a notebook: `from appendix.failure_analysis import CONF_DIR; from src.config import load_config;
  cfg = load_config("failure_analysis", config_dir=CONF_DIR)`.

## Stage 1: the scores of every run on the same sites (`appendix/failure_analysis/unify.py`)

### Running it

```bash
sbatch appendix/failure_analysis/slurm/unify_predictions.sbatch                       # one array task per RBP (0-97)
sbatch --dependency=afterok:<array job id> appendix/failure_analysis/slurm/unify_predictions_combine.sbatch
python appendix/failure_analysis/scripts/failure_analysis.py stage=unify unify.step=all unify.workers=4   # without SLURM (tests, small sets)
```

Cost (2026-12-12): array of 98 tasks, 6-24 s each, under 1 GB; combine about 1.5 min, 16 GB
requested. An RBP is skipped while its `complete.json` records the same settings (the scoring
keys of `unify.arms`, lengths, subsets, schema version) and the same size and modification
time of its inputs; `unify.overwrite=true` redoes it. `combine` refuses to run until every RBP
is finished with the current settings and inputs.

### Runs

A run is one arm scored at one window length; its id is `<arm>_l<length>`.

| arm | encoder | training set | epoch | lengths |
| --- | --- | --- | --- | --- |
| `pretrained_dnabert2` | DNABERT-2, LoRA (the released CORAL) | `redundant_split` fold 1596, train + val | last of 10, no held-out set | 101, 201, 401, 801, 1001 |
| `frozen_dnabert2` | DNABERT-2, frozen | `componentwise_splits_60_80` fold 256, train | best validation MCC | 1001 |
| `frozen_rna_fm` | RNA-FM, frozen | same | same | 1001 |
| `frozen_rinalmo` | RiNALMo-mega, frozen | same | same | 1001 |

The three frozen arms share every training argument except the backbone and the selected
epoch, so they compare encoders. The pretrained arm differs in training set and tuning, so it
is a reference, not an encoder control. It saved only the probability; its margin is
`log(p / (1 - p))`, which equals logit 1 minus logit 0 and ranks sites as the probability does.
HydraRNA and the RNA-FM context arms are not included yet.

### Identifiers

- `site_id`: SHA-256 of gene, position, coordinates, strand, RBP, cell line, replicate and
  split (`src/data/identifiers.py`). It is the same at every length and identifies the
  observation, not its window.
- A window is a site at one length: `(site_id, length)`.
- Scores are joined on `site_id`, never on row order. Whether a run kept the prepared row order
  is recorded for information only.

### Statuses

Each site gets one status per run, `status_<run>` in `sites.parquet`: the first that applies of

| status | meaning |
| --- | --- |
| `not_prepared` | the site is not in the prepared set of the run's length (gene shorter than the window) |
| `missing` | prepared, but the run did not score it |
| `label_mismatch` | the run's label (or `is_crosslinked`) differs from the prepared one |
| `sequence_mismatch` | the run's window sequence differs from the prepared one |
| `metadata_mismatch` | a site column the run saved (gene, coordinates, region, cell line, replicate, split, window position) differs |
| `nonfinite` | probability or margin not finite, or probability outside [0, 1] |
| `valid` | none of the above |

Scored sites that are not in the prepared set are counted as `extra` in `coverage.csv`; they
appear in no table. A duplicated `site_id`, missing run files or prepared sets that disagree
across lengths stop the run (`UnifyError`) instead of becoming a status.

### Common subsets

`in_<subset>` is true when the site is valid in every run of `unify.subsets.<subset>`:

| subset | runs |
| --- | --- |
| `frozen_l1001` | the three frozen arms |
| `arms_l1001` | the three frozen arms and `pretrained_dnabert2_l1001` |
| `pretrained_lengths` | `pretrained_dnabert2` at the five lengths |
| `all_runs` | all eight runs |

Compare runs only within a subset: then every run is scored on the same sites.
`subsets.csv` gives the sites kept per subset, cell line and label; `exclusions.csv` gives
why the others were excluded.

### Match cells

rbpkit drew negatives per cell (cell line, RBP, replicate, gene, region, centre base): as many
as the cell has positives, without pairing them to positives (rbpkit `kit.py`). So no positive
has a negative of its own. The columns describe each site's cell:

- `match_cell`: `cell_line|RBP|replicate|gene_id|region|centre_base`;
- `match_cell_size`, `match_cell_positives`, `match_cell_balanced` (positives = negatives);
- `unambiguous_pair`: a balanced cell of two sites, the only case with a single possible pair.

Within-cell comparisons (stage 3) use these; a pairing beyond them would be our choice, not
rbpkit's.

### Tables

In `<paths.failure_analysis_dir>/unify/`:

| file | one row per | columns |
| --- | --- | --- |
| `sites.parquet` | site (union over lengths) | `site_id`, `gene_id`, `gene_name`, `gene_type` (GENCODE v44), `pos_col`, `chrom_col`, `start_col`, `end_col`, `strand_col`, `region_col`, `RBP`, `cell_line`, `replicate`, `split`, `label`, `centre_base`, `status_<run>`, `in_<subset>`, the match-cell columns |
| `windows.parquet` | site and prepared length | `site_id`, `length`, `clip_index`, `window` (radius), `shifted` (`clip_index != window`: moved inwards at a gene end), `n_bases` (count of `N`) |
| `predictions.parquet` | run and scored site | `site_id`, `run`, `arm`, `length`, `probability` (class 1), `margin`, `prediction`, `valid` |
| `runs.csv` | run | arm description, training split, fold and files, epoch selection, run metadata (encoders, window, protein cache), checkpoint path, size and SHA-256, epoch and its validation metrics, status counts, predicted-positive fraction |
| `coverage.csv` | RBP, cell line and run | status counts, `extra`, predicted positives, `prediction_rule_mismatch` |
| `checks.csv` | integrity check | `check`, `passed` (empty: information only), `value` |
| `subsets.csv` | subset, cell line and label | `sites`, `in_subset`, `excluded` |
| `exclusions.csv` | subset, run and status | `sites` (a site counts once per run it fails in) |
| `report.md`, `metadata.json` | | summary of the above; commit, time, counts |

`rbps/<RBP>/` holds the per-RBP pieces with `runs.json` (run metadata and alignment flags) and
`complete.json` (settings and input fingerprints). Window sequences are not copied: they are in
the prepared sets (`paths.rbp_sequences_dir` at each length), found by `site_id`.

### Loading

```python
from src.config import load_config
from appendix.failure_analysis.unify import load_predictions, load_sites

cfg = load_config("failure_analysis")
sites = load_sites(cfg, columns=["RBP", "label", "region_col"], subset="frozen_l1001")
margins = load_predictions(cfg, subset="frozen_l1001", wide="margin")  # site_id x run
```

`load_predictions` returns valid predictions only unless `valid_only=False`.

### Known gaps in the inputs

- At 801 and 1001 nt, 2 and 4 sites are not prepared: their genes are shorter than the window.
- `pretrained_dnabert2_l1001` did not score 14 prepared negatives (FAM20C, SHANK2,
  ENSG00000228463). Each window is 41-50 % `N` (414-497 `N`, one assembly gap). The `N` count
  separates them exactly: of the 140 windows of 1001 nt that hold `N`, every one with 414 or
  more is missing and every one with 387 or fewer was scored. The run records
  `rna_max_position_embeddings: 512`, so the likely cause is that these windows exceed
  DNABERT-2's 512 tokens and were skipped. Not checked with the tokenizer. They are `missing`
  and left out of the subsets that include that run.
- Windows of at least 10 % `N` are all negatives at every length (54 at 1001 nt); of the 140
  windows of 1001 nt with any `N`, 10 are positives. Reads cannot map to `N`, so crosslinks do
  not fall there. Too few windows to move any metric, but a label cue in principle.
- No transcript id: a site is defined on the gene span (rbpkit's `exon_coordinates` are the
  union over transcripts). Transcripts are assigned in stage 4.

## P2: baseline performance, matched discrimination and class-specific errors (`appendix/failure_analysis/baseline.py`, `baseline_combine.py`)

Stages 2 and 3 and the class-specific stage, in one pass over the stage-1 tables. No model is
run; the labels are the eCLIP annotation throughout (a negative is an annotated negative, see
below).

### Running it

```bash
python appendix/failure_analysis/scripts/failure_analysis.py stage=baseline baseline.step=rbps baseline.rbp_index=0 --cfg job --resolve
sbatch appendix/failure_analysis/slurm/failure_baseline.sbatch                       # one array task per RBP (0-97)
sbatch --dependency=afterok:<array job id> appendix/failure_analysis/slurm/failure_baseline_combine.sbatch
```

Settings: `baseline:` in `appendix/failure_analysis/conf/failure_analysis.yaml`. Each array task reads its RBP's own
stage-1 tables (`unify/rbps/<RBP>/predictions.parquet`, `windows.parquet`, which the combined
tables concatenate unchanged) and the combined `sites.parquet` (gene names and types). An RBP
is skipped while its `complete.json` records the same settings, the same code (SHA-256 of
`baseline.py`, `metrics.py`, `unify.py`, taken by the package `__init__` before any of them is
compiled, so code edited during an import or a run is not stamped on results of the code
loaded before), the same inputs and the
same gene weights (SHA-256 of the gene universe and the weight matrix); `combine` refuses to
run until every RBP is finished with all four, so no table mixes code versions or bootstrap
draws. The combine step reads the same per-RBP stage-1 score files as the tasks (pooled
metrics, histograms, ECDFs), never the combined stage-1 table, so a stage-1 rerun of one RBP
without its combine cannot split the snapshot; it also reads `paths.gencode_gtf` (transcript
check) and stage 1's `runs.csv`. Combine-only settings (`confidence`, `fdr`, `collapse`,
`equivalence`, `min_rate_change`, `min_rbps`, `histogram_bins`, `ecdf_points`, `figures`) are
not in the per-RBP settings hash. Cost at 1000 replicates: the
largest RBP (LARP7, 24,008 sites, 2 experiments x 8 runs) takes 2.5 min and 0.7 GB on one
epyc2 core, hence 2 GB and 10 min per array task.

### Population and bootstrap

- Population: `baseline.subset` (`all_runs`: the 1,170,006 sites every run scored, so every run
  is scored on the same sites). The frozen runs are also scored on `frozen_l1001` (14 more
  sites; `sensitivity.csv`).
- Experiment: one RBP in one cell line (140: HepG2 63, K562 77; 98 RBPs).
- Intervals: gene-level Poisson bootstrap. One seeded matrix of gene weights
  (`baseline.resamples` x every gene of stage 1) is shared by every experiment, run and level,
  so differences between runs are paired and genes shared between experiments stay correlated.
  The target is genes as a sample whose effects are shared across RBPs. Percentile intervals
  (95 % and 90 %). The combine step writes the matrix once, with its gene ids, to
  `gene_weights.npz` (hash in `metadata.json`), so later stages reuse the same draw rather than
  regenerate it (NumPy does not promise the same random stream across versions).
- Tests: two-sided normal approximation with the bootstrap SE, BH within a run (or comparison)
  and metric over the 140 experiments. Not computed where the SE is 0, and for thresholded
  metrics where a run is collapsed (fraction predicted positive below `baseline.collapse` or
  above 1 minus it): rates near 0 or 1 have degenerate bootstrap distributions.
- Means over RBPs count each RBP once (mean of its cell lines). Two intervals: genes resampled
  for these RBPs (`fixed_low`/`fixed_high`: "on these RBPs and their genes") and a t interval
  over RBPs with the Wilcoxon test (`rbps_low`/`rbps_high`: "for RBPs like these"). Claims
  about encoders use the second; each arm is one trained checkpoint, so training variability is
  in neither. For feature strata the t interval and the test need `baseline.min_rbps` (10)
  RBPs with a value; below that they are NaN (with 2 or 3 RBPs a t interval spans several
  units) and the figures leave the stratum out.

### Metrics

- Ranking: AUROC, AUPRC (scikit-learn's step definition with ties), and the rank-based class
  measures `top_decile_precision` (share of positives among the 10 % highest scores of the run
  in the experiment) and `bottom_decile_npv` (share of negatives among the 10 % lowest); both
  are 0.5 without discrimination and use a predefined, label-free cut. The 10 % sets are
  re-estimated in every replicate, and a block of tied scores cut by a set's edge enters by the
  fraction that fills the set (its expected share under random tie-breaking), so a set holds
  exactly 10 % however many scores tie (`rank_tie_low`, `rank_tie_high`: the share of the
  experiment's sites in that block).
- Ties: the frozen arms' margins are bfloat16 values (median distinct margins per experiment:
  474 frozen DNABERT-2, 827 RiNALMo, 1,022 RNA-FM, against about 8,200 for the released model;
  the frozen DNABERT-2 run has up to 12 % tied positive-negative pairs in an experiment, and up
  to 11 % of an experiment's sites in the tie block at the top-decile edge). Every rank measure
  counts a tie 1/2; `tied_global`, `tied_cell`, `tied_pair` (tied positive-negative pairs) and
  `modal_tie_share` (sites at the most common margin) report how often.
- At the original rule (probability >= 0.5, margin >= 0; a margin of exactly 0 counts as
  positive, as in stage 1's predictions: `zero_margin_sites`, `prediction_rule_mismatch` = 0):
  TPR, TNR, FPR, FNR, PPV, NPV, F1 of
  each class, macro-F1, balanced accuracy, MCC, fraction predicted positive `f`. Undefined
  precisions and MCC are NaN, not 0. Accuracy is left out: with as many positives as negatives
  it equals the balanced accuracy.
- Identity: every experiment (and every gene) has as many positives as negatives, so
  FNR - FPR = 1 - 2f, TPR = BA + (f - 1/2) and TNR = BA - (f - 1/2). Which class collects the
  errors at the original rule is where that rule cuts the scores, not a class-specific failure;
  `error_balance` in `metrics.csv` is labelled accordingly.
- Calibration: `calibration_offset` (logistic recalibration of the label on the margin with the
  slope held at 1: 0 if calibrated in the large) and `calibration_slope` (1: well spread). The
  offset solves a monotone score equation by Newton steps kept strictly inside a shrinking
  bracket, bisecting when a step would leave it or land on its edge (plain Newton from 0
  diverges when the margins lie far from 0); the free fit halves Newton steps until the
  likelihood does not fall and is attempted only where a finite fit exists (the classes
  overlap both ways: some positive scored below some negative and some above; otherwise the
  data are separated or the margin is constant); both start each replicate from the
  unit-weight fit and pool sites with equal margins. A replicate without a finite fit is NaN
  and counted in `calibration_undefined` (0 of 2.24 million on the real data). Brier mixes calibration and
  discrimination; it is an overall score only.
- Scores: mean, SD, quartiles and median of the probability and the margin per class, with
  intervals (inverted-CDF quantiles, the same definition in `distributions.csv` and in the
  replicates); `histograms.parquet` (run-wide bins, for pooled densities) and `ecdf.parquet`
  (per experiment, the empirical CDF at 101 probabilities, exact with ties) for the shapes.
- High-confidence errors, both predefined: absolute (negatives with p >= 0.9, positives with
  p <= 0.1; depends on each run's probability scale) and rank (negatives in the top 10 %,
  positives in the bottom 10 % of the run's scores in the experiment).

### Matched discrimination (stage 3)

rbpkit's cells hold positives and negatives of one gene, region and centre base, without a
pairing. Concordance at a level pairs a positive only with negatives of its stratum:
`global` (the AUROC), `region`, `gene`, `gene_region`, `cell` (primary) and `pair` (cells of one
positive and one negative). The primary value counts every positive once: the mean over
positives of the share of its stratum's negatives scored below it (ties 1/2), i.e. the ranking
accuracy of a positive against a random negative of its stratum. In a two-site cell this is
the matched-pair ranking accuracy. `concordance_<level>_pairs` pools every positive-negative
pair instead; there a cell weighs positives x negatives, so a few large cells dominate (the
concentration columns `effective_strata_*`, `effective_genes_*`, `top_gene_share_*` show how
much). Strata within one gene are resampled as copies of the gene.

The matched outcome at the original rule: for all cells, a positive with a random negative of
its cell (`cell_both_right`, `cell_positive_only`, `cell_negative_only`, `cell_both_wrong`, each
positive once); for two-site cells, the pair itself (`pair_*`), with the association of the two
members' outcomes (`pair_log_odds_ratio`, `pair_both_right_excess` against the pairs' own TPR
and TNR, per experiment, never pooled). A two-site cell counts only if both its sites are in
the population (`broken_pairs`). In `all_runs`: 276,346 cells, 174,264 two-site cells with
both sites in the population (1 broken by the subset), and 3,845,390 within-cell
positive-negative pairs per run.

`verification.csv` checks the cells: no cell's sites differ in gene, RBP, cell line,
replicate, region, centre base, chromosome or strand; the share of two-site cells (and of all
cells) whose sites lie in one common GENCODE transcript span, and in the same exon or intron
of one transcript. `distances.csv`: genomic distance within two-site cells and from each
negative to the nearest evaluated positive of its cell and of its experiment.

### Comparisons between runs

`baseline.comparisons`: the encoders (frozen arms: same fold, head and recipe), training
(released CORAL vs frozen DNABERT-2 at 1001 nt) and window lengths (released CORAL). Per
experiment, `categories.csv` splits what changed into identifiable pieces:

- `ranking_change` (AUROC) and `cell_ranking_change` (within-cell concordance): `better` /
  `worse` (BH q < `baseline.fdr`), `equivalent` (90 % interval within +/- `baseline.equivalence`,
  two one-sided tests) or `inconclusive`;
- `location_change`: the fraction predicted positive moved (significant and at least
  `baseline.min_rate_change`);
- `class_change`: how TPR and TNR moved at the original rule (dTPR = dBA + df,
  dTNR = dBA - df);
- `category`: `ranking better`, `ranking worse`, `calibration or threshold shift only` (AUROC
  equivalent, location changed), `no change`, `inconclusive`;
- the class-wise changes of the mean probability, their common part (`delta_mean_probability`)
  and their difference (`idi`), and the calibration changes.

Thresholded metrics are not compared where either run is collapsed.

### Errors by feature

For the features available from stage 1 (`FEATURES` in `baseline.py`; later stages add theirs to
the same code), per run, experiment and stratum: counts of TP, FN, TN, FP, TPR, TNR, fraction
predicted positive, AUROC and within-cell concordance among the stratum's sites, and the mean
margin and probability per class, with intervals from the first `baseline.strata.resamples`
replicates (a class's metric needs `baseline.strata.min_sites` sites of the class from at
least `baseline.strata.min_genes` genes; with fewer genes the gene bootstrap leaves the stratum
empty or nearly so in many replicates).

| feature | strata |
| --- | --- |
| `region` | rbpkit region of the site |
| `centre_base` | base at the site |
| `gene_type` | protein_coding, lncRNA, other |
| `cell_size` | population sites of the rbpkit cell (`baseline.strata.bins.cell_size`; a subset can break a stage-1 cell) |
| `gene_sites` | population sites of the experiment in the gene |
| `nearest_positive` | nt to the nearest other evaluated positive of the experiment on the same strand (`none` if there is none) |
| `shifted` | the window was moved inwards at a gene end (at the run's length) |
| `n_content` | the window holds an `N` |
| `positives_in_window` | other evaluated positives of the experiment inside the window (same gene) |

`strata_summary.csv` gives the mean over RBPs per stratum and the contrast with the feature's
largest stratum (label-free reference), within experiments, with the Wilcoxon test over RBPs
and BH within the metric. A TPR contrast compares true positives with false negatives, a TNR
contrast true negatives with false positives. `feature_outcomes.csv` gives the composition of
the TP, FN, TN and FP groups by stratum (pooled). `nearest_positive` and
`positives_in_window` differ between the classes by construction: no negative lies within
512 nt of an evaluated positive of its experiment (the closest is 513 nt, `distances.csv`).
A centred window reaches (length - 1) / 2 nt to each side, so a negative's window can hold
another positive only where it was shifted at a gene end: 688 negatives at 1001 nt and 260
at 801 nt, all in shifted windows, none at 401 nt or less (checked on the real data;
`report.md` states the counts from `strata.csv`). Their strata hold different kinds of
positives and negatives, so compare their within-class contrasts (TPR, TNR), not AUROC or
concordance across strata.

### Tables and figures

In `<paths.failure_analysis_dir>/baseline/`; the list with one line per file is at the end of
`report.md`. Per-experiment tables: `metrics.csv` (one row per run and experiment; flags
`collapsed`, `collapsed_ci` (the whole interval of f beyond the cut), `near_constant_probability`,
`near_constant_relative`, `threshold_pattern`, `ranking`, `cell_ranking`, `error_balance`; a
direction also counts where the bootstrap SE is 0 and the value is off the null, e.g. f = 0
with no positive prediction at all), `intervals.csv`, `comparisons.csv`,
`categories.csv`, `strata.csv`. Means over RBPs: `summary.csv` (`kind` run or difference,
`group` all, HepG2 or K562), `strata_summary.csv`. Per site: `site_outcomes.parquet` (outcome,
`high_confidence_error`, `rank_error`, the site's within-cell and within-gene concordance);
per two-site cell: `pairs.parquet`. `rbps/<RBP>/` holds the per-RBP files and their replicates.

Figures (`figures/`, PNG and PDF): AUROC, within-cell concordance, sensitivity and specificity
per experiment and encoder (heatmaps; a dot marks BH q < 0.05 against 0.5), AUROC by window
length, forest plots, pooled score densities, per-experiment empirical CDFs of the margin
(each panel on its own experiment's 1-99 % range) and of the probability (on [0, 1]),
confusion matrices,
concordance by level, `error_decomposition` (f against balanced accuracy), `class_changes`
(dTPR against dTNR per comparison), standardised score differences of the two-site pairs, the
length trend, and sensitivity, specificity and within-cell concordance by feature (only strata
with the metric in at least `baseline.min_rbps` RBPs). Each figure's note sits below its
measured extent (`figures._finish`), so it never overlaps tick labels; the figures are drawn
on `matplotlib.figure.Figure` objects without pyplot.

### Limits

- HydraRNA is not included (its context experiment covers 113k sites selected on gene length;
  it needs its own stage-1 reader and common subset).
- No validation-selected threshold: no arm saved validation predictions.
- The frozen arms stored margins in bfloat16: ties are frequent and count 1/2 (`tied_global`,
  `tied_cell`, `tied_pair`). A design-review simulation (rounding the released model's margins
  to the frozen arms' grid) moved AUROC by at most 0.001; it is not part of the pipeline.
- Each arm is one checkpoint; per-experiment differences are between checkpoints.


## P3: similarity to CORAL's supervised training data (stage 5; `appendix/failure_analysis/training.py`, `similarity.py`, `similarity_sites.py`, `similarity_combine.py`)

Every checkpoint is compared with the training subset it was fitted on, never with the whole
CORAL dataset: the released model (`pretrained_dnabert2`) with redundant fold 1596, train +
val (50,404 pairs, 25,202 positive; 7,281 RNA sequences, 3,087 protein sequences), the three
frozen-encoder heads with component-wise fold 256, train (24,100 pairs; 3,356 RNAs, 1,803
proteins). The files and their SHA-256 are in `similarity/training/manifest.json`
(`unify.arms.<arm>.training` names them). Sequences are compared after cleaning (upper case,
U to T, other letters to N for RNA) by a 16-hex SHA-1 key, so the same sequence under two ids
counts once.

### Running it

```bash
sbatch appendix/failure_analysis/slurm/failure_similarity_prepare.sbatch     # training tables, BLAST databases, proteins, genes
sbatch appendix/failure_analysis/slurm/failure_similarity_search.sbatch      # BLASTN of the genes, array 0-99 (one chunk each)
sbatch appendix/failure_analysis/slurm/failure_similarity_sites.sbatch       # site features, array 0-97 (one RBP each)
sbatch appendix/failure_analysis/slurm/failure_features.sbatch               # strata and statistics, array 0-97
sbatch appendix/failure_analysis/slurm/failure_features_combine.sbatch
sbatch appendix/failure_analysis/slurm/failure_similarity_combine.sbatch     # per-RBP tables, correlations, report
```

Settings: `similarity:` and `features:` in `appendix/failure_analysis/conf/failure_analysis.yaml`. All CPU (BLAST+
2.14 module, gratis account): prepare 3 min, search 100 x about 1 min (4 cores), sites 98 x
under 1 min, features 98 x 1-2 min. The BLAST hits are cached per gene chunk
(`similarity/rna_hits/`, with the search settings in a sidecar) and serve every training set:
the databases hold the union of both sets, and hits are split by set membership afterwards.

### Proteins (5.1)

BLASTP of the 98 RBP sequences (`paths.rbp_fasta`) against the training proteins (E-value
1e-3). Identity follows CORAL's own clustering (MMseqs2, 60 % identity at 60 % coverage): a
training protein counts as similar at identity x only if its best alignment covers at least
60 % of both sequences, so one shared domain does not make two proteins similar. Per RBP and
training set (`similarity/proteins/features.parquet`): exact sequence, same UniProt accession,
the coverage-gated maximum identity and its group (< 30, 30-60, 60-80, 80-95, 95-100 %),
`familiar` (exact or at least 60 % identity), the number of similar training proteins, the
closest one (best bit score, any coverage, with its coverages), and the positive and negative
training pairs of the exact sequence, of the same accession and of every familiar protein.
Pfam domains come from CORAL's own scan (`paths.coral_rbd_dir`), which covers 43 of the 98
RBPs; no Pfam library is installed to scan the rest.

### RNAs (5.2) and joint familiarity (5.3)

The evaluation genes (the pre-mRNA `seq_col` the windows were cut from; 15,278 genes,
1.35 Gnt) are searched with BLASTN (`dc-megablast`, plus strand, E-value 1e-5, at most 5,000
targets) against the training RNAs, with RepeatMasker repeats in lower case so that no
alignment starts in a repeat (structured ncRNA families such as tRNA, rRNA and snRNA are left
unmasked, `similarity.rna.keep_unmasked`). Each gene is searched once. The E-value cut scales
with the query, the whole pre-mRNA: the lowest bit score it keeps rises from about 52 in genes
under 10 kb to 60.8 in genes of 1-3 Mb. The site step therefore keeps only alignments of at
least 61 bits (`similarity.rna.min_bitscore`), one rule for every gene. Per site, set and
level (`similarity/sites/<RBP>.parquet`):

- levels: the run's window (each length a run of that set used), the site-centred 10,239 nt
  (clipped to the gene), the whole pre-mRNA;
- `familiar`: window: one training RNA's alignments of at least 80 % identity cover at least
  60 % of the window (the window lies in a training RNA); context and gene: the parts of such
  alignments inside the region cover at least 60 % of one training RNA (the region holds a
  training RNA; an alignment crossing the region's edge counts with its inside part);
- `exact`: window inside one gap-free alignment that is 100 % identical over its whole length
  (a window identical to training sequence inside a longer alignment with one mismatch
  elsewhere is not exact); context and gene: a whole training RNA aligned gap-free at 100 % in
  the region;
- coverage by alignments of at least 80 % identity and by any alignment, and the best
  alignment's identity, length and overlap with the region (identity is read with length: a
  short identical stretch is not homology of the whole sequence);
- training classes: of the closest familiar RNA's pairs (`closest_class`) and of the pairs
  joining a familiar RNA with a protein familiar to the RBP (`joint`: none, pos, neg, both);
- window levels only, exact matches with repeats included (from k-mers, without the search and
  its masking): `verbatim_cov`, the share of the window's bases inside a 31-mer
  (`similarity.rna.verbatim_k`) that occurs in one of the set's training RNAs (the k-mers of
  all its RNAs pooled), and `verbatim`, every 31-mer of the window occurs (the window is
  training sequence, possibly pieced together from several RNAs). Strata:
  `rna_window_verbatim`, `rna_window_verbatim_coverage` (0, up to 0.6, above 0.6) and
  `rna_window_verbatim_by_repeat`; the joint table also splits `rna_window_verbatim` by protein
  familiarity.

`similarity_combine.py` adds the per-RBP view: Spearman correlations over RBPs between
protein features (identity, exact match, training pair counts) and P2's metrics (bootstrap
over RBPs, BH within run), the RBP groups by identity (differences with bootstrap intervals and
Mann-Whitney tests), the overlap of evaluation genes with training RNAs by Ensembl id and by
sequence, and the joint RNA x protein familiarity strata pooled over experiments.

### CORAL's training data (stage 7.1, `similarity_combine.training_statistics`)

No model is involved: how the two classes of each training set differ, written by the P3
combine to `similarity/training_{summary,sources,families}.csv` and the end of
`similarity/report.md`.

- Degree: pairs per RNA and per protein (median, quartiles, maximum), the share of molecules
  with positive pairs only or negative pairs only, and the median positive fraction per
  molecule.
- Length and GC of the training RNAs: medians per class and the label AUC (how well the
  quantity alone separates positive from negative pairs; 0.5: not at all, below 0.5: higher in
  negatives). The P4 composition model's grouped cross-validated AUROC (4-mers, folds grouped by
  RNA) is copied in.
- Identity baselines: the label AUC of a molecule's own positive share among the set's pairs,
  in sample (an upper bound, since the pair counts itself) and leave one out (a lower bound:
  removing the pair biases the share against its own label, so a molecule whose pairs are
  exactly balanced gives an AUC below 0.5). A pair whose molecule occurs once has no
  leave-one-out value.
- `protein_rbd_auc`: the label AUC of the protein having an RNA-binding domain in CORAL's Pfam
  scan (scanned proteins only; `protein_scanned_share` gives their share of pairs). `families`:
  proteins, pairs and positive share per RBD family; `sources`: pairs and positive share per
  RNA source (human, mouse, rat or chicken transcript, mature miRNA, miRNA precursor, structure
  chain, other).

CORAL drew its negatives as pairs of the set's own molecules that are not reported to interact,
1:1 with the positives, with a degree correction that leaves every molecule half of the
imbalance uniform sampling would create (CORAL's README, "Negative pairs"). These statistics
show what that leaves for a model to exploit; they are not evidence that CORAL exploits it. Any
protein-only term in a score is constant within one experiment (one RBP), so it cannot change
a per-RBP AUROC or concordance; it can move calibration and the fraction predicted positive.

### The feature engine (`appendix/failure_analysis/features.py`, `features_combine.py`)

P3 and P4 use one engine. A provider gives, per RBP and run, one table of site features (the
run's own training set and window length); `features.categorical` defines strata (bins,
categories, booleans or crosses of other features), `features.continuous` features for
within-class statistics, `features.subsets` exclusion subsets (P4). Per experiment and run the
strata get P2's stratum metrics (`stratum_metrics`: TP, FN, TN, FP, TPR, TNR, fraction predicted
positive, AUROC, within-cell concordance, with gene-bootstrap replicates from P2's weights).
The combine step writes:

- `strata_summary.csv`: P2's summary over RBPs (each RBP once, t interval, contrast with the
  reference stratum within experiments, Wilcoxon, BH within the metric; needs 10 RBPs);
- `pooled_strata.csv`: the experiment-stratified AUROC (positive-negative pairs within one
  experiment and stratum only, so score offsets between experiments cancel), the site-weighted
  within-experiment differences of TPR, TNR and fraction predicted positive from the reference
  stratum, and the pair-weighted within-experiment difference of AUROC from it (experiments
  where both are defined, so the RBP mix of a stratum does not enter), with a bootstrap over
  RBPs (p never below 2 / (replicates + 1), BH within the metric). A pooled metric needs 20
  sites of each class it uses where it is defined (the AUROC: experiments holding both
  classes; a contrast: experiments where the reference is defined too), from at least 5 RBPs
  (`features.pooled_min_sites`, `pooled_min_rbps`); sparser strata are left empty;
- the reference stratum of a feature is its largest stratum in each run (label-free). It is
  chosen per run because a window-level feature (GC, repeat share, DUST, retained fraction) is
  binned at each run's own window length, so its strata hold different sites at each length;
- `continuous_summary.csv`: per feature, the Spearman correlation with the margin within
  positives and within negatives, the AUROCs TP vs FN and TN vs FP (same class, different
  prediction; the priority comparisons of the class-specific stage), TP vs FP, TN vs FN, and
  the feature's own separation of the classes (`label_auc`), as means over RBPs with t
  intervals and Wilcoxon tests;
- `feature_outcomes.csv`, the figures per feature group and `report.md`.

### Limits

- The BLAST features (`familiar`, `exact`, coverages, best alignment) measure similarity
  outside repeats. The search is soft-masked, so no alignment starts in a repeat, and a window
  that matches a training RNA only through repeat sequence is unfamiliar, even when the match
  is verbatim. Repeat content depends on the label: windows more than half in repeats are 54 %
  of negatives and 36-39 % of positives at every length (exonic regions: 20 % and 6-7 %). Over
  all RBPs at 101 nt (fold 1596), BLAST calls 1,736 negative and 5,879 positive windows
  familiar, while 23,194 negative and 6,119 positive windows have more than 60 % of their bases
  in 31-mers of the training RNAs without being familiar, 99.6-100 % of them more than half
  repeat (1001 nt: 2,263 and 324, 98 % and 66 % repeat-rich; fold 256: 1,462 and 127). In a
  check on six RBPs these lay mostly in young repeats (L1PA, L1HS, AluY, AluS, SVA) and matched
  another gene's training transcript, not their own locus, and a BLAST of them without masking
  called nearly all of them familiar. So the positive excess of the familiar strata (3.4 to 4.1
  times as many positives as negatives) depends on the masking, and it remains within region.
  Windows found whole in the training RNAs (`verbatim`) are also positives 2.3 to 3.9 times as
  often as negatives, but windows with more than 60 % of their bases in shared 31-mers are
  negatives 1.6 to 2.4 times as often. `rna_window_familiar_by_repeat` compares familiar and unfamiliar
  windows of one repeat share, and `rna_window_familiar_by_region` does the same within region.
  The exact-match features (`verbatim`, `verbatim_cov`) count repeat sequence too, so they
  give the window-level exact matches whatever the masking; `rna_window_verbatim_by_repeat`
  reads them within repeat strata. A repeat copy found verbatim in a training RNA is a shared
  repeat family member rather than the window's own RNA in training, but the model did see
  that sequence. A BLAST search without masking was tried and not used: on 11 genes (3.6 Mnt)
  it returned 287,083 alignments instead of 13, mostly repeat against repeat (median length
  260 nt at 80 % identity, 350-630 training RNAs per gene), so under the 80 % rule nearly every
  repeat-rich window would count as familiar through its repeat family.
- At gene level the masking also misses same-locus matches: 32 of 607 genes (fold 1596) and
  23 of 441 (fold 256) whose own transcript is a training RNA by Ensembl id are not
  gene-familiar, because most of that transcript lies in repeats. `gene_overlap.csv` also gives
  the overlap by id.
- Gene-level familiarity is balanced between the classes by construction: rbpkit drew each
  negative in the gene of its positives, so a familiar gene holds both.
- No run saw an eCLIP site in training; "familiar" means sequence similarity to CORAL's
  interaction pairs, not overlap of labels.

## P4: RNA length and context, sequence, motifs and negatives (stages 4, 6, 7; `appendix/failure_analysis/site_features.py`)

### Running it

```bash
sbatch appendix/failure_analysis/slurm/failure_site_features_prepare.sbatch   # GENCODE transcripts, composition models (45 s)
sbatch appendix/failure_analysis/slurm/failure_site_features_rbps.sbatch      # array 0-97, at most 2 min and 2.8 GB each
sbatch appendix/failure_analysis/slurm/failure_features.sbatch                # then the engine as in P3
sbatch appendix/failure_analysis/slurm/failure_features_combine.sbatch
```

Settings: `site_features:` and the P4 entries of `features:`. One row per site and window
length in `site_features/rbps/<RBP>.parquet`. Window sequences are rbpkit's prepared `seq` of
each length (`unify.prepared_file`), joined by `site_id` and length; on 400 random QKI
windows each equals the pre-mRNA at `[pos_col - clip_index, pos_col - clip_index + length)`,
the offsets every window-level feature uses.

### Features

- **Length and context (stage 4).** The source sequence of every window is the pre-mRNA
  (`gene_length`, equal to the gene's genomic span); mature lengths come from GENCODE v44:
  the gene's longest transcript (`max_mature_length`) and, for sites in an exonic stage-1
  region (5'UTR, CDS, 3'UTR), the median mature length of the GENCODE transcripts with an exon
  at the site (`site_mature_length`; NaN for intronic sites). `site_exonic_any` flags a site
  inside an exon of any GENCODE transcript of its gene (all biotypes): for an intronic site, a
  retained intron or an exon rbpkit's annotation lacks. Within the intron region this is more
  often true for positives, which is why the mature length is not given there. Also: the length
  of the merged exon or intron holding the site, relative position, distances to the pre-mRNA
  ends and to the nearest exon-intron boundary, the retained fraction (window / pre-mRNA),
  whether the window holds a splice junction or crosses region classes (5'UTR and 3'UTR from
  rbpkit's gene table, CDS from GENCODE's CDS records of all isoforms, intron, and non-coding
  exon: exonic sequence outside the CDS and both UTRs, such as a retained intron or a
  non-coding isoform's exon). The proposed bins
  (<= 500 to > 20,000 nt) are kept as `source_length_spec`; almost every pre-mRNA is longer
  than 20 kb, so `source_length` uses 20-500 kb bins.
- **Sequence (stage 6).** Base and dinucleotide frequencies, GC, AU, GU, CpG observed /
  expected, Shannon entropy of bases and of 3-mers, DUST (the mean score of the window's 64-nt
  stretches, about 0.5 for a random sequence; a score over the whole window grows with its
  length), longest homopolymer and share in runs
  of at least 5, the window's RepeatMasker share and the repeat family at the site (Alu, MIR,
  L1, L2, LTR/ERV, DNA transposon, simple/low complexity, other, from the element's
  RepeatMasker class and family in UCSC's rmsk table, `paths.rmsk_classes`), the base at
  the site. The 3- to 6-mer spectrum is summarised by one score: a logistic regression of the
  training pair label on the RNA's 4-mer frequencies (`composition_training`, the run's own
  training set). Its grouped (by RNA) cross-validated AUROC on the training pairs is 0.543 for
  fold 1596 and 0.517 for fold 256: composition alone separates CORAL's training classes only
  slightly.
- **Motifs (stage 6).** `paths.rbp_motif_meme` (MEME, 1,742 motifs of 266 RBPs) has motifs
  for 41 of the 98 RBPs. Relative PWM score (0 worst, 1 best possible) of the best motif
  centred in the window, within 20 nt of the site, hits of at least 0.9 per kb, distance from
  the site to the nearest hit. Motifs are scored on the longest window and placed at their
  centre, so a shorter window counts the motifs centred inside it. A site without a window of
  the longest length (4 sites: HNRNPA1 2, SERBP1 2) has no motif features at any length (logged).
  The motif features of the other 57 RBPs are missing, not zero.
- **Crosslinks and negatives (stage 7.2).** The raw crosslinks of the same RBP and cell line
  (every replicate's `*.xl.sum.gff` in `paths.clip_gff_dir`; 139 experiments with 2
  replicates, 1 with 1): crosslink positions and reads inside the window other than the site,
  the distance to the nearest other crosslink, and for negatives the overlap with the window of
  the nearest positive of their rbpkit cell. eCLIP peak calls are not on disk, so peak overlap
  is not computed.

### Exclusion subsets (stage 7.2)

`features.subsets` keeps every positive and drops the negatives matching a rule; the labels
are never changed. Per experiment and run: the AUROC of all sites and of the kept sites, the
removed negatives; the combine pools them (experiment-stratified AUROC, RBP bootstrap of the
difference) and averages the per-RBP differences. Rules: a crosslink inside the window,
within 1 kb or 2 kb of a crosslink, overlap with the cell's positive window, more than half
of the window in repeats. A dropped negative is not shown to be a binding site, and a kept one
is not a confirmed non-binding site. The repeat and distance rules also change what the
negatives are made of, so their AUROC changes measure how the scores depend on that property,
not label noise; the repeat strata of `pooled_strata.csv` give the within-stratum view. The
crosslink rule does too: rbpkit drew negatives at least 512 nt from any crosslink, so a
centred window of up to 1,001 nt cannot hold one, and the negatives it drops are windows
shifted to fit inside the gene, at its ends (all of them: 2,177 at 801 nt, 4,297 at 1,001 nt,
none at 101-401 nt; the closest negative is 513 nt from a crosslink). It removes gene-end
negatives rather than testing label noise.

### Sequence signal per RBP

`label_auc_correlations.csv`: per RBP, how well a feature alone (motif score, composition
score, GC, repeat share) separates the annotated positives from the negatives, correlated over
RBPs with the run's AUROC (Spearman, bootstrap over RBPs, BH over the table): do RBPs with a
strong sequence signal get better rankings?

### Context experiments

The isolated-window vs contextual-encoding question of stage 4 was answered by the HydraRNA
context experiments (`docs/HYDRARNA_CONTEXT_REPORT.md`): the same central 201 nt encoded alone
or inside 1,001 nt, 4,095 nt, 10,239 nt or the whole pre-mRNA. Whole-gene or 10-kb context did
not change the ranking on average (Experiment 1: +0.008, 95 % CI -0.006 to +0.022; Experiment
2: -0.004, -0.011 to +0.004); a 1-kb context helped a little, only in short genes and CDS
sites, and RNA-FM CORAL showed the same pattern on the same sites. P4's length strata are
associations on the evaluation sites; those experiments are the direct test of context.

### Limits

- Length, region, repeats and GC are entangled (short genes have more exonic, GC-rich,
  repeat-poor sites); one stratum at a time cannot separate them. P5 fits them together.
- Pair-level differences (positive minus matched negative of a two-site cell) and the
  correctly vs incorrectly ranked pairs are P5's outcome.
- DNABERT-2 token counts are not computed (the `tokenizers` package is not in the pixi
  environment).
- Gene-level features (source length, the longest mature length, exon union length,
  transcript count, and the retained fraction at a fixed length) are the same for a positive
  and the negatives of its cell, since rbpkit's cells are gene-matched: their label AUC is
  exactly 0.5. They cannot separate the classes themselves; their strata show in which genes
  the model separates them. `site_mature_length` and `site_exonic_any` are site-level, and
  `site_exonic_any` is label-dependent within introns (in an exon of some GENCODE transcript:
  6.1 % of intronic positives, 1.6 % of intronic negatives).
- rbpkit's region (`region_col`) is not tied to the site's gene: 5-13 % of the CDS and UTR
  sites lie in no GENCODE exon of their own gene (an overlapping gene's exon, for example), so
  their `site_mature_length` is missing.
- The feature step draws P2's gene weights again (same seed, `baseline.gene_weights`) rather
  than reading `baseline/gene_weights.npz`. In this environment the draw's SHA-256
  (`baseline.weights_fingerprint`) equals the saved one in `baseline/metadata.json` (checked by
  hand on 2026-12-13). The step does not check this itself: after a NumPy change, compare the
  two before rerunning it.

## P5: success and failure on matched pairs (stages 8 and 10; `appendix/failure_analysis/pairs.py`, `pairs_combine.py`, `pair_models.py`)

### Running it

```bash
sbatch appendix/failure_analysis/slurm/failure_pairs.sbatch                    # array 0-97, at most ~40 s and 1.1 GB each
sbatch --dependency=afterok:<array job id> appendix/failure_analysis/slurm/failure_pairs_combine.sbatch
python appendix/failure_analysis/scripts/failure_analysis.py stage=pairs pairs.step=rbps pairs.rbp_index=0   # one RBP, login node
```

Settings: `pairs:` in `appendix/failure_analysis/conf/failure_analysis.yaml`. Inputs: stage 1's per-RBP tables, P2's
gene weights (`baseline.gene_weights`, the same draw P2 and the feature engine use), and P3's
and P4's site features through the feature providers (`features.PROVIDERS`), each run seeing
its own training set and window length. Per RBP the files go to `pairs/rbps/<RBP>/`, with
`complete.json` written last and holding the settings, code hash and input fingerprints; an
RBP is skipped while these are unchanged, and the combine step refuses any RBP whose settings
differ. Combine writes the tables, `figures/` and `report.md` to `pairs/`.

### Pairs

rbpkit drew negatives per cell (cell line, RBP, replicate, gene, region, centre base) without
pairing them to a positive. A pair here is a positive and a negative of the same cell; all
such pairs are formed and weighted `1 / (negatives of the cell)`, so each positive counts once
and the weighted share of correctly ranked pairs is P2's within-cell concordance. A pair is
ranked correctly if the positive's margin is above the negative's; a tie counts one half (the
expected outcome under random tie-breaking: the frozen arms' bfloat16 margins tie). Two-site
cells are flagged (`two_site`).

Pair variables (`pairs.features`): a **shared** feature (gene or cell level: gene and mature
length, transcript count, retained fraction, region, gene type, gene familiarity) has one
value per pair, the same for both sites by construction; the number of pairs where they differ
is recorded per experiment and was 0 on every RBP checked. A **site** feature gives the
positive's and the negative's value, their difference (positive minus negative) and their
mean. A **negative** feature (nearest other crosslink, crosslinks in the window, overlap with
the partner positive's window) describes only the negative: the possible contamination of a
negative window of stage 7.2.

### Stage 8: the encoders compared on the same pairs

For the three frozen encoders (`pairs.dnabert2`, `pairs.rna_native`: same fold, head and
recipe) and the released model as a reference (`pairs.reference`), per experiment:

- **Score correlations**: Spearman of two runs' margins over the experiment's sites, within
  each class, after centring every margin on its cell's mean (`cell_centred`: the only part of
  a score that can rank a positive against its own negatives), and the weighted Spearman of
  the two runs' pair score differences.
- **Agreement on the pairs**: shares right by both, by one only and by neither; the agreement
  expected if the runs erred independently at their own accuracy in the experiment, and
  Cohen's kappa (0: independent errors). Ties are resolved independently in each run, so a
  tied pair counts as a probability.
- **Categories of the three encoders**: all right, all wrong, exactly one right, exactly one
  wrong, both RNA-native encoders right while DNABERT-2 is wrong (`rna_native_only`), and the
  reverse (`dnabert2_only`). Membership is a probability under ties. Observed weighted share,
  the share expected under independent errors at each encoder's accuracy, and their difference
  (`excess`).
- Gene-bootstrap replicates (the first `pairs.resamples` rows of P2's gene weights) of kappa,
  the concordance difference and the category excess give per-experiment intervals, Wald p and
  BH q. The combine step summarises every statistic over RBPs (each RBP once, the mean of its
  cell lines) with a t interval and a Wilcoxon test against the null, and counts the
  experiments significant in each direction.
- **Feature distributions by category**: the weighted mean of every pair variable in each
  category, and the standardised difference all wrong minus all right, and RNA-native only
  minus DNABERT-2 only (in SDs of the variable over the experiment's pairs), summarised over
  RBPs.
- **Where the encoders differ**: the paired concordance difference of two encoders per bin of
  `pairs.bins`, pooled over experiments (pairs within an experiment only) with an RBP
  bootstrap, and its contrast with the bin of most weight: does the encoder gap depend on the
  feature?

### Stage 10.1: univariate associations

Per experiment, run and pair variable: the weighted Spearman correlation with the pair score
difference, the probability that a correctly ranked pair has a larger value than a wrongly
ranked one (`auc`; ties half in each group), and the standardised mean difference; summarised
over RBPs with BH within run and statistic. Binned concordance per run (`binned.csv`). On the
pair sample (below): the odds ratio of a correctly ranked pair per SD of each model feature
alone, with two-way cluster-robust (gene, RBP) intervals. Protein level: Spearman over RBPs of
P2's per-RBP AUROC and within-cell concordance with P3's protein features and the RBP's pair
composition (exonic share, mean repeat and GC difference, number of pairs), RBP bootstrap.

### Stage 10.2: models of a correctly ranked pair

The models use a pair sample: one negative drawn at random (seeded per experiment) from each
positive's cell, so each positive counts once without weights. The outcome is `correct` (1,
0.5 or 0; a tie enters as a fractional outcome, the binomial quasi-likelihood). Features
(`pairs.model`) are standardised over the modelled rows; the region is coded against intron.
The protein features per RBP and training set are `max_identity` (P3, 0 without a BLAST
hit), `train_pairs` (log1p of the RBP's exact-sequence training pairs), `pos_share` (their
positive share minus 0.5, 0 without pairs) and `has_motif`; the motif-score difference is 0
for RBPs without a known motif.

- **Pooled encoder model**: the three encoders' rows with encoder indicators (reference
  DNABERT-2) and the encoder interactions of `pairs.model.interactions`; unpenalised IRLS
  logistic regression with the two-way cluster-robust covariance of Cameron, Gelbach and
  Miller (2011) over genes and RBPs (a pair's three rows, the pairs of one gene in any RBP and
  the pairs of one RBP are correlated). `model_effects.csv` gives each feature's effect at
  every encoder (main effect plus interaction), BH within the model. VIFs and each column's
  most correlated partner: `model_collinearity.csv`.
- **Within-experiment models**, one per encoder: experiment fixed effects, so only differences
  within an RBP and cell line count; protein features drop out.
- **Grouped cross-validation**: L2 logistic regression (scikit-learn) with the penalty chosen
  by out-of-fold log loss in folds grouped by gene, then nested feature sets (encoder only; +
  RNA and site features; + protein features; + encoder interactions) with folds grouped by
  gene and by RBP: out-of-fold AUROC and deviance explained. At most `pairs.model.max_rows`
  pairs (every run's row of each).
- **Shallow trees** (depth `pairs.model.tree_depth`), one per encoder, with out-of-fold AUROC
  for folds by gene and by RBP. Protein features are constant within an RBP, so with folds by
  gene the same RBPs are in training and test; only folds by RBP show whether a split carries
  to other RBPs (13-RBP check: 0.62 by gene, 0.56 by RBP for DNABERT-2).
- **Window-length model** of the released checkpoint (`pairs.lengths`): the same model with
  the window length as the factor, every run's features at its own length.

### Checks

`tests/test_failure_analysis_pairs.py` compares the weighted Spearman with SciPy on rows
repeated by their integer weights, the group AUC with scikit-learn, kappa with
`sklearn.metrics.cohen_kappa_score`, the IRLS fit with unpenalised scikit-learn, the
cluster-robust covariance with the HC0 sandwich (one row per cluster), and on P2's synthetic
sites each run's concordance with a brute-force count over all within-cell pairs. On the real
data (login node, 2026-12-13): 13 RBPs end to end; the largest RBP (QKI, 134,956 pairs) took
38 s and 1.1 GB; the combine step on those 13 RBPs took 3 min and 2.3 GB.

### Limits

- The outcome is agreement with the eCLIP annotation: an annotated negative is not a
  confirmed non-binding site, and a false positive is not a confirmed error.
- Each arm is one trained checkpoint; encoder differences include epoch choice and
  run-to-run variance. The three frozen encoders share fold, head and recipe, so their
  agreement is not three independent replications.
- Variables computed from the labels' construction (crosslink distances, `partner_overlap`,
  `site_exonic_any`) can act as label proxies: they describe the annotation, not what a model
  saw.
- Length, region, repeats and GC are entangled; coefficients are conditional on the other
  terms and on the chosen set. Feature importance and tree splits are exploratory, not causal.
- `max_identity` is 0 for an RBP without any BLAST hit to a training protein, and `train_pairs`
  and `pos_share` (VIF about 4-7 together) are strongly correlated: their separate
  coefficients are not well identified.
- Protein-level correlations rest on 98 RBPs, some from the same families (FET, IGF2BP,
  hnRNPs), so the RBP bootstrap intervals are too narrow.
