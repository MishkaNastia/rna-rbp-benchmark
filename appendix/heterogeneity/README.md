# Performance heterogeneity

Why the CORAL variants discriminate eCLIP crosslink sites from their matched negatives much
better for some RBPs, RNAs, regions and experimental configurations than for others.

Code: `src/heterogeneity/`. Config: `conf/heterogeneity.yaml`. Entry point:
`scripts/heterogeneity.py`. Tests: `tests/heterogeneity/`. Results:
`<paths.heterogeneity_dir>` = `<root>/results/heterogeneity/`.

This analysis was carried out outside the repository, in a directory called
`performance_heterogeneity_analysis`, and moved in afterwards. Only the plumbing changed: paths
come from `cfg.paths`, settings from `cfg.heterogeneity`, each stage is a Hydra-free function.
**No statistic, estimator, seed, replicate count or column name changed**, and the tables and
figures under `<root>/results/heterogeneity/` are the originals, copied byte for byte (verified
with `sha256sum`); they were not recomputed.

## Question and design

The unit of analysis is the **RBP**, and all resampling is over RBPs. P4 of the failure
analysis pools sites inside strata and P5 models matched pairs; neither asks which RBP-level
characteristic predicts *which RBPs* are discriminated, with RBPs as the unit of independence
and one multiplicity family. That is what this analysis adds. Three questions that are easy to
conflate are kept apart:

1. how high the raw predicted probabilities are,
2. how well an experiment's sites are discriminated (AUROC),
3. whether an experiment is systematically *below* chance.

Each candidate explanation is then tested against (2) and the association is replicated in
HepG2, in K562, across the four encoder arms and across the five window lengths, checked for
dependence on any single RBP (leave-one-RBP-out), and adjusted for the confounders named for
that hypothesis.

### Method

| step | what |
|---|---|
| association | Spearman of AUROC on the variable across RBPs (one value per RBP, cell lines averaged) |
| interval | 95 % bootstrap over RBPs, 10,000 replicates |
| p-value | permutation of the outcome across RBPs, 10,000 replicates |
| multiplicity | Benjamini-Hochberg within arm x scope, over all 63 continuous variables |
| groups | one-way permutation test over RBP groups: weighted between-group sum of squares, groups below 3 RBPs pooled into `other_small` |
| contrast | top vs bottom tertile of the variable, unpaired bootstrap mean difference over RBPs |
| confounding | cross-stratification of the matched pairs, and rank partial correlation with the confounders projected out (1,000 bootstrap replicates: the least-squares fit per replicate dominates the cost) |
| influence | leave-one-RBP-out: the sign must survive dropping any single RBP |

Every comparison inside a matched pair uses the original rbpkit matching (one crosslink site
and the single control it was given: same gene, same region type, same centre nucleotide, at
least 513 nt from any crosslink). The outcome there is whether the positive gets the higher
score, so a stratum contrast cannot be driven by a different mix of genes or regions between
the classes.

## Stages

Run in this order from the repository root, in the pixi environment:

```bash
python scripts/heterogeneity.py heterogeneity.stage=<stage>
```

Each stage is one function in `src/heterogeneity/`; the script holds no analysis logic.

| stage | module | what it does | writes |
|---|---|---|---|
| `experiment_metadata` | `metadata.py` | harvests replicate overlap, read-count distribution, crosslink density, positive/negative composition, negative-sampling yield and split homology from the rbpkit build reports | `data/experiment_metadata.csv` |
| `site_aggregates` | `aggregates.py` | per-experiment aggregates of the site-level features on the P2 population, separately for positives and negatives | `data/site_aggregates.csv` |
| `master_table` | `master_table.py` | joins performance, protein, RNA and assay characteristics into one experiment-level table | `data/master_experiment_table.csv` |
| `rbp_level` | `rbp_level.py` | separates probability level / discrimination / inversion; tests every variable against AUROC at RBP level; permutation tests on families and clusters; paired cell-line comparison | `T1`-`T5`, `data/rbp_level_table.csv`, `data/04_settings.json`, and the master table again with the motif and RNA-similarity columns |
| `confounding` | `confounding.py` | builds the unambiguous matched pairs and cross-stratifies each named confounder pair | `T6`-`T9`, `data/matched_pairs.parquet` |
| `embedding_distance` | `embedding_distance.py` | distance from each RBP to CORAL's training proteins in CORAL's own ESM-2 space | `data/protein_embedding_distances.csv` |
| `contrasts` | `contrasts.py` | tertile contrasts (baseline vs comparison AUROC) for every variable, and the embedding-distance associations | `T10`, `T11` |
| `hypotheses` | `hypotheses.py` | confounder-adjusted partial correlations, the master hypothesis table and the ranking | `T12`, `MASTER_TABLE_hypotheses.csv` |
| `confounding_prespecified` | `confounding_prespecified.py` | confounder survival with the two contrast levels fixed in advance | `T8b`, `T8c` |
| `figures` | `figures.py` | the eight figures | `F1`-`F8`, PNG (300 dpi) and PDF |
| - | `statlib.py` | the resampling helpers; all resampling is over RBPs | - |

`embedding_distance` needs `torch` and therefore the CORAL conda environment
(README.md, "Installation and setup"); every other stage runs in the pixi environment. No model was retrained and
no GPU job was launched for this analysis.

Two stages cache an expensive intermediate and reuse it when it exists:
`data/matched_pairs.parquet` (3.8 M pairs) and `data/protein_embedding_distances.csv` (pooling
a 2.4 GB state cache). Delete the file to rebuild it.

## Inputs

Read only; nothing here writes to them.

| config path | what |
|---|---|
| `paths.failure_analysis_dir` | `unify/` (sites, predictions), `baseline/` (metrics, intervals, concordance, runs), `similarity/` (protein table, per-site RNA hits), `site_features/rbps/`, `features/continuous.csv` |
| `paths.clip_dir` | `eCLIP_{HepG2,K562}/<RBP>/rep1_report.json`, the rbpkit build reports |
| `paths.coral_protein_states` | the 111 benchmark RBPs' CORAL-finetuned ESM-2 states |
| `fold.protein_states` | the same states for CORAL fold 256, the training fold of the three frozen arms (`conf/fold/coral_componentwise_256.yaml`) |

`conf/heterogeneity.yaml` composes `paths: default`, `data: default` and
`fold: coral_componentwise_256`. `data` is needed because `conf/paths/default.yaml` resolves
`${data.length}` and `${data.split}`; `fold` names the training-fold state cache the embedding
stage reads, so that file is not spelled out a second time.

## Outputs

`<root>/results/heterogeneity/`, in `data/` (intermediates), `tables/` (`T*.csv`), `figures/`
(`F*.png`, `F*.pdf`) and `logs/` (the stdout of the original run, kept as a record; the stages
now log into their Hydra run folder instead).

| table | content |
|---|---|
| `T1_three_questions.csv` | probability level vs discrimination vs inversion, per run |
| `T2_associations_rbp_level.csv` | every variable x run x scope: rho, interval, permutation p, BH q, leave-one-out range |
| `T3_association_summary.csv` | rho per primary arm, and how many arms reach q < 0.05 |
| `T4_categorical_permutation.csv`, `T4b_group_means.csv` | RBD family and similarity cluster: eta-squared, permutation p, group means |
| `T5_cell_line_paired.csv` | HepG2 minus K562, paired within RBP |
| `T6_confounding_marginal.csv`, `T7_confounding_joint.csv` | within-pair concordance per stratum and per cross-stratum |
| `T8_confounding_survival.csv` | does each effect survive inside levels of its confounder (data-driven levels, see Limitations) |
| `T8b`, `T8c` | the same with the contrast levels fixed in advance, and their summary |
| `T9_explanatory_correlation_sites.csv` | rank correlation among the site-level explanatory variables |
| `T10_tertile_contrasts.csv` | baseline and comparison AUROC per variable, with the difference |
| `T11_embedding_distance.csv` | associations of the ESM-2-space distances with AUROC |

| figure | content |
|---|---|
| `F1_auroc_vs_rna_and_protein_length` | AUROC against pre-mRNA length and protein length |
| `F2_auroc_vs_training_similarity` | AUROC against blastp protein identity and verbatim RNA coverage |
| `F3_auroc_by_genomic_region` | matched-pair discrimination by region |
| `F4_auroc_by_protein_family` | AUROC by RNA-binding-domain family |
| `F5_auroc_vs_repeat_content` | repeat content, between RBPs and within matched pairs |
| `F6_joint_rna_protein_training_similarity` | joint RNA x protein similarity to the training data |
| `F7_forest_effect_sizes` | effect sizes of every association significant in at least one arm |
| `F8_explanatory_correlation_heatmap` | dependence among the explanatory variables |

### Settings of the saved results

Seed **20261213**; **10,000** bootstrap and **10,000** permutation replicates, except where
`conf/heterogeneity.yaml` says otherwise (1,000 for a partial correlation, 4,000 for a paired
level contrast, 2,000 for a stratum mean). All of these are config values: changing any of them
changes every number in the tables. Each stage seeds its own generator from `heterogeneity.seed`
and threads it through every call, so a stage is one reproducible stream; the confounding stage
draws its stratum means and its paired tests from two separate generators of the same seed,
because that is how the saved tables were produced.

The analysis was run with pandas 3.1.2, scipy 1.18.1, matplotlib 3.11.2 and numpy, in the pixi
environment, and torch 2.6.0 for the embedding stage. The original `README.md` also listed
**statsmodels 0.15.0**, but no stage imports statsmodels and it is not installed in the pixi
environment, so that entry appears to be a mistake in the version list rather than a dependency.

## What this analysis adds, and what it does not

An audit of the saved results preceded it, so that no finished analysis was repeated. Where a
finding here reproduces a P3/P4/P5 result on a different unit of analysis, the master table
labels it *confirmatory* rather than new.

Already done before this analysis, and cited rather than recomputed: pre-mRNA and region
length, window coverage of the RNA, RNA identity and coverage to CORAL's training sequences
(blastn, not MMseqs2), biotype, genomic region, GC, entropy and DUST complexity, repeat content
and homopolymers, relative position, splice and boundary distance, protein identity to the
training proteins (blastp), training frequency and positive share, known-motif specificity, the
joint RNA x protein similarity strata, crosslink read count and local density, the distance of
negatives from observed crosslinks, and the window shift near gene boundaries.

Gaps this analysis fills:

1. no analysis at the level of the whole population of RBPs, with RBPs as the unit of
   resampling and one multiplicity family;
2. no permutation test for protein families or similarity clusters;
3. no paired cell-line test, and no explicit replication of the *associations* (not just the
   AUROC values) across cell lines, encoders and window lengths;
4. the three questions above were never separated in one table;
5. no leave-one-RBP-out influence check on any reported association;
6. untested hypotheses: replicate reproducibility, number and diversity of RNA-binding domains,
   observations per RBP, the per-experiment positive-minus-negative composition gap, the
   negative-sampling yield, split homology leakage, and the distance to the training proteins
   in CORAL's own embedding space.

## Limitations

- **No secondary structure or accessibility.** No structure prediction exists for the benchmark
  windows; MuSIC's RNAfold features belong to a different pipeline and were never joined to
  these sites. The hypothesis is untestable with what is on disk.
- **BLAST, not MMseqs2.** The similarity features this analysis reads were computed with
  `blastp` and `blastn`. MMseqs2 was named in the original request.
- **`T8` chooses its contrast levels from the data it tests**, which makes the contrast positive
  by construction and the p-value anti-conservative. `T8b`/`T8c` supersede it with levels fixed
  in advance, and that is the table to read. `T8` is kept because it is what the first pass
  produced (`docs/KNOWN_ISSUES.md`).
- **Associations, not causes.** The explanatory variables are strongly dependent on one another
  (`T9`, `F8`), so a partial correlation removes only the confounders that were named, and only
  to the extent that the rank-linear projection captures them.
- **Averaging over cell lines.** An RBP measured in both cell lines contributes the mean of its
  two AUROCs to the RBP-level tests; the cell-line-specific fits are reported separately as
  scopes `HepG2` and `K562` in `T2`.
- **The released arm's training fold differs from the frozen arms'.** The embedding distances
  are measured against fold 256, the frozen arms' training set; the released arm's row is
  reported for completeness and is not evidence about the released model.
- **`REPORT.md` does not exist.** The original `README.md` listed a `REPORT.md` as steps 2-6
  (methods, findings, confounding, robustness, ranking, limitations) and
  `tables/MASTER_TABLE_hypotheses.csv` as the hypothesis table. Neither file was ever written:
  the last stage did not finish (`logs/09_master.log` is empty, and `T12` and the master table
  are absent). This document therefore describes the method and the saved tables; it does not
  reconstruct findings that were never written down. See `docs/KNOWN_ISSUES.md`.
