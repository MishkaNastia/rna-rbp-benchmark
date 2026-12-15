# Does more RNA context help HydraRNA-CORAL score eCLIP sites?

Report on two inference-only experiments, 2026-12-12. Code, configuration and how to rerun:
`docs/CORAL.md` section 10. Every job, check and decision is logged in `docs/HANDOFF.md`
(entries of 2026-12-12 from 17:22 onwards). Result tables and figures are in
`<paths.coral_hydra_rna_context_results_dir>/<experiment>/` (`results/coral_hydra_rna/eclip_context_test/`
under the storage root); paths below are relative to that folder.

## Summary

- **Question.** HydraRNA can read up to 10,240 nt in one pass. If CORAL's head is given the
  same 201 nucleotides around an eCLIP site, does it rank bound sites above unbound ones better
  when HydraRNA encoded those nucleotides inside a longer stretch of the RNA (1,001 nt, 4,095
  nt, 10,239 nt or the whole pre-mRNA) than when it encoded the 201 nt alone?
- **Observed, Experiment 1** (genes of 1,001–10,240 nt, read whole; 13,398 sites, 98 RBPs):
  whole-gene context did **not** change the ranking detectably (mean AUROC difference over RBPs
  +0.008, 95% CI −0.006 to +0.022; 48 of 98 RBPs improved). A 1,001-nt context did help a little
  (+0.027, +0.014 to +0.039; 70 of 98), and the whole gene was worse than 1,001 nt (−0.019,
  −0.028 to −0.009). The same ordering holds on centred sites, on isolated positives and in
  both cell lines; within matched (gene, region, centre base) groups the whole gene shows no
  gain either (−0.007, −0.028 to +0.014).
- **Observed, Experiment 2** (genes > 10,240 nt; a 99,960-site pair-preserving subset):
  growing the context from 201 to 1,001, 4,095 and 10,239 nt did **not** change the ranking
  (primary: 10,239 nt − 201 nt −0.004, 95% CI −0.011 to +0.004; 51 of 98 RBPs improved; mean
  AUROC 0.452, 0.449, 0.447, 0.448 along the ladder). Within matched groups and within genes,
  every context scored slightly below the isolated window (point estimates −0.006 to −0.010;
  pooled within-group concordance −0.005 to −0.009, all intervals below 0). Centred
  sites (balanced between classes here) give the same result. Behind the null average, the
  effect differs strongly between RBPs (between-file τ = 0.034 AUROC; 53 of 140 files with an
  interval excluding 0, in both directions), and the per-RBP effects correlate across cell
  lines (Spearman 0.53), although not every large effect replicates.
- **Observed, overall level.** Every HydraRNA-CORAL condition ranks eCLIP sites at or below
  chance on average (mean AUROC 0.47–0.50 in Experiment 1, 0.45 in Experiment 2), as do RNA-FM
  CORAL (0.50–0.52 and 0.47) and the original DNABERT-2 CORAL on 201 nt (0.50 and 0.48); only
  DNABERT-2 CORAL on 1,001-nt windows is above chance, in Experiment 1 (0.552). The context
  effects above are changes between near-chance rankers, of 1–3 AUROC points in Experiment 1
  and less than half a point on average in Experiment 2.
- **Conclusion.** With this checkpoint (trained on CORAL's interaction pairs, not on eCLIP),
  encoding more sequence around a site does not make HydraRNA-CORAL a better eCLIP site ranker
  on average. For typical (long, intronic) genes no context length helps; the small gain of a
  1-kb context is confined to short genes and CDS sites, and RNA-FM CORAL shows the same
  pattern on the same sites, which points to a property of those sites rather than of
  HydraRNA's long reach. Whole-gene or 10-kb context did not beat 1 kb on average. Context
  does change the scores of many individual RBPs, in both directions, and the size of the
  change correlates between cell lines. Whether a model trained on eCLIP would profit from long
  context is not answered by this experiment.

## 1. Question and design

**Model.** HydraRNA-CORAL, checkpoint `epoch-3.pt` of the componentwise fold 256
(`checkpoints/coral_hydra_rna/componentwise_splits_60_80/fold_256/`, SHA-256 `d68663a3…`): a
frozen HydraRNA encoder (84 M parameters, 1,024-d states), and CORAL's trained projection
(1,024 → 768), two cross-attention layers, pooler and classifier. Epoch 3 was the best epoch on
the fold's validation pairs (MCC 0.518). It was trained on whole transcripts of CORAL's
interaction dataset, with `<s>`/`</s>`, to predict whether a protein and an RNA interact;
it never saw eCLIP data. Everything here is inference: no weight was changed.

**Proteins.** The saved eCLIP protein states of CORAL's fine-tuned ESM-2 encoder (the same as in
every earlier CORAL run on eCLIP).

**Sites.** All replicate-1 test sites of the 140 eCLIP files (98 RBPs; HepG2 63 files, K562 77),
as prepared for the earlier experiments: each positive is matched by rbpkit with a negative of
the same gene, region and centre base (every such group is exactly 1:1 in every file; there are
no pair ids). The "original RNA" of a site is `seq_col` of the raw file: the **pre-mRNA span of
its gene** on GRCh38.p14 (introns included, reverse-complemented on the minus strand). Every
gene used was compared with the genome (13,549 + 1,727 genes, no mismatch). About 90% of
all sites are intronic, so mature transcripts were not an option.

**Conditions.** In every condition CORAL's head receives exactly the same 201 nucleotides: the
prepared L201 window of the site (centred on the site, shifted inward at a gene end as `prepare`
shifts it). Only what HydraRNA encoded them in differs:

| condition | HydraRNA's input | experiment |
|---|---|---|
| `window_201` | the 201 nt alone | 1 and 2 |
| `context_1001` | the site's 1,001-nt window (centred, shifted at gene ends) | 1 and 2 |
| `context_4095` | the site's 4,095-nt window | 2 |
| `context_10239` | the site's 10,239-nt window (10,241 tokens with `<s>`/`</s>`, HydraRNA's limit) | 2 |
| `full_context` | the whole gene (≤ 10,240 nt, never truncated) | 1 |

From each encoding the 201 states of the slice are cut out; `<s>`/`</s>` are dropped in every
condition (they summarise the whole input and would pass more than the 201 nt to the head), and
the head runs with a mask of ones over the 201 nucleotides, in float32. A slice's states are
stored under its source gene and coordinates, so equal 201-nt sequences from different
surroundings never share states (checked: such slices differ by up to 1.25–1.75 in the context
conditions, and are identical only when their whole inputs are).

**Two experiments, because of HydraRNA's length limit.** Only 1.15% of the test sites lie in
genes HydraRNA can read whole (1,001–10,240 nt): Experiment 1 compares the whole gene there.
For the other 98.9% (genes > 10,240 nt), Experiment 2 grows a site-centred window up to the
limit. The two experiments cover different genes and are analysed separately.

**Experiment 2 subset.** The pilot on the median file measured 23.9 GPU-minutes per file
(126,000 nt/s on an rtx4090), i.e. 56.5 GPU-hours for all 1,156,622 sites, above the agreed
25-hour budget. As agreed, Experiment 2 ran on a pair-preserving subset: 357 positives per file
(99,960 sites), allocated over region × gene-length strata, each with a random negative of its
(gene, region, centre base) group. The subset matches all eligible sites closely (positives
90.6% intronic in both; gene-length bins ≤ 20k / 20–50k / 50–100k / 100–300k / > 300k nt:
4.0 / 17.1 / 22.3 / 38.6 / 18.1% vs 4.2 / 17.2 / 22.2 / 38.3 / 18.0%; centred positives /
negatives 84.6 / 84.1% vs 84.4 / 84.1%).

**Metrics** (per file, then summarised over RBPs; an RBP in both cell lines counts once).
Primary: AUROC. Secondary: within-gene AUROC (positive–negative pairs of one gene, pooled over
genes), within-group AUROC (pairs of one gene × region × centre base group, the closest
available stand-in for matched-pair concordance; it is not that, since no pair ids exist), and
AUPRC. Paired differences per file with 95% intervals from 1,000 gene resamples; across RBPs the
mean with a t interval, the number of RBPs above 0 and whose own interval excludes 0, and a
Wilcoxon signed-rank test. Subsets: all sites; **centred** (the largest window of the experiment
fits without a shift, i.e. the site is far from both gene ends); **isolated** (positives with
no other positive of the file within 512 nt, plus all negatives). Strata: gene length and
region. References on exactly the same sites (inner join on `site_id`, labels checked): RNA-FM
CORAL with the 201 nt alone and cut from its 1,001-nt encoding (the collaborator's epoch 4), and the
original DNABERT-2 CORAL on the 201-nt and 1,001-nt windows.

**Pre-specified comparisons.** Primary: `full_context − window_201` (Experiment 1);
secondary: `full_context − context_1001`, `context_1001 − window_201`. Experiment 2:
`context_10239 − window_201` first, then the other steps of the ladder. No correction for
multiple comparisons was applied; the secondary and stratified results are descriptive.

## 2. Experiment 1: genes HydraRNA reads whole (1,001–10,240 nt)

**Data.** 13,398 sites (6,699 positives) in 1,727 genes (median 7,160 nt, IQR 5,351–8,764),
140 files, 98 RBPs; HepG2 4,900, K562 8,498 sites; median 76 sites per file. These short genes
are unusual: only 65% of their positives are intronic (CDS 17%, 3′ UTR 12%, 5′ UTR 7%), against
91% in Experiment 2, and their windows are shifted at a gene end more often for negatives (the
1,001-nt window is centred for 89.2% of positives but 77.5% of negatives). 38 of 140 files have
fewer than 20 positives (flagged).

**Mean over RBPs per source** (`summary.csv`, AUROC; all sites / centred / isolated):

| source | AUROC all | centred | isolated | within-group AUROC | AUPRC |
|---|---|---|---|---|---|
| HydraRNA `window_201` | 0.474 | 0.475 | 0.465 | 0.492 | 0.514 |
| HydraRNA `context_1001` | 0.501 | 0.501 | 0.487 | 0.512 | 0.532 |
| HydraRNA `full_context` | 0.482 | 0.486 | 0.470 | 0.485 | 0.524 |
| RNA-FM 201 alone | 0.501 | 0.508 | 0.487 | 0.507 | 0.533 |
| RNA-FM 201 cut from 1,001 | 0.516 | 0.523 | 0.497 | 0.523 | 0.542 |
| DNABERT-2 CORAL, 201 nt | 0.497 | 0.493 | 0.500 | 0.508 | 0.540 |
| DNABERT-2 CORAL, 1,001 nt | 0.552 | 0.560 | 0.543 | 0.554 | 0.599 |

**Paired differences** (mean over 98 RBPs, 95% t interval; RBPs above 0; Wilcoxon p):

| comparison | AUROC, all sites | centred | isolated | within-group AUROC (all) |
|---|---|---|---|---|
| **full_context − window_201** (primary) | **+0.008 (−0.006, +0.022)**; 48/98; p = 0.27 | +0.011 (−0.005, +0.027); 56/98 | +0.005 (−0.009, +0.018); 49/98 | −0.007 (−0.028, +0.014) |
| full_context − context_1001 | −0.019 (−0.028, −0.009); 26/98; p < 10⁻⁴ | −0.015 (−0.027, −0.003) | −0.018 (−0.027, −0.009) | −0.027 (−0.045, −0.009) |
| context_1001 − window_201 | +0.027 (+0.014, +0.039); 70/98; p < 10⁻⁴ | +0.026 (+0.012, +0.041) | +0.022 (+0.009, +0.036) | +0.020 (−0.0005, +0.040) |
| window_201 − RNA-FM 201 alone | −0.027 (−0.046, −0.007) | −0.033 (−0.057, −0.010) | −0.022 (−0.045, +0.001) | −0.015 (−0.040, +0.010) |
| context_1001 − RNA-FM 201 cut from 1,001 | −0.015 (−0.036, +0.006) | −0.022 (−0.048, +0.004) | −0.010 (−0.032, +0.013) | −0.011 (−0.041, +0.019) |
| window_201 − DNABERT-2 201 | −0.023 (−0.050, +0.005) | −0.019 (−0.050, +0.013) | −0.034 (−0.061, −0.008) | −0.016 (−0.048, +0.017) |

An RBP's own gene-bootstrap interval rarely excludes 0 (primary comparison: 5 RBPs above,
3 below, of 98), so the conclusions rest on the mean over RBPs.

**By cell line** (AUROC, all sites): full − window HepG2 +0.013 (−0.003, +0.030), K562 +0.001
(−0.015, +0.016); context_1001 − window HepG2 +0.038 (+0.022, +0.054), K562 +0.018 (+0.003,
+0.033); full − context_1001 HepG2 −0.025, K562 −0.017 (both intervals below 0). Per RBP,
the two cell lines agree only weakly (42 RBPs in both; Spearman of the per-file differences
0.32 for the primary comparison, −0.09 for context_1001 − window), as expected with a median of
76 sites per file.

**By gene length** (`strata_summary.csv`, AUROC): full − window +0.016 (−0.009, +0.041) for
genes of 5–7 kb (46 RBPs), −0.001 (−0.020, +0.017) for 7–9 kb (68), −0.016 (−0.036, +0.003)
for > 9 kb (65); full − context_1001 −0.014, −0.019, −0.034 (the last −0.048 to −0.021). Fewer
than 15 RBPs have enough sites in genes below 5 kb. **By region**: introns (83 RBPs) follow the
overall pattern (full − window +0.007, full − context_1001 −0.015, context_1001 − window
+0.023); CDS, 5′ and 3′ UTR have 15–27 RBPs each and wide
intervals.

**Robustness.**
- Without the 33 RBPs whose files have < 20 positives: full − window −0.002 (−0.014, +0.010);
  context_1001 − window +0.020 (+0.008, +0.032); full − context_1001 −0.022 (−0.029, −0.015).
- Pooled within-group concordance over all 5,991 matched groups (9,171 pairs, gene bootstrap):
  window 0.473, context_1001 0.502, full 0.456; context_1001 − window +0.029 (+0.005, +0.051);
  full − context_1001 −0.046 (−0.064, −0.028); full − window −0.017 (−0.042, +0.006).
- Two inputs (one 201-nt window in each of HepG2 FUBP3 and K562 SMNDC1) overflow inside
  HydraRNA in float16 and were encoded in bfloat16; without them the two files' primary
  differences move from +0.014 to +0.016 and from −0.018 to −0.017.
- The gain of context_1001 is not a drift toward chance: the mean distance from 0.5 grows
  slightly (0.091 → 0.099) and the gain does not depend on how far below 0.5 the window was
  (Spearman 0.005).
- Proteins in CORAL's training fold (36 RBPs) vs not (59): context_1001 − window +0.014
  (−0.009, +0.038) vs +0.034 (+0.020, +0.049); full − window −0.006 vs +0.017 (+0.001, +0.032).

**Scores.** Whole-gene and 1,001-nt scores are highly correlated (median per-file Spearman
0.91), each less so with the isolated window (0.68 and 0.73); HydraRNA and DNABERT-2 CORAL
agree little (0.15).

Figures: `full_length/conditions.png` (mean metric per condition, subsets, cell lines),
`difference_distribution.png` (every file's difference and the mean), `strata_gene_length.png`,
`strata_region.png`, `auroc_full_context_vs_window_201.png`, `mean_metrics.png`,
`margin_change_full_context_vs_window_201.png`.

## 3. Experiment 2: longer genes, growing site-centred windows

**Data.** 99,960 sites (49,980 positives; 357 positives and 357 matched negatives in each of
the 140 files) in 9,515 genes (median 58 kb, IQR 30–119 kb, up to 2.3 Mb); HepG2 44,982,
K562 54,978 sites. 99,957 of them are scored by every reference too (3 negatives of HepG2
FUBP3, HNRNPA1 and HNRNPU have no DNABERT-2 1,001-nt score), and all comparisons use these
99,957. Positives are 90.6% intronic (CDS 5.8%, 3′ UTR 2.7%, 5′ UTR 0.8%). Unlike Experiment
1, centring is balanced: the 10,239-nt window fits without a shift for 84.6% of positives and
84.1% of negatives. No file has fewer than 20 positives.

**Run.** Array 24940365 (140 tasks, preemptable rtx4090 queue, at most 4 GPUs at a time):
8.6 GPU-hours in total, 2 h 37 min wall time, 3.0–7.6 min per file, no failure or requeue.
HydraRNA encoded 1.53 G nt (20 M, 100 M, 407 M and 1,000 M nt for the four conditions;
2.24 GPU-hours for `context_10239` alone) at 113,000–130,000 nt/s, with at most 4.3 GiB of
GPU memory. Only the 201 states of each slice were kept, on node-local disk, and deleted after
scoring; the predictions take 5.9 GiB. Every condition scored the same sites with the same 201
nt in every file, and every slice equals its prepared L201 window. Within a file, no two
slices from different coordinates have the same 201 nt, so the state-key check had nothing to
compare here. The 714 HepG2 SND1 sites scored again inside the subset match the pilot's full
run (margins identical for 90–99% of sites per condition, largest difference 0.001).

**Mean over RBPs per source** (`summary.csv`; AUROC all sites / centred / isolated; balanced
classes, so AUPRC is 0.5 at chance):

| source | AUROC all | centred | isolated | within-group AUROC | within-gene AUROC | AUPRC |
|---|---|---|---|---|---|---|
| HydraRNA `window_201` | 0.452 | 0.448 | 0.452 | 0.451 | 0.451 | 0.464 |
| HydraRNA `context_1001` | 0.449 | 0.444 | 0.446 | 0.445 | 0.445 | 0.463 |
| HydraRNA `context_4095` | 0.447 | 0.441 | 0.444 | 0.441 | 0.441 | 0.462 |
| HydraRNA `context_10239` | 0.448 | 0.444 | 0.445 | 0.443 | 0.441 | 0.462 |
| RNA-FM 201 alone | 0.473 | 0.467 | 0.471 | 0.471 | 0.471 | 0.480 |
| RNA-FM 201 cut from 1,001 | 0.470 | 0.463 | 0.463 | 0.468 | 0.468 | 0.477 |
| DNABERT-2 CORAL, 201 nt | 0.481 | 0.480 | 0.479 | 0.481 | 0.481 | 0.492 |
| DNABERT-2 CORAL, 1,001 nt | 0.495 | 0.487 | 0.489 | 0.490 | 0.487 | 0.517 |

**Paired differences** (mean over 98 RBPs, 95% t interval; RBPs above 0; Wilcoxon p):

| comparison | AUROC, all sites | centred | isolated | within-group AUROC | within-gene AUROC |
|---|---|---|---|---|---|
| **context_10239 − window_201** (primary) | **−0.004 (−0.011, +0.004)**; 51/98; p = 0.63 | −0.004 (−0.012, +0.003); 49/98 | −0.007 (−0.014, −0.001); 43/98 | −0.008 (−0.017, +0.000) | −0.010 (−0.019, −0.001) |
| context_4095 − window_201 | −0.004 (−0.011, +0.003); 50/98; p = 0.35 | −0.006 (−0.013, +0.001) | −0.009 (−0.015, −0.003) | −0.010 (−0.017, −0.002) | −0.010 (−0.018, −0.002) |
| context_1001 − window_201 | −0.002 (−0.009, +0.004); 52/98; p = 0.75 | −0.004 (−0.011, +0.003) | −0.007 (−0.013, −0.000) | −0.006 (−0.014, +0.002) | −0.006 (−0.014, +0.002) |
| context_10239 − context_4095 | +0.001 (−0.002, +0.003); 52/98; p = 0.35 | +0.002 (−0.001, +0.005); 63/98 | +0.002 (−0.001, +0.004) | +0.001 (−0.003, +0.005) | +0.000 (−0.004, +0.005) |
| context_4095 − context_1001 | −0.002 (−0.004, −0.000); 37/98; p = 0.012 | −0.002 (−0.004, −0.001) | −0.002 (−0.004, −0.000) | −0.004 (−0.007, −0.001) | −0.004 (−0.007, −0.001) |
| window_201 − RNA-FM 201 alone | −0.021 (−0.033, −0.010) | −0.019 (−0.031, −0.008) | −0.019 (−0.029, −0.008) | −0.020 (−0.032, −0.008) | −0.020 (−0.032, −0.007) |
| context_1001 − RNA-FM 201 cut from 1,001 | −0.021 (−0.033, −0.010) | −0.019 (−0.031, −0.007) | −0.017 (−0.028, −0.007) | −0.023 (−0.036, −0.011) | −0.024 (−0.037, −0.011) |
| window_201 − DNABERT-2 201 | −0.029 (−0.042, −0.016) | −0.032 (−0.045, −0.019) | −0.027 (−0.039, −0.015) | −0.030 (−0.043, −0.016) | −0.030 (−0.045, −0.015) |

**Context length** (`conditions.png`). The mean AUROC is flat along the ladder: 0.452, 0.449,
0.447, 0.448 for 201, 1,001, 4,095 and 10,239 nt. Each step changes it by at most 0.002 on
average; the only step whose interval excludes 0 is 1,001 → 4,095 nt (−0.002). Within matched
groups and genes, every context's point estimate is 0.006–0.010 below the isolated window
(three of the six intervals include 0).

**Distribution over RBPs.** The average hides large per-RBP effects. Per file, the
primary difference has a standard deviation of 0.038 against a mean bootstrap standard error of
0.017 (between-file τ = 0.034, I² = 0.79; `report_heterogeneity.json`). 53 of 140 files have
an interval that excludes 0 (26 up, 27 down; about 7 would by chance), and 27 move by more than
0.05. The largest per-file effects are U2AF2 (−0.101 in K562, −0.096 in HepG2), IGF2BP3 HepG2
(−0.099), NONO and SAFB2 K562 (−0.08), GRWD1 (+0.088), ILF3 (+0.071), SND1 (+0.070) and PPIG
(+0.064) in HepG2, and HNRNPM in K562 (+0.068). For the 42 RBPs measured in both cell lines
the per-file differences correlate (Spearman 0.53, p = 0.0003; same sign in 74%), more than in
Experiment 1 (0.32). Some effects replicate closely: U2AF2 (−0.096 / −0.101), HNRNPA1 (−0.070
/ −0.072), DDX3X (−0.061 / −0.070) and PTBP1 (−0.067 / −0.048) lose in both cell lines, XRN2
(+0.045 / +0.046), SF3B4 (+0.057 / +0.026) and SMNDC1 (+0.047 / +0.032) gain in both. Others
do not: ILF3 and SND1 are near 0 in K562 (−0.002, −0.006), and HNRNPM loses in HepG2 (−0.046,
−0.089 to −0.005) while it gains in K562. GRWD1, IGF2BP3, PPIG, NONO and SAFB2 are measured in
one cell line only. In Experiment 1 no between-file heterogeneity is detectable (τ = 0; per-file
SD 0.067 against a mean bootstrap standard error of 0.064).

**By cell line** (AUROC, all sites): context_10239 − window HepG2 +0.005 (−0.006, +0.016),
K562 −0.009 (−0.016, −0.001); context_1001 − window HepG2 +0.007 (−0.004, +0.018), K562 −0.008
(−0.015, −0.001); context_4095 − window HepG2 +0.004, K562 −0.010 (−0.017, −0.002). The
K562 losses are detectable, the HepG2 gains are not.

**By gene length** (`strata_gene_length.png`; AUROC difference vs `window_201`, RBPs with ≥ 10
positives in the stratum):

| gene length | n RBPs | context_1001 | context_4095 | context_10239 |
|---|---|---|---|---|
| 10–20 kb | 79 | +0.019 (+0.003, +0.035) | +0.011 (−0.005, +0.028) | −0.004 (−0.022, +0.014) |
| 20–50 kb | 98 | +0.004 (−0.006, +0.013) | +0.002 (−0.008, +0.011) | −0.005 (−0.015, +0.006) |
| 50–100 kb | 98 | −0.007 (−0.015, +0.000) | −0.008 (−0.016, −0.001) | −0.007 (−0.016, +0.001) |
| 100–300 kb | 98 | −0.001 (−0.009, +0.007) | −0.003 (−0.012, +0.005) | −0.001 (−0.009, +0.007) |
| > 300 kb | 98 | −0.012 (−0.023, −0.002) | −0.013 (−0.024, −0.002) | −0.008 (−0.019, +0.003) |

Only the 1,001-nt context changes clearly with gene length: +0.019 in 10–20 kb genes, around
0 between 20 and 300 kb (not monotonic) and −0.012 above 300 kb. The 10,239-nt context shows no
gradient (−0.001 to −0.008 in every bin) and in 10–20 kb genes is below the 1,001-nt context
(−0.024, −0.036 to −0.011). In genes above 300 kb, 10,239 nt is slightly above 4,095 nt
(+0.005, +0.001 to +0.009). The 1-kb gain in the shortest genes resembles Experiment 1's gain
in its even shorter genes.

**By region** (`strata_region.png`): in introns (98 RBPs, 91% of positives) every context is
slightly below the window (−0.005, −0.007, −0.005; all intervals include 0). In CDS (68 RBPs) a
1,001-nt context helps clearly (+0.043, +0.022 to +0.063; AUROC 0.506 → 0.549) and 4,095 nt
still does (+0.033), but 10,239 nt loses it again (+0.001; −0.032 against 4,095 nt). 3′ UTR
(42 RBPs) shows no clear effect; 5′ UTR has only 5 RBPs.

**Robustness.**
- Pooled within-group concordance over all 42,637 matched groups (72,159 pairs, gene
  bootstrap): window 0.451 (0.445–0.456), 1,001 nt 0.446, 4,095 nt 0.442, 10,239 nt 0.444;
  context_10239 − window −0.007 (−0.012, −0.001), context_1001 − window −0.005 (−0.010,
  −0.000). Within matched groups, context makes the ranking slightly worse, not better.
- Eight inputs overflowed in float16 and were encoded in bfloat16 (5 isolated windows, 1 input
  of each context; 8 K562 sites, 7 of them negatives); dropping them changes each file's
  primary difference by at most 0.0009.
- No drift toward chance: the mean distance from 0.5 grows slightly with context (0.064 →
  0.066–0.068) and the change does not depend on how far below 0.5 the window was (Spearman
  −0.07, p = 0.52).
- Proteins in CORAL's training fold (36 RBPs) vs not (59): context_10239 − window −0.018
  (−0.033, −0.004) vs +0.004 (−0.003, +0.012). The same direction as in Experiment 1;
  exploratory.
- The same pattern in the reference models, on the same sites (`report_reference_context.json`):
  RNA-FM CORAL's 1,001-nt context changes the AUROC by −0.003 (−0.010, +0.004) here but by
  +0.015 (+0.002, +0.028) in Experiment 1's genes; DNABERT-2 CORAL on the 1,001-nt window
  (its head sees all 1,001 nt) gains +0.015 (+0.006, +0.023) here and +0.056 (+0.031, +0.081)
  there.

**Scores.** The three contexts give nearly the same ranking (median per-file Spearman 0.96
between neighbouring lengths); each agrees less with the isolated window (0.66–0.69). HydraRNA
and RNA-FM CORAL on the same 201 nt agree moderately (0.58), HydraRNA and DNABERT-2 CORAL
hardly (0.16).

Figures in `increasing_context_100k/`: `conditions.png` (metric per condition, i.e. per
context length, by subset and cell line), `difference_distribution.png`,
`strata_gene_length.png`, `strata_region.png`, `auroc_context_10239_vs_window_201.png`,
`margin_change_context_10239_vs_window_201.png`, `mean_metrics.png`.

## 4. Observed findings and hypotheses

**Observed (this data, this checkpoint):**

1. **No average gain from long context.** Whole-gene context (Experiment 1: +0.008, −0.006 to
   +0.022) and a 10,239-nt window (Experiment 2: −0.004, −0.011 to +0.004) do not change the
   mean AUROC over RBPs detectably against the 201 nt encoded alone. The intervals exclude
   mean gains above 0.022 (Experiment 1) and 0.004 (Experiment 2).
2. **No detectable average gain beyond about 1 kb.** Whole gene − 1,001 nt −0.019 (Experiment
   1); 4,095 − 1,001 nt −0.002 and 10,239 − 4,095 nt +0.001 (Experiment 2). Small exceptions:
   10,239 − 4,095 nt is +0.005 (+0.001, +0.009) in genes above 300 kb and +0.002 on centred
   sites (63 of 98 RBPs above 0, Wilcoxon p = 0.029).
3. **A 1-kb context helps only at some sites.** +0.027 in Experiment 1's short genes, +0.019 in
   Experiment 2's genes below 20 kb, +0.043 at Experiment 2's CDS sites; around 0 or slightly
   negative in introns of long genes (−0.005) and in genes above 300 kb (−0.012). RNA-FM
   CORAL's 1-kb context shows the same split on the same sites (+0.015 vs −0.003).
4. **Matched comparisons show no gain from long context either.** Within matched (gene ×
   region × centre base) groups, the whole gene is −0.007 (−0.028, +0.014) against the window
   in Experiment 1, and in Experiment 2 every context scores slightly below the window
   (within-group AUROC −0.006 to −0.010, three of six intervals including 0; pooled
   concordance −0.005 to −0.009, all intervals below 0). Only the 1-kb context of Experiment 1
   keeps a gain within groups (per RBP +0.020, −0.0005 to +0.040; pooled +0.029, +0.005 to
   +0.051). The results hold on centred sites (far from gene ends) and on isolated positives.
5. **Strong per-RBP effects, partly reproducible.** In Experiment 2 the per-file effect of a
   10-kb context varies far beyond sampling error (τ = 0.034, I² = 0.79), and the per-RBP
   effects correlate between HepG2 and K562 (Spearman 0.53). Some replicate closely (U2AF2
   about −0.10 and HNRNPA1, DDX3X and PTBP1 −0.05 to −0.07 in both cell lines; XRN2 +0.05 in
   both), others do not (HNRNPM changes sign between the two). In Experiment 1 no heterogeneity is detectable
   (τ = 0).
6. **HydraRNA-CORAL is at or below chance.** In Experiment 2 every condition ranks eCLIP
   positives below negatives on average (mean AUROC 0.447–0.452; 81–82 of 98 RBPs below 0.5),
   below RNA-FM CORAL (−0.021) and DNABERT-2 CORAL (−0.029) on the same sites. In Experiment 1
   only `window_201` is clearly below 0.5 (0.474); `context_1001` (0.501) and `full_context`
   (0.482) are at chance within their intervals, and DNABERT-2 CORAL on 1,001 nt is the only
   source above it (0.552). Context moves the mean distance from 0.5 by at most 0.013
   (Experiment 1, whole gene: 0.091 → 0.104) and by at most 0.005 in Experiment 2.
7. **Cell lines differ slightly.** Long context is +0.005 in HepG2 and −0.009 in K562
   (Experiment 2); RBPs whose protein was in CORAL's training fold lose more (−0.018) than the
   others (+0.004). Both are exploratory splits.

**Hypotheses (not tested here):**

1. **The head cannot use what context adds.** The checkpoint's head learned to read
   whole-transcript states for an interaction label. Context does change the 201 states (scores
   move: Spearman 0.66–0.73 between window and context), but perhaps in directions the head was
   not trained to map to eCLIP binding. A probe or a head trained on eCLIP states from each
   condition would test this; it was out of scope here.
2. **Short isolated inputs are out of distribution for HydraRNA.** HydraRNA was pretrained on
   long sequences; a 201-nt input may give atypical states (7 of the 10 float16 overflows were
   isolated 201-nt windows). This would make `window_201` a weak baseline in some genes and
   explain part of the 1-kb gain, but not why longer contexts add nothing.
3. **Exonic context carries the useful signal.** The 1-kb gain is largest at CDS sites and in
   short genes, where a 1-kb window covers mostly exon and splice sites; longer windows around
   exons add intron, and the CDS gain disappears at 10 kb. Context may help by revealing exon
   structure near the site rather than through long-range RNA features.
4. **Distant sequence dilutes local information.** As the input grows, each nucleotide's state
   mixes in more distant sequence; for a head that relies on local features this may add noise.
   The flat 4,095 → 10,239 nt step suggests that the effect saturates.
5. **RBP-specific effects reflect binding biology or label artefacts.** The per-RBP effects
   that replicate across cell lines (U2AF2, PTBP1, HNRNPA1, DDX3X down; XRN2, SF3B4, SMNDC1
   up) might follow binding preferences: U2AF2 and PTBP1 bind pyrimidine tracts near 3′ splice
   sites, a local motif that a short window already holds and that long context could dilute.
   They might also reflect differences in how negatives were drawn per RBP. Not tested.
6. **The below-chance level comes from how negatives were matched,** not from context: the
   negatives share gene, region and centre base with the positives but lie at least 512 nt
   from every crosslink, so features of crosslink-dense regions might push positives down for
   a model not trained on eCLIP. Not tested here (open question of 2026-12-12 06:55 in
   `docs/HANDOFF.md`).

## 5. Limitations

- **One model, one checkpoint.** Everything rests on epoch 3 of a single training run (one
  fold, one seed). Another seed or epoch could rank differently; the epoch was chosen on the
  fold's validation pairs, which is independent of eCLIP but still one choice.
- **Task and domain shift.** The model was trained to say whether a protein and a whole mature
  transcript interact, with `<s>`/`</s>` present. Here it scores 201 nt of pre-mRNA per site,
  without special tokens, for a crosslink label. All conditions share this shift, so the
  comparison between them is fair, but the absolute level (at or below chance) says little about
  what HydraRNA's context could do for a model trained on eCLIP sites.
- **Near-chance baseline.** Differences of a few AUROC points or less between rankers near 0.5 can come
  from how context changes scores in general rather than from better use of the site. The
  distance-from-chance check argues against a pure drift to 0.5, but does not prove that the
  ranking became more informative in a biological sense.
- **Experiment 1 covers 1.15% of sites.** Its short genes are unusual (more exonic positives,
  more gene-end shifts for negatives, many small files: 38 of 140 with < 20 positives), so its
  results need not hold for typical genes. Experiment 2 is the representative one, but it never
  shows HydraRNA a whole gene.
- **Experiment 2 is a subset.** 99,960 of 1,156,622 eligible sites (357 positives per file),
  chosen because all sites would have cost about 56.5 GPU-hours. It matches the full set on
  region, gene length and centring, and the mean over RBPs is precise, but per-RBP intervals are
  about 3–4 times wider than they would be with all sites (estimated from the site counts).
- **Position is confounded with context.** Longer inputs place the 201 nt further from the
  input's ends (in the middle of a 10,239-nt input, at a variable place in a whole gene).
  HydraRNA has no position embeddings, but its states can still depend on the distance from the
  ends. The design cannot separate "more sequence" from "further from an edge".
- **Gene ends.** Near a gene end the window is shifted inward and the site is no longer in the
  middle. In Experiment 1 negatives are shifted more often than positives (Experiment 2 is
  balanced). The centred subset removes these sites; it is the cleaner comparison but holds
  fewer sites.
- **Special tokens dropped.** Removing `<s>`/`</s>` from the head's input differs from training
  in every condition alike; keeping them would have passed a summary of the whole input to the
  head and broken the "same 201 nt" design.
- **Numerical details.** HydraRNA ran in float16; batched and one-by-one encodings differ by
  0.031–0.094 at most per check (a few float16 steps), and scores of the same site in two runs
  differ by at most 0.001 in margin. A few inputs (2 in Experiment 1, 8 in Experiment 2)
  overflowed in float16 and were encoded in bfloat16; dropping them changes the results only in
  the third decimal.
- **Within-group AUROC is not pair concordance.** The raw files have no pair ids; the (gene,
  region, centre base) groups are exactly 1:1, so the within-group AUROC is the concordance over
  those groups, but a group can hold several positives and negatives.
- **Statistics.** Gene-bootstrap intervals per file treat genes as independent, while test genes
  of one RBP are training genes of another (the splits are per RBP and cell line); this does not
  matter for an untrained-on-eCLIP model but would for an eCLIP-trained one. No correction for
  multiple comparisons; secondary, stratified and per-RBP results are descriptive. RBPs measured
  in both cell lines count once in the means.
- **Genes with N.** 19 Experiment 2 genes contain N, which is in HydraRNA's vocabulary and was
  passed as its own token; sites in or near such stretches were not removed.
- **References.** RNA-FM CORAL (the collaborator's epoch 4) and DNABERT-2 CORAL were trained on the same
  kind of data and are near chance too; they show where HydraRNA-CORAL stands, not what a good
  eCLIP model would score.

## 6. Reproducibility

- Code: `src/coral_pipeline/hydra_rna_context.py` (sites, inputs, subset),
  `scripts/encode_hydra_rna_context.py` (encoding, HydraRNA environment),
  `src/coral_pipeline/hydra_rna_context_score.py` (head), `hydra_rna_context_compare.py`
  (statistics, figures); config `conf/coral_hydra_rna_context.yaml` (experiments
  `full_length`, `increasing_context`, `increasing_context_100k`).
- Jobs: Experiment 1 encoding and scoring 24938551 (stopped on the float16 overflow), 24938774
  (encoding finished; out of GPU memory in the head at 64 slices per call), 24939127 (scoring,
  completed); Experiment 2 pilot 24938813; Experiment 2 subset array 24940365 (140 tasks).
- Checks run: unit tests of the three modules (scoring against a direct model call, refusal of
  unfinished or foreign stores, subset balance); every slice equal to the prepared L201 window
  in every condition; every gene equal to the genome; batched vs one-by-one encoding at most
  0.031–0.094 apart per check (Experiment 1 0.031–0.039, states up to about 23); the subset's
  HepG2 SND1 sites equal the pilot's scores within 0.001; the shared comparison code reproduces
  the published RNA-FM context results byte for byte.
- Report analyses beyond the comparison (fallback sensitivity, distance from chance, pooled
  within-group concordance, cell-line agreement, score correlations, between-file
  heterogeneity, the reference models' own context effects): `report_scripts/` and
  `report_extras.json`, `report_heterogeneity.json`, `report_reference_context.json` in each
  experiment's results folder. The Experiment 2 per-site table they read is on scratch
  (`<scratch>/coral_hydra_rna_context/eclip_test/increasing_context_100k/report_sites.parquet`,
  deleted after 30 days; `collect_sites.py` rebuilds it).
