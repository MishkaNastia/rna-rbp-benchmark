# Research audit of the released results

**2026-12-16.** An audit of the four experiments this repository releases, restricted to the
results that are actually in it: the CSVs under `figures/` and the tables under `results/`.
Nothing else is cited. Where a conclusion would need a table that neither tree holds, the
conclusion is not drawn here, and the gap is named in §9.

Every number below carries an id in brackets, e.g. `[E2-gain-rna_fm]`. That id is one row of
[results/audit/audit_claims.csv](../results/audit/audit_claims.csv), which gives the file, the
rows, the column and the reduction the number came from. `python scripts/audit.py` re-derives
all of them from the sources and fails if any value in this document, or in that table, no
longer matches (§10).

---

## 1 · Scope

**Audited.** The four experiments of [README.md](../README.md), through the tables that back
them:

| experiment | what the released tables cover |
|---|---|
| 1 · CORAL validation and encoder replacement | four frozen encoders on one CORAL validation fold, plus the released checkpoint on another |
| 2 · Linear probing | 63 HepG2 RBPs, five feature sets, one L2 probe per RBP, scored once on test |
| 3 · Zero-shot CORAL on eCLIP, and window length | eight runs over the same matched eCLIP sites |
| 4 · Extended sequence context | three paired context experiments, each inside its own subset |

**Not audited, and deliberately absent.** MuSIC, the failure-mode analysis, the motif and
GC work, the heterogeneity analysis, the protein-swap matrix and a collaborator's probe suite
are all outside `figures/` and `results/`. They are not summarised, cited or scored here, even
where `appendix/` or `docs/` reports them. An earlier whole-project retrospective that does
cover them is `appendix/research_audit/`; this audit does not inherit its claims, and where the
two disagree, the number re-derived from a released table is the one stated here.

**Sources.** 18 tables, listed with their size and SHA-256 in
[results/audit/audit_sources.csv](../results/audit/audit_sources.csv). Sixteen are tracked by
Git. Two are not: `results/probing/selection/split_counts.csv` and `split_overlaps.csv`, the
dataset tables of §2, exist on the machine that ran step 1 of the probing pipeline but not in a
fresh clone, so §2's numbers reproduce only where that step's output is kept.

---

## 2 · The dataset the probes are fitted on

From the two selection tables that step 1 of `docs/PROBING.md` wrote.

- **63 [D-rbps]** HepG2 RBPs, three splits each, **189 [D-splits]** RBP-and-split combinations,
  **5,190,184 [D-windows]** 201-nt windows in all.
- **Classes are exactly balanced everywhere.** The positive share of an RBP and split is never
  below **0.5000 [D-balance-min]** and never above **0.5000 [D-balance-max]**, so 0.5 is the
  chance level of AUROC and AUPRC for every probe.
- **No gene is in two splits.** The largest number of gene ids any two splits of one RBP share
  is **0 [D-shared-genes]**.
- **Three leakage channels survive that split, and all three are measured.** Of the test
  windows of an RBP, **0.0220 [D-shared-sequence]** (2.2 %) repeat a sequence that the same
  RBP's training split also holds and **0.00260 [D-same-position]** (0.26 %) sit at a position
  it holds; **0.2909 [D-homologues]** (29 %) of test genes have a homologue in training.
  The first of these is controlled in experiment 2 (`auroc_clean`); the other two are not.

---

## 3 · Experiment 1 · CORAL validation and encoder replacement

CORAL's cross-attention head trained on four frozen RNA/DNA encoders and scored on fold 256 of
`componentwise_splits_60_80` — **3,744 [E1-pairs-256]** validation pairs — and, separately, the
released CORAL checkpoint on fold 2161, **4,196 [E1-pairs-2161]** pairs.
**4 [E1-encoders]** encoders, one run each.

| encoder | epoch | accuracy | MCC |
|---|---:|---:|---:|
| RNA-FM | 4 [E1-epoch-rna_fm] | 0.8032 [E1-acc-rna_fm] | 0.6170 [E1-mcc-rna_fm] |
| DNABERT-2 | 3 [E1-epoch-dnabert2] | 0.7877 [E1-acc-dnabert2] | 0.5822 [E1-mcc-dnabert2] |
| RiNALMo-mega | 4 [E1-epoch-rinalmo] | 0.7682 [E1-acc-rinalmo] | 0.5364 [E1-mcc-rinalmo] |
| HydraRNA | 3 [E1-epoch-hydra_rna] | 0.7543 [E1-acc-hydra_rna] | 0.5182 [E1-mcc-hydra_rna] |

The released checkpoint on fold 2161: accuracy **0.9087 [E1-released-accuracy]**, MCC
**0.8220 [E1-released-mcc]**, AUROC **0.9578 [E1-released-auroc]**.

**What the tables support.** A CORAL head trains to well above chance on CORAL's own pairs with
any of the four encoders, and the four reach a different quality in the order above.

**What they do not support, from the same tables.**

1. **The epoch is chosen on the split it is reported on**, and there is no test split for this
   task, so every panel-A number is selection-optimistic rather than held out.
2. **RNA-FM's selected epoch is a spike.** Its nine unselected epochs average
   **0.4643 [E1-spike-mean]** MCC with an sd of **0.0368 [E1-spike-sd]**, so the reported
   0.6170 sits over four sd above the rest of its own run. The ranking rests on one epoch of
   one run.
3. **Panel B cannot be read as generalisation.** **0.8227 [E1-seen-2161]** of fold 2161's
   validation positives are pairs the released checkpoint had already seen as positives in
   training; the equivalent share for fold 256 is **0.7051 [E1-seen-256]**. No validation
   negative of either fold was a training positive (**0 [E1-seen-negatives]**), so the overlap
   is one-sided — exactly the direction that inflates a classification metric.
4. **The two panels are different folds** and nothing in the released tables makes them
   comparable. `figures/README.md` says this too; the audit confirms it from the fold table.
5. **n = 1 per encoder.** One run, one fold, one seed each: the released tables contain no
   replicate, so no interval is computable, and none is reported.

---

## 4 · Experiment 2 · Linear probing

One L2 logistic probe per RBP and feature set on frozen final-layer embeddings of the target
nucleotide, against a positional one-hot baseline; **315 [E2-probes]** probes,
**515,370 [E2-windows]** test windows, a median of **924 [E2-genes]** test genes per RBP. The
statistics stage re-read the saved predictions and reproduces the published per-RBP table
exactly: the largest absolute difference is **0.00000 [E2-published-gap]**.

| feature set | mean test AUROC | 95 % t-interval |
|---|---:|---|
| RNA-FM target | 0.7902 [E2-mean-rna_fm] | [0.7779 [E2-ci-low-rna_fm], 0.8024 [E2-ci-high-rna_fm]] |
| RiNALMo-mega target | 0.7864 [E2-mean-rinalmo] | [0.7741 [E2-ci-low-rinalmo], 0.7988 [E2-ci-high-rinalmo]] |
| HydraRNA target | 0.7825 [E2-mean-hydra_rna] | [0.7704 [E2-ci-low-hydra_rna], 0.7947 [E2-ci-high-hydra_rna]] |
| **positional one-hot** | **0.7551 [E2-mean-onehot]** | [0.7410 [E2-ci-low-onehot], 0.7692 [E2-ci-high-onehot]] |
| DNABERT-2 target | 0.7422 [E2-mean-dnabert2] | [0.7292 [E2-ci-low-dnabert2], 0.7551 [E2-ci-high-dnabert2]] |

Paired over the same 63 RBPs, against one-hot:

| feature set | difference | RBPs better | after removing near-duplicate test windows |
|---|---:|---:|---:|
| RNA-FM | +0.0351 [E2-gain-rna_fm] | 62 [E2-gain-rbps-rna_fm] | +0.0347 [E2-gain-clean-rna_fm] |
| RiNALMo-mega | +0.0314 [E2-gain-rinalmo] | 62 [E2-gain-rbps-rinalmo] | +0.0309 [E2-gain-clean-rinalmo] |
| HydraRNA | +0.0275 [E2-gain-hydra_rna] | 57 [E2-gain-rbps-hydra_rna] | +0.0271 [E2-gain-clean-hydra_rna] |
| DNABERT-2 | -0.0129 [E2-gain-dnabert2] | 17 [E2-gain-rbps-dnabert2] | -0.0134 [E2-gain-clean-dnabert2] |

**What the tables support.** This is the most robust positive result the repository releases.
The largest Holm-adjusted p of the four confirmatory contrasts is
**4.0e-05 [E2-gain-holm]**; widening the interval to resample RBPs *and* genes within RBPs
still excludes zero (**0.0297 [E2-gain-two-level-low]** to
**0.0407 [E2-gain-two-level-high]**); the measured near-duplicate leakage moves the RNA-FM gain
by 0.0004; and the result replicates across the two halves of its own history — the 15 RBPs
reported first give **+0.0435 [E2-gain-first15]** and the 48 added afterwards
**+0.0325 [E2-gain-other48]**. The figure's own CSV agrees with the statistics tables to the
digit (**0.7902 [E2-figure-mean-rna_fm]**, **0.7551 [E2-figure-mean-onehot]**,
**63 [E2-figure-rbps]** RBPs).

**What they do not support.**

1. **The encoder ranking is not a result.** RNA-FM beats RiNALMo-mega by
   **0.0037 [E2-encoder-gap]**, under the 0.01 equivalence margin the statistics task declares,
   and the table flags that contrast `equivalent` and `practically_small`. One seed, one layer
   and one readout per encoder: nothing in the design separates encoders at this size.
2. **DNABERT-2's deficit is confounded with tokenisation**, not shown to be a property of the
   encoder: its BPE token spans several nucleotides where the RNA encoders read one.
3. **Composition is not controlled.** The released tables carry no GC-matched arm and no
   untrained-encoder control, so part of the +0.0351 may be composition the one-hot baseline
   cannot use. The evidence that would quantify it is not in these trees (§9).
4. **Two of the three leakage channels of §2 are untested here**: the controlled one is
   sequence repetition, not shared position and not homology.

---

## 5 · Experiment 3 · Zero-shot CORAL on eCLIP, and window length

Eight runs scored on the same **1,170,006 [E3-sites]** matched eCLIP test sites,
**140 [E3-experiments]** experiments, **98 [E3-rbps]** RBPs. An RBP's value is the mean over its
cell lines; the RBP is the statistical unit of every test.

| run | mean AUROC |
|---|---:|
| CORAL (released), 101 nt | 0.4722 [E3-auroc-l101] |
| CORAL (released), 201 nt | 0.4819 [E3-auroc-l201] |
| CORAL (released), 401 nt | 0.4793 [E3-auroc-l401] |
| CORAL (released), 801 nt | 0.4873 [E3-auroc-l801] |
| CORAL (released), 1,001 nt | 0.4962 [E3-auroc-l1001] |
| frozen DNABERT-2, 1,001 nt | 0.4997 [E3-auroc-frozen_dnabert2] |
| frozen RNA-FM, 1,001 nt | 0.4777 [E3-auroc-frozen_rna_fm] |
| frozen RiNALMo-mega, 1,001 nt | 0.4732 [E3-auroc-frozen_rinalmo] |

The figure's CSV and the statistics tables agree here too
(**0.4962 [E3-figure-auroc-l1001]**, **0.4997 [E3-figure-auroc-frozen_dnabert2]**).

**What the tables support, and it is the central finding of the release.** Every arm sits at or
below chance. **6 [E3-below-chance]** of the eight are below chance with Holm-adjusted
p < 0.05 and **0 [E3-above-chance]** are above it. The failure is not a few bad RBPs: at
101 nt, **96 [E3-experiments-below-101]** of the 140 experiments have their own interval
entirely below chance. No transferred model in this repository ranks eCLIP crosslink sites.

**Window length, carefully.** 1,001 nt beats 101 nt by
**+0.0240 [E3-length-gain]** AUROC, in **65 [E3-length-gain-rbps]** of 98 RBPs, and the slope
fitted inside each RBP is **+0.0059 [E3-length-slope]** per doubling. Three things bound that:

1. The gain only moves the arms *towards* chance; the best of them is still 0.4997.
2. **It is monotone in the mean only.** Of 98 RBPs, **0 [E3-length-monotone]** rise
   monotonically across all five window widths.
3. **Another metric moves the other way.** Macro-F1 falls by
   **-0.0085 [E3-length-slope-macro-f1]** per doubling over the same runs, so "longer is
   better" is a statement about AUROC, not about the classifier.

**The encoder ranking inverts between experiments.** In the fold-256 comparison of experiment 1
RNA-FM ranks first; here, on eCLIP, the frozen RNA-FM head is **-0.0219 [E3-encoder-rna-fm]**
below the frozen DNABERT-2 head and RiNALMo-mega **-0.0265 [E3-encoder-rinalmo]** below it.
Two tables, two orders: no encoder claim survives both.

**One dissociation worth stating.** The frozen DNABERT-2 head sits at chance on AUROC while its
AUPRC is **+0.0237 [E3-auprc-frozen-dnabert2]** above chance. Ranking and calibration-sensitive
summaries disagree for the same scores.

**Provenance caveat inside the figure.** The frozen RNA-FM head's 201-nt value,
**0.4733 [E3-rna-fm-201]**, comes from the context experiment's control arm, not from a
five-length ladder, which was never run for it. The CSV's `source` column says so, and it is
why only the released checkpoint has a full ladder.

---

## 6 · Experiment 4 · Extended sequence context

In every arm the readout is the same 201-nt slice; only how much the encoder reads around it
changes. Each contrast is paired inside its own subset over
**98 [E4-rbps]** RBPs; the three experiments are **not** comparable with one another, because
the subsets differ.

| encoder, subset | input | difference vs the 201-nt control | 95 % interval |
|---|---|---:|---|
| RNA-FM, whole benchmark | 1,001 nt | -0.00004 [E4-diff-rna-fm-1001] | [-0.0061 [E4-low-rna-fm-1001], 0.0061 [E4-high-rna-fm-1001]] |
| HydraRNA, full-gene subset | 1,001 nt | +0.02670 [E4-diff-hydra-full-1001] | [0.0143 [E4-low-hydra-full-1001], 0.0391 [E4-high-hydra-full-1001]] |
| HydraRNA, full-gene subset | whole pre-mRNA | +0.00793 [E4-diff-hydra-full-premrna] | [-0.0057 [E4-low-hydra-full-premrna], 0.0216 [E4-high-hydra-full-premrna]] |
| HydraRNA, long-gene subset | 1,001 nt | -0.00230 [E4-diff-hydra-10kb-1001] | [-0.0090 [E4-low-hydra-10kb-1001], 0.0044 [E4-high-hydra-10kb-1001]] |
| HydraRNA, long-gene subset | 4,095 nt | -0.00424 [E4-diff-hydra-10kb-4095] | [-0.0110 [E4-low-hydra-10kb-4095], 0.0025 [E4-high-hydra-10kb-4095]] |
| HydraRNA, long-gene subset | 10,239 nt | -0.00357 [E4-diff-hydra-10kb-10239] | [-0.0108 [E4-low-hydra-10kb-10239], 0.0037 [E4-high-hydra-10kb-10239]] |

**What the tables support.** RNA-FM's row is a precise null: the interval is tight and centred
on zero. Five of the six intervals include zero. The one that does not is HydraRNA's
1,001-nt arm on the full-gene subset, and it holds up on the subset of windows that no gene
boundary shifted (**+0.0262 [E4-centred-hydra-full-1001]**).

**What they do not support.**

1. **Reading more is not better even where it helps.** In the same full-gene experiment the
   whole pre-mRNA is **-0.01876 [E4-diff-hydra-full-premrna-vs-1001]** *below* the 1,001-nt
   arm, and widening to 4 kb or 10 kb on the long-gene subset does nothing.
2. **It is a comparison between below-chance rankers.** The best arm of the two context
   experiments reaches **0.5009 [E4-best-arm]** AUROC. A +0.027 difference between two rankings
   that do not rank is not a measured benefit of context.
3. **Receptive field is confounded with the readout's position** in the encoder's input, and no
   positional control arm is in these tables.
4. **Nothing here is corrected for multiplicity**, and the released CSVs carry an uncorrected
   Wilcoxon p only. Experiment 4 has no statistics-stage output in `results/` (§9).

---

## 7 · What the released results do and do not establish

**Established, on the released tables alone.**

1. Every transferred model in this repository fails to rank eCLIP crosslink sites: six of eight
   runs below chance, none above (§5).
2. Frozen pretrained RNA representations carry information a positional one-hot baseline does
   not: +0.0275 to +0.0351 AUROC, robust to the measured leakage and replicated across two
   halves of the panel (§4).
3. A CORAL head trains to far above chance on CORAL's own pairs with any of the four encoders
   (§3) — on a selection-optimistic split, and with most validation positives already seen in
   training for the released checkpoint.
4. Window length changes the zero-shot AUROC monotonically in the mean and in no single RBP,
   and macro-F1 moves the other way (§5).

**Not established here.**

- Which encoder is better. The two experiments that rank encoders rank them in opposite orders
  (§3, §5), and inside experiment 2 the top three are equivalent at the declared margin.
- That extended context helps, or that it does not: one arm of six is non-null, between
  below-chance rankers, on 1.15 % of the benchmark (§6).
- Any causal account of the failure. The analyses that address it — composition, protein
  identity, similarity to CORAL's training data — are not in `figures/` or `results/` and are
  out of scope by construction.

---

## 8 · Threats the released tables themselves make visible

| threat | where it shows | effect on a claim |
|---|---|---|
| epoch selected on the reported split | `fig1_coral_validation.csv`, `is_selected` | experiment 1's metrics are optimistic, size unknown |
| training/validation pair overlap | `fig1_coral_validation_folds.csv` | panel B is not a generalisation estimate |
| one run per encoder | `fig1_coral_validation.csv` | no interval exists for experiment 1 |
| shared sequence, shared position, homology between probing splits | `split_overlaps.csv` | only the first is controlled in experiment 2 |
| no GC or untrained-encoder control | absent from both trees | part of experiment 2's gain is unattributed |
| aggregation over cell lines before the test | `zero_shot_descriptives.csv`, `unit` | the unit is the RBP, not the experiment; 140 experiments give 98 units |
| context subsets differ per arm | `fig4_sequence_context_differences.csv`, `subset` | the rows of §6 must not be compared with each other |
| uncorrected p-values in experiment 4 | `fig4_sequence_context_differences.csv`, `wilcoxon_p` | one non-null arm out of six tested |

---

## 9 · Numbers the repository states that `figures/` and `results/` do not support

Found by looking for a source for every number in the release's own documentation. These are
not errors of fact — the evidence may exist elsewhere — but nothing in the two released trees
backs them, so this audit does not state them and a reader cannot check them from the release.

1. **The exon-specific context effect.** `figures/README.md` reports a CDS-only gain of
   +0.0425 and attributes it to the "strata rows" of
   `fig4_sequence_context_differences.csv`. That file has no stratum or region column, and no
   row of it is restricted to CDS: its `subset` takes only `all`, `centred` and `isolated`.
   No file in `figures/` or `results/` holds a per-region context result.
2. **The representation-level description of RNA-FM's null** — a rank correlation of 0.68
   between the two arms, a mean margin shift of −0.25, and 13–15 % of windows changing
   predicted class. None of these quantities is a column of any released table.
3. **The probing window count.** `figures/README.md` states 5,190,065 windows; the selection
   table gives **5,190,184 [D-windows]**, a difference of 119 windows. Only the second is
   derivable from a released table, and the dataset tables are themselves untracked (§1).
4. **The context experiment's site counts** (1,170,020 for RNA-FM; 13,398 and 99,960 for the
   HydraRNA subsets). The context CSVs record RBPs and experiments, not sites.
5. **Token-span and tokenisation figures** for DNABERT-2 (a mean of 5.74 nt), used to explain
   its probing deficit.
6. **The share of windows shifted at a gene boundary** (~0.4 %), used to qualify the one-hot
   comparison.

**Gaps in the trees, rather than in the prose.** Experiments 1 and 4 have no statistics-stage
output in `results/`: the available tables for them are the figure CSVs, whose intervals are
between-RBP only, with no two-level interval, no pre-declared contrast family and no
multiplicity correction — unlike experiments 2 and 3. Experiment 1 has no AUROC at all for the
four retrained heads, because the training loop never logged one.

---

## 10 · Reproducing this audit

All of it is CPU work on the repository's own files. It needs neither `RNA_BENCHMARK_ROOT` nor
a GPU; `pixi install && pixi shell` is enough.

```bash
python scripts/audit.py                     # derive every claim, then check it
python scripts/audit.py audit.stage=claims  # results/audit/audit_claims.csv + audit_sources.csv
python scripts/audit.py audit.stage=check   # re-derive and compare, writes audit_checks.csv
```

What `check` verifies, and fails on:

- every source table the audit cites is present;
- every claim re-derived from its source equals the value in `audit_claims.csv`;
- this document cites each claim it must, and quotes its value exactly as the table formats it;
- this document cites no id that the registry does not declare.

The claims are declared in [`src/analysis/audit/declared.py`](../src/analysis/audit/declared.py)
and resolved by [`src/analysis/audit/registry.py`](../src/analysis/audit/registry.py); the
registry's `SOURCES` is the whole list of tables the audit is permitted to read, which is how
the scope of §1 is enforced in code rather than by hand. Adding a claim means adding an entry
there with its file, rows, column and reduction: a number cannot enter this document without
one, and `audit.stage=check` is what keeps the document and the tables from drifting apart.

The tables behind the two experiments that have them are regenerated with
`python scripts/statistics.py` (needs the storage root), and the figure CSVs with
`python scripts/make_figures.py figures.stage=collect`; `figures.stage=check` compares each
figure CSV against the table it came from.
