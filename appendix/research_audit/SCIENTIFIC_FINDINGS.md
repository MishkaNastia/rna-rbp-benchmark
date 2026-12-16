# SCIENTIFIC_FINDINGS.md

**Synthesis of findings, interpretations, limitations and defensible conclusions for the
`rna-rbp-benchmark` project.**

Audit date 2026-12-15. Every number here is traceable through `EVIDENCE_INDEX.md` to a file,
a log entry, or an explicitly labelled recomputation. Claims are graded:

| Grade | Meaning |
|---|---|
| **[V]** | **Verified fact** — confirmed against an artifact on disk by this audit. |
| **[C]** | **Computed by the auditor** — newly calculated here from saved predictions or tables; the calculation is documented and repeatable. |
| **[D]** | **Documented only** — the project records it; **no artifact survives** (see `MISSING_INFORMATION.md` §1). |
| **[I]** | **Interpretation** — the auditor's reading of the evidence, not a measurement. |
| **[H]** | **Hypothesis** — consistent with the evidence, not established by it. |

People are referred to by role, never by name or cluster account: **collaborator A** built the
dataset (`rbpkit`) and ran three of the eight CORAL arms, **collaborator B** ran MuSIC, the ProtT5
embeddings and the probes' train/validation windows, **collaborator C** ran the rbpkit probe suite,
and **the author** ran everything else.

---

## 0 · The one-paragraph summary

This project built a 1.17-million-window benchmark for eCLIP crosslink-site discrimination in two
human cell lines and 98 RNA-binding proteins, and used it to test whether a published pair-level
RNA–protein interaction model (CORAL) and several pretrained RNA language models transfer to
site-level binding prediction. **They do not.** All eight zero-shot CORAL arms score at or below
chance (0.472–0.500 mean AUROC over RBPs), substituting RNA-specific encoders for CORAL's DNA
encoder makes it *worse*, and extending the receptive field does not help. Frozen embeddings of the
same encoders *do* contain linearly accessible site information (RNA-FM 0.790), but they beat a
positional one-hot baseline by only +0.035, and the signal is strictly local to the crosslinked
nucleotide. A joint model trained directly on this data (MuSIC, 0.763) does far better — but
permuting its protein embeddings between RBPs costs it nothing (0.764), and the project's own
composition-balanced re-analysis found that sequence composition alone reaches 0.67–0.71 out of
sample. **The defensible headline is a negative-transfer result with a composition confound that the
project identified itself and did not resolve.**

---

## 1 · What we know (verified facts)

### 1.1 The benchmark

**[V]** 1,170,024 windows at L201 (585,012 positive / 585,012 negative, exactly 1:1), 98 distinct
eCLIP RBPs (63 HepG2 ∪ 77 K562, 42 shared), 15,278 genes, 140 experiment files (RBP × cell line),
replicate 1 and the test split only. Five nested, site-aligned window sets at L = 101/201/401/801/1001
over the same sites. **90.3 % of windows are intronic pre-mRNA**, 5.9 % CDS, 2.8 % 3′UTR, 1.0 % 5′UTR.

**[V]** A positive is a single nucleotide at which ENCODE eCLIP recorded a crosslink. A negative is a
single nucleotide in **the same gene, the same region type, with the same centre base, at least 512 nt
from any crosslink**. Both are expanded to a window of L nt centred on the site; windows are shifted
inward rather than padded at gene boundaries.

**[C]** The matching is **lossy and region-biased**: 44.1 % of the positive quota (4,628,092 of
10.5 M) was discarded for want of a matched negative, and CDS/5′UTR/3′UTR retained only 17.7/19.9/18.5 %
against intron's 72.0 %. This is why a dataset drawn from ~75 %-intronic raw crosslinks is 90.3 %
intronic.

### 1.2 Every transferred model is at or below chance

**[V, C]** Mean AUROC over 98 RBPs (each RBP once; AUROC computed per RBP × cell line, averaged over
that RBP's cell lines, then averaged over RBPs). Independently recomputed by this audit from
`unify/predictions.parquet` and reproducing the project's own values to four decimal places:

| Run | Encoder | Training data | Mean AUROC | 95 % CI over RBPs | RBPs > 0.5 |
|---|---|---|---|---|---|
| `pretrained_dnabert2_l101` | DNABERT-2-117M | CORAL fold 1596 train+val | **0.4722** | [0.4658, 0.4788] | 17 |
| `pretrained_dnabert2_l201` | DNABERT-2-117M | " | **0.4819** | — | 26 |
| `pretrained_dnabert2_l401` | DNABERT-2-117M | " | **0.4793** | — | — |
| `pretrained_dnabert2_l801` | DNABERT-2-117M | " | **0.4873** | — | — |
| `pretrained_dnabert2_l1001` | DNABERT-2-117M | " | **0.4962** | [0.4881, 0.5047] | — |
| `frozen_dnabert2_l1001` | DNABERT-2-117M | CORAL fold 256 | **0.4997** | [0.4881, 0.5107] | — |
| `frozen_rna_fm_l1001` | RNA-FM | CORAL fold 256 | **0.4777** | [0.4630, 0.4925] | — |
| `frozen_rinalmo_l1001` | RiNALMo-mega | CORAL fold 256 | **0.4732** | [0.4592, 0.4872] | — |

**[C] Six of the eight runs are significantly *below* chance** — their 95 % interval over RBPs
excludes 0.5 from below. Only the two DNABERT-2 L1001 arms include 0.5.

**[V]** This is not uninformativeness but **systematic anti-correlation**: 61 of 98 RBPs are below
chance at 1001 nt; between 28 and 70 RBPs per variant have a confidence interval lying *entirely*
below 0.5; τ = 0.032–0.072 and I² = 0.958–0.988, with RMS signal 5–10× the noise floor.

**[C]** The pattern replicates across cell lines: for the 42 RBPs assayed in both, per-RBP AUROC
correlates at Spearman **0.628–0.867** between HepG2 and K562 (matching the project's documented
0.63–0.87). **The failure is reproducible and RBP-specific.**

**[C]** **17 RBPs are below 0.5 in all eight runs** — AGGF1, CSTF2, EIF3D, FKBP4, GTF2F1, HNRNPU,
HNRNPUL1, IGF2BP1, LSM11, NKRF, PPIL4, SND1, SRSF1, TROVE2, U2AF2, XRCC6, XRN2. **Exactly one RBP
(SUB1) is above 0.5 in all eight.**

**[V]** The worst RBPs are CORAL's own training hubs: EWSR1 0.350, HNRNPU 0.366, TAF15 0.383,
U2AF2 0.395. The best is SF3B4 at 0.643.

### 1.3 Four causes have been ruled out

**[V]** **Implementation error — ruled out.** The in-repo port reproduces collaborator A's QKI L201
predictions **bit-identically** (max Δ = 0.0 over 21,756 rows). The checkpoint is byte-identical to
the Zenodo release (sha256 `95ca515b…`) and is the trained one (validation MCC +0.62 at margin ≥ 0).

**[V]** **Label polarity — ruled out.** `label == is_crosslinked` was verified on QKI HepG2, QKI K562
and AUH HepG2.

**[V]** **Window correctness — ruled out.** An independent genome reconstruction, written against
separate code and reading the FASTA that the pipeline never touches, passed 996/996 checks at L201.

**[V]** **Negative-set contamination — ruled out as the cause.** Deleting 81 % of negatives (475,322
sites) buys at most **+0.047** AUROC.

**[V]** **Gene-overlap leakage — ruled out as the cause.** Gene overlap with CORAL's training RNAs
touches only 2.7–3.8 % of sites and is **exactly label-balanced** (familiarity label AUC = 0.500).

### 1.4 RNA-specific encoders are worse, not better

**[C]** Paired over the same 98 RBPs:

| Contrast | Difference | 95 % CI | p |
|---|---|---|---|
| RNA-FM − DNABERT-2 (both frozen, fold 256, L1001) | **−0.0219** | [−0.0372, −0.0066] | 0.0002 |
| RiNALMo-mega − DNABERT-2 | **−0.0265** | [−0.0403, −0.0126] | < 1e-4 |

**[V]** Per experiment, RiNALMo is significantly worse in **93 of 140** and RNA-FM in **81 of 140**.

### 1.5 Context: two different experiments, two different answers

This is the project's most easily misread result. **Three distinct things were tested.**

**(a) Window length, released CORAL, full benchmark. [C, V]** Lengthening the window raises AUROC
monotonically: L1001 − L101 = **+0.0240 [0.0147, 0.0333]**, p < 1e-4, 65/98 RBPs improved,
Spearman(length, mean AUROC) = 0.900. Per doubling: +0.0059 [+0.0030, +0.0089]. **But the ceiling is
chance** — the best arm is 0.4997, and macro-F1 moves the *other* way (−0.0085).

**(b) Receptive field at fixed readout, RNA-FM, full benchmark. [V]** Giving the encoder a 1,001-nt
context while reading out the same 201-nt slice changes nothing: **−0.00004** AUROC, fixed-RBP CI
± 0.0012, Wilcoxon p = 0.55, over 1,170,020 sites. **[I]** This is a stronger statement than "no
effect": the arms correlate only ρ = 0.68, margins shift by −0.25 on average and 13–15 % of windows
flip predicted class. **Context substantially changes the representation and contributes nothing to
discrimination.**

**(c) Receptive field, HydraRNA, gene-length-selected subsets. [V]** Full-gene context vs 201-nt
window: **+0.0079 [−0.0057, +0.0216]**, p = 0.27, τ = 0, I² = 0 — **and the sign reverses to −0.002**
when 33 small files are dropped. The 10-kb ladder is flat (0.4515 / 0.4492 / 0.4473 / 0.4480),
primary contrast **−0.0036 [−0.0108, +0.0037]**, p = 0.63. The one real local effect is in **CDS**,
where 1,001 nt gains **+0.0425 [+0.0219, +0.0630]** (0.506 → 0.549) — destroyed again at 10 kb.

**(d) A fourth, independent and opposite result. [C, auditor]** In collaborator C's rbpkit probe suite
— frozen RiNALMo-giga embeddings, logistic probe, layer selected on validation, paired over 45 RBPs
— **context improves linear-probe AUROC strongly and monotonically, saturating near 500 nt**:

| Encoder context | Mean test AUROC |
|---|---|
| ±5 nt | 0.6694 |
| ±10 nt | 0.7136 |
| ±50 nt | 0.7485 |
| ±500 nt | 0.7623 |
| whole sequence | 0.7619 |

`context_all − context_5` = **+0.0925 [+0.0817, +0.1032]**, better in **45/45** RBPs, Wilcoxon
p = 5.7e-14; the gain is monotone and significant at every step up to 500 nt and flat beyond
(`all − 500` = −0.0004, p = 0.21). Robust to three different layer-selection rules.

**[I] Reconciliation.** Context helps a *representation of the site* that a probe can read; it does
not help *CORAL's pair-level head rank windows*. The honest statement is therefore: **sequence
context matters for how well a frozen encoder represents a crosslink site, and does not rescue a
model whose readout cannot rank these windows at all.** A paper that reports only (b) and (c) would
state the opposite of (d) and be wrong.

**[I] Do not cite the pilot.** `CORAL_failure.md` §10.3's 8-RBP / 4,800-site ladder concluded that
*longer context hurts* and that both rival hypotheses are "rejected". The full run contradicts it in
sign. Three independent audits reached this conclusion separately.

### 1.6 Frozen embeddings do contain linearly accessible site information

**[V]** 630 probes (4 encoders × {target-token, mean-pooled} + positional one-hot + 4-mer frequency,
× 63 HepG2 RBPs). All converged; zero refits; zero missing. 5,190,065 windows, exactly 50/50 classes
in every RBP × split, only 119 windows dropped.

| Feature set | Mean test AUROC | 95 % t-interval |
|---|---|---|
| RNA-FM, target token | **0.7902** | [0.778, 0.802] |
| RiNALMo-mega, target | 0.7864 | — |
| HydraRNA, target | 0.7825 | — |
| HydraRNA, mean-pooled | 0.7589 | — |
| **Positional one-hot (baseline)** | **0.7551** | — |
| RNA-FM, mean-pooled | 0.7547 | — |
| RiNALMo-mega, mean-pooled | 0.7540 | — |
| DNABERT-2, target | 0.7422 | — |
| DNABERT-2, mean-pooled | 0.7408 | — |
| **4-mer frequency (baseline)** | **0.7217** | — |

**[V] The three decisive contrasts:**
1. **target − one-hot** = +0.0351 / +0.0314 / +0.0275 (RNA-FM / RiNALMo / HydraRNA), in 62/62/57 of
   63 RBPs, Holm p ≤ 2e-12. **Real, consistent, and small.**
2. **mean-pooled − one-hot** = −0.001 to +0.004, **Holm p = 1.000 for all three.** The information is
   **strictly local to the crosslinked nucleotide**; whole-window pooling destroys it.
3. **DNABERT-2 is *below* one-hot** (−0.0129 target, −0.0142 mean) and 0.040–0.048 below every RNA
   encoder, in 0/63 RBPs. *(Caveat: DNABERT-2's BPE "target" token spans a mean of 5.74 nt against
   exactly 1 nt for the RNA models — a tokenisation confound for this otherwise clean negative
   result. The data to test it exist and were never analysed.)*

**[V] Honest replication.** The first 15 RBPs were reported before the other 48 were run. 29 of 32
contrasts kept their sign; nothing reversed; two DNABERT-2-vs-one-hot contrasts *gained*
significance.

**[V] And an independent, external replication that sharpens the result — from collaborator C's
suite, not surveyed by the project.** On two RBPs (eCLIP TIA1, iCLIP TIAL1) the same probe pipeline was run
on hand-made sequence features in place of LM embeddings:

| | best frozen LM embedding | `onehot50nt` alone | **`onehot50nt + kmer1-4_512nt`** | annotation/position only |
|---|---|---|---|---|
| eCLIP TIA1 | 0.7817 | 0.7716 | **0.7877** | 0.5515 |
| iCLIP TIAL1 | 0.8073 | 0.7771 | **0.8069** | 0.5380 |

**The sequence-only control matches or beats a 1280-dimensional frozen RNA language model**, and the
annotation/positional features alone are near chance. **[I]** This is a different person, a different
dataset build and a different probe family reaching the same conclusion as §1.6 — and, because it
*combines* one-hot with k-mers rather than comparing them separately, it erases the +0.035 advantage
entirely. **n = 2**, and the control was never run on the full panel, so it bounds generalisation
rather than settling it. It is nonetheless the strongest independent check in the project and the
project never cited it.

**[V] Leakage control.** Removing test windows with a same-RBP train window centred < 201 nt away
(11,355 of 515,370 = 2.20 %, 44.6 % positives) changes mean AUROC by **−0.0002 to −0.0013** — at most
1/20 of the headline effect.

### 1.7 A model trained on this data does much better — and ignores the protein

**[V]** MuSIC (RiNALMo-giga + RNAfold structure + ProtT5, 13.5 M parameters, re-implemented by
collaborator B and trained jointly on 63 HepG2 RBPs) reaches mean test AUROC:

| Run | Readout | Mean AUROC (held-out test) |
|---|---|---|
| `joint63_finetune` | global pooling | 0.6809 |
| `joint63_centre` | centre nucleotide | **0.7631** |
| `joint63_centre_20k` | centre nucleotide | 0.7700 **(validation only — never scored on test)** |

**[V] The decisive negative control.** Permuting protein embeddings between RBPs costs the best model
**nothing**: centre real **0.7631** vs permuted **0.7636** (Δ = −0.0005; the control is *better* for
31 of 63 RBPs; medians identical to four decimals). For the weaker global-pooling readout the real
embeddings do help (0.6809 vs 0.6645, Δ = +0.0165).

**[I]** The better the model gets, the less the protein matters. The most natural reading is that
`joint63_centre` learns a **shared, protein-independent sequence signature of eCLIP crosslinking**,
and that the apparent protein contribution in the weaker model is capacity, not specificity.

**[V]** CORAL agrees from the other direction: in the 8-RBP swap matrix the **wrong** protein scores
*higher* than the correct one (0.529 vs 0.519), and the correct protein is best in only 1 of 8.
η²(RBP on logits) = 0.413 against η²(gene) = 0.065 — protein identity sets a large per-protein
*offset* and buys **no ranking**.

### 1.8 Simple sequence features beat every transferred model

**[D] — and this is the gap that matters most.** Supervised sequence baselines on the same 98 RBPs:
GC 0.5900, mononucleotide 0.6479, 4-mer 0.6803, 3-mer 0.6820, **positional one-hot 0.7089 (beating
CORAL in 98/98 RBPs)**, centre nucleotide alone 0.5001. **No artifact survives for any of these** —
see `MISSING_INFORMATION.md` §1.1. The centre-nucleotide 0.5001 is the correct negative control and
confirms the matching worked.

### 1.9 The composition confound

**[V]** Positives are GC-richer than their matched negatives in **60 of 63** HepG2 RBPs
(mean +0.045, up to +0.105) and across the whole window, not just at the site. Over all 140
experiments the mean GC difference is **+0.0377** (range −0.0497 to +0.1166). The negatives were
**never matched on composition** — the source directory is literally named `..._no_gc`, and
**no rationale is recorded anywhere**.

**[C]** Two features of the *construction*, not of binding, are individually more predictive than any
transferred model: GC of the 201-nt window alone gives **AUROC 0.5822** (max 0.765 per experiment),
and **distance to the nearest other site of the same experiment gives 0.6018** (median nearest-site
distance 2,236 nt for positives vs 989 nt for negatives).

**[D]** The project's own composition-balanced re-analysis found that balancing moves the eight runs
to **0.494–0.520**, cuts always-inverted RBPs from 17 to 2, and — crucially — that **composition
alone reaches out-of-sample AUROC 0.669 (5 covariates) to 0.714 (extended) over 98 RBPs, and 0.736
on MuSIC's own 63 HepG2 RBPs against MuSIC's 0.681.** *No artifact survives.*

**[V]** An annotation artefact compounds this: `xl_in_window` — whether another crosslink of the same
experiment falls inside the window — has **label AUC 0.951**.

**[I]** Taken together: **the below-chance component is a composition artefact, and a large part of
every positive result in the project may be composition rather than binding.** The project reached
this conclusion itself and did not have time to act on it.

---

## 2 · What the evidence suggests but does not establish

**[H] Task mismatch is the leading explanation for the chance-level component.** CORAL was trained on
24k–50k RNA–protein *pairs* over whole transcripts (human, mouse, rat, fly, chicken, yeast, miRBase
and **PDB chains**; only ~28–50 % human ENST), and asked at evaluation to rank 201-nt intronic
excerpts of the same gene against each other with gene, region and centre base matched away. The
evidence is **structural and correlational, never interventional**: 90.3 % of eval sites are intronic
pre-mRNA; our RBPs are 2.2× the median length of CORAL's training proteins (508 vs 234 aa); CORAL's
training labels are far more predictable from protein identity (LOO AUC 0.615) than from RNA (0.362);
CORAL's own 4-mer training-composition score **anti**-predicts our label (0.429). **The experiment
that would have tested it by intervention — an eCLIP-trained CORAL head — was fully specified and
never run.**

**[H] Sequence-specific RBPs are easier beyond GC.** Above the GC regression line sit mostly hnRNPs
with known motifs (HNRNPM, HNRNPC, TAF15, HNRNPA1, HNRNPK, HNRNPUL1, PCBP2, PTBP1); below it sit
helicases and a ribosomal protein with no known sequence specificity (RPS5, DDX59, SUB1, SUPV3L1,
LARP7, DDX3X, RBM15, DDX6). **The project labelled these residuals after seeing them and says so.**
Counterexamples exist in both directions: HNRNPC reaches AUROC 0.833 with *no* GC shift, and QKI
ranks 54 of 63 despite a clear ACUAA motif.

**[I/H] "All models fail on the same RBPs" is a pair-level claim, not an RBP-level one.** The
documented statement that the encoders fail on the same *pairs* is supported (κ 0.16–0.49; all-wrong
0.262 against 0.143 expected, all-right 0.234 against 0.116, q = 1.9e-17; no subset in which
RNA-native encoders beat DNABERT-2, `rna_native_only` excess +0.002, q = 0.98). **But at RBP level
the between-run rank agreement is weak across model families** (frozen DNABERT-2 vs pretrained L101
Spearman 0.007; vs L201 **−0.159**), while L801 ↔ L1001 correlate 0.976 — near-redundant evidence.
A paper must not slide between the two levels.

---

## 3 · What remains uncertain

1. **Whether anything in the project demonstrates binding signal beyond composition.** The
   composition-balanced baselines were never computed; the per-site scores needed for them were
   never saved; the cheap fix (GC-matched re-evaluation of the 630 *saved* probe predictions) was
   proposed and not done.
2. **Whether pretraining contributes anything beyond nonlinear featurisation.** There is **no
   untrained/randomly-initialised encoder control** anywhere.
3. **Whether the encoder ranking is real.** Every trained comparison is **n = 1** — one seed, one
   epoch choice per encoder — and, because importing `multimolecule` resets torch's seed, **not even
   nominally seeded**. The RNA-FM checkpoint that underpins every RNA-FM result was selected at a
   validation spike **4.4 sd above the mean of the other nine epochs, on the same split that is
   reported as the result**.
4. **Whether this stack reproduces CORAL's published numbers at all.** The positive control (E1) is
   blocked because CORAL's benchmark archive is not on disk. **No evidence anywhere in the project
   shows the implementation used here reaching the published 0.945 / 0.939 / 0.72.** The one high
   number that does exist (parity run 0.9578) is **82.3 % memorisation**.
5. **Whether the intronic dominance is the explanation.** 5′UTR windows score 0.62–0.68 and intronic
   windows 0.46–0.49 — the largest stratified effect in the project — but biotype, composition and
   region length are collinear and were not separated.
6. **The role of structure.** Never measured; ViennaRNA was never installed.
7. **What the released `joint63_centre_20k` model would score on test.** It is the best model the
   project produced and has never been evaluated on the held-out split.

---

## 4 · What we cannot conclude

- **Not** that pretrained RNA language models are poor representations of RNA. They were tested
  zero-shot on a task they were not trained for, and their frozen embeddings beat one-hot when probed
  properly.
- **Not** that RNA-specific pretraining is useless. The probing study puts all three RNA encoders
  above DNABERT-2 by 0.040–0.048 in 0/63 reversals; only inside CORAL's head are they worse.
- **Not** that protein information is useless for RNA–protein binding in general. It was shown not to
  contribute in **these two models on this benchmark**, where 1:1 matching within gene, region and
  centre base removes most of what distinguishes one RBP's sites from another's.
- **Not** that longer context does not help. See §1.5(d) — in the one setting where the readout can
  use it, +0.0925 across 45/45 RBPs.
- **Not** that the eCLIP task is unlearnable. MuSIC reaches 0.763 and probes reach 0.790. What is
  unresolved is how much of that is binding and how much is composition.
- **Not** any claim resting on `CORAL_failure.md` §10.3 (the context pilot), on the P5 pairs
  coefficient table (mis-specified: `cpg_oe` omitted), or on the parity run's 0.9578.

---

## 5 · Patterns the project did not set out to find

**[C] Auditor's own observations, from the saved predictions and tables.**

1. **AUROC/AUPRC dissociate for the DNABERT-2 arms.** `frozen_dnabert2_l1001` has AUPRC 0.5234
   [0.5127, 0.5338] and `pretrained_dnabert2_l1001` 0.5134 [0.5055, 0.5217] — both significantly
   **above** 0.5 — while their AUROC intervals include 0.5. At exact 1:1 class balance this means the
   models rank the *top* of the list better than they rank the list as a whole: a weak,
   high-precision signal inside an otherwise inverted ranking. Never reported.
2. **Replicate reproducibility of the underlying assay is very low.** Mean Jaccard between the two
   eCLIP replicates is **0.0433** (range 0.0134–0.1603), and only **8.2 %** of crosslinks have more
   than one supporting read. The benchmark's labels are built from replicate 1 alone. This bounds
   how well *any* model could do and is not discussed anywhere in the project.
3. **Context saturates at ~500 nt** in the one experiment with a readout that can use it (§1.5d) —
   consistent with the CDS-specific +0.0425 at 1,001 nt that is destroyed at 10 kb. Both point to a
   useful receptive field of a few hundred nucleotides.
4. **Encoder-layer profile.** In the probe sweep, test AUROC rises monotonically from layer 0 (0.674)
   to layers 16–17 (0.730) of RiNALMo-giga and is flat thereafter. Final-layer embeddings — which
   every experiment in *this* repository used — are **not** the best choice; the project never tested
   a layer other than the last.
5. **Cross-cell-line leakage is the largest uncounted leakage in the benchmark.** Splits are drawn
   per RBP *and per cell line* independently, while per-RBP files concatenate both: **447,984 of
   697,666 test windows (64.2 %)** for the 42 dual-cell-line RBPs lie in a gene that is a *training*
   gene of the other cell line. Same-cell-line overlap is exactly 0. Documented upstream for one RBP
   only.
6. **`dust_diff` (low-complexity difference) is the first split of every depth-3 tree** in the P5
   pairs analysis — i.e. the single most useful feature for predicting which pairs a model gets right
   is a sequence-complexity artefact.

---

### 5.x Late additions from the final completeness pass

**[C] A smaller encoder beat a larger one, and a non-linear head beat a linear one.** In the
superseded `allRegions_150k` probe study (17 RBPs, n = 173 test scores, cell line and protocol never
recorded), **RiNALMo-Micro reached 0.7848 against RiNALMo-Giga's 0.7719**, and an **MLP head reached
0.782 against logistic regression's 0.701** (ErnieRNA trailed at 0.6421). Both cut against the
project's framing — capacity is not the binding constraint, and the linear protocol used everywhere
else may understate what the representations hold. Neither comparison was repeated on the main panel.

**[C] The HydraRNA backbone is roughly one quarter trained.** Its released checkpoint records
`num_updates = 48688` of `max_update = 200000`, `disable_validation: True`, `best = None`. HydraRNA
being the worst of four encoders in CORAL's head and third of four when probed is therefore
confounded with its backbone being the least trained of the four and the only one with no held-out
quality signal. This is a property of the published weights; it appears in no project document.

**[C] 41 of 98 eCLIP RBPs are positives in CORAL's own training set** (42.3 % of accessions, the same
set across all 15 folds), and **no zero-shot result has been stratified by it** — the most direct
remaining test of the protein-prior hypothesis, answerable from predictions already saved.

**[C] `rbpkit` ships a homology-aware split that was never used.** `split_by: homology` (containment
MinHash, k = 21, scaled = 50) exists in the builder, while its own reports count the leakage it would
have prevented: 851 of 2,828 test genes have a train homologue and 4,384 of 12,736 homology links
cross a split. The control was available and declined.

## 6 · Defensible conclusions

| # | Research question | Evidence | Main result | Strength of evidence | Limitations | Defensible conclusion |
|---|---|---|---|---|---|---|
| 1 | Does a pretrained pair-level RNA–protein model transfer zero-shot to eCLIP site discrimination? | 8 runs × 1.17 M sites × 98 RBPs; 4 alternative causes ruled out; auditor's independent recomputation reproduces all 8 means to 4 dp | **No.** 0.472–0.500; 6 of 8 significantly below chance; 61/98 RBPs below chance | **Strong** | No positive control that this stack reproduces CORAL's published numbers; 3 of 8 arms come from external un-versioned code | **Pretrained CORAL does not transfer; it is systematically inverted, not merely uninformative.** |
| 2 | Is the failure an artifact of implementation, labels, windows, negatives or leakage? | Bit-identical reproduction; checkpoint hash; 996/996 genome checks; label polarity on 3 experiments; −81 % negatives → ≤ +0.047; gene overlap label-balanced (AUC 0.500) | **No.** All five ruled out | **Strong** | The independent window checks themselves are no longer on disk | **The negative result is real and not a bug.** |
| 3 | Do RNA-specific encoders improve CORAL? | Paired over 98 RBPs, fold 256, L1001 | **No, significantly worse.** RNA-FM −0.0219 (p = 0.0002), RiNALMo −0.0265 (p < 1e-4) | **Moderate** | n = 1 seed; epoch chosen per encoder on the reported split; RNA-FM's epoch is a 4.4-sd spike; protein tower shared and contaminated (70.5 %) | **Within CORAL's head, swapping to an RNA encoder does not help and probably hurts — but the comparison is confounded and must be reported as such.** |
| 4 | Does more sequence context improve prediction? | Four experiments, three designs | **It depends on the readout.** Fixed-receptive-field probe: **+0.0925, 45/45 RBPs**. CORAL window ladder: +0.0240 but only toward chance. CORAL fixed-readout context: **−0.00004**. HydraRNA: null, sign-unstable | **Mixed; (d) strong, (b) strong null, (c) weak** | (c) uses 1.15 % of sites; (b)/(c) confound receptive field with position in the input and have no positional control; (d) is collaborator C's dataset build | **Context improves how a frozen encoder represents a site (large, monotone, saturating ~500 nt) and does not rescue a head that cannot rank these windows.** |
| 5 | Do frozen pretrained representations contain linearly accessible site information? | 630 probes, 5.19 M windows, 63 RBPs, all converged; leakage control | **Yes, but barely above one-hot.** RNA-FM target 0.790 vs one-hot 0.755 (+0.035, 62/63, Holm p ≤ 2e-12) | **Strong for the contrast, weak for its meaning** | **No untrained-encoder control.** GC confound untested on the saved predictions. DNABERT-2's target token spans 5.74 nt vs 1 nt | **Frozen RNA-LM embeddings carry real, strictly local, modest information about crosslink sites beyond position-aware one-hot encoding.** |
| 6 | Is the information local or distributed? | mean-pooled vs target-token, 3 encoders | **Strictly local.** mean − one-hot = −0.001…+0.004, **Holm p = 1.000** | **Strong** | Mean pooling is one of many aggregations | **Whatever the encoders know about a crosslink site lives in the token at that site.** |
| 7 | Do multimodal models benefit from protein information? | MuSIC permuted-protein control (63 RBPs); CORAL 8-RBP swap; η² decomposition | **No, for the best model.** 0.7631 real vs **0.7636 permuted**; CORAL's wrong protein scores higher (0.529 vs 0.519) | **Strong for MuSIC-centre, moderate overall** | One architecture, one dataset, one cell line; the weaker gpool readout *does* gain (+0.0165) | **On this benchmark the protein channel contributes a per-protein offset and no ranking; the best model is effectively protein-blind.** |
| 8 | Do models exploit simple sequence features? | GC alone 0.5822 [C]; nearest-site distance 0.6018 [C]; GC-richer positives in 60/63; k-mer baselines 0.65–0.70 [D]; composition-only out-of-sample 0.669–0.714 [D] | **Yes — and the simple features beat the pretrained models** | **Moderate** (the strongest pieces are [D], artifact-free) | The decisive numbers have no surviving artifact and were never recomputed | **Composition and site geometry alone separate the classes better than any transferred model. How much of any model's performance is binding rather than composition is unresolved.** |
| 9 | Are performance differences between RBPs real? | τ 0.03–0.07, I² 0.96–0.99; cross-cell-line Spearman 0.63–0.87, side agreement 30–41/42 | **Yes, real and reproducible** | **Strong** | Heterogeneity is partly composition: after balancing, cross-cell-line Spearman falls to 0.12–0.66 | **Between-RBP differences replicate across cell lines; a substantial part of them is window composition rather than protein biology.** |
| 10 | Are easy RBPs the ones with strong motifs? | ρ 0.62/0.73/0.71 (H1); top-1-share ρ −0.56/−0.34 (H2); ρ(motif strength, GC shift) = 0.894 | **H1 supported but confounded; H2 not supported** | **Weak** | Motifs and labels come from the same assay (circular); 25 uncorrected correlations on 63 RBPs; the notebook has **no saved outputs** (reproduced exactly by this audit) | **Motif strength correlates with predictability, but is nearly collinear with the GC shift; motif *diversity* does not explain difficulty.** |
| 11 | Could task mismatch explain the poor transfer? | Structural: 90.3 % intronic; protein length 2.2×; CORAL labels predictable from protein (0.615) not RNA (0.362); composition score anti-predicts (0.429) | **Consistent, never tested** | **Weak (correlational only)** | **The decisive experiment was specified and not run**; CORAL's training set is not on disk | **Task mismatch is the leading explanation and remains a hypothesis.** |
| 12 | Do train and evaluation negative sampling differ meaningfully? | CORAL: random re-pairing of RNA and protein. Benchmark: same gene, same region, same centre base, ≥ 512 nt away | **Yes, fundamentally** | **Strong (by construction)** | No experiment isolates this | **CORAL was trained to tell apart molecules that do and do not interact, and evaluated on telling apart two windows of the same molecule. The negative definitions share nothing.** |
| 13 | Is the benchmark free of leakage? | Gene ids disjoint by construction; 2.20 % near-duplicate windows (effect ≤ 0.0013); **64.2 % cross-cell-line training-gene overlap**; ~29 % of test genes have a train homologue; 77,639 identical sequences with opposite labels | **No** | **Strong** | Homologue leakage counted, never controlled; cross-cell-line overlap newly quantified here | **Within-cell-line, same-RBP leakage is measured and negligible. Cross-cell-line and homologue leakage are large, uncontrolled, and affect the probing and MuSIC results more than the zero-shot ones.** |

---

## 7 · The three things a paper should say

**[I] — the auditor's recommendation, not a finding.**

1. **The negative transfer result is the solid contribution.** It is large, it replicates across
   cell lines and RBPs, four alternative causes are ruled out with real checks, and it is
   independently recomputed. It is also genuinely useful: *a published pair-level RNA–protein
   interaction model, applied zero-shot to site-level eCLIP discrimination, is systematically
   inverted* is a result the field does not have.

2. **The composition confound must be in the paper, not in the supplement.** The project found it
   itself, with numbers, and the honest version of the headline is conditional on it: simple
   composition reaches 0.67–0.71 where the transferred models reach 0.47–0.50 and the best trained
   model reaches 0.76. Publishing the transfer failure without the confound would overstate the
   benchmark; publishing the benchmark without the confound would overstate the task.

3. **Two cheap analyses would materially strengthen the paper and need no new training.**
   Recompute the supervised sequence baselines (§1.8 — the positive control, currently prose only),
   and re-evaluate the 630 **saved** probe predictions with positives and negatives matched on
   composition. Both use data already on disk. Together they would convert the project's biggest
   weakness — "we suspect it is composition" — into a measurement.
