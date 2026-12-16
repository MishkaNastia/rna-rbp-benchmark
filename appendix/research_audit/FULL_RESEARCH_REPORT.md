# FULL_RESEARCH_REPORT.md

# Transfer of pretrained RNA–protein interaction models and RNA language models to eCLIP crosslink-site discrimination

### A complete retrospective audit of the `rna-rbp-benchmark` project

**Audit date:** 2026-12-15
**Project period:** 2026-11-30 → 2026-12-15 (16 calendar days)

**People are referred to by role throughout these documents, never by name or cluster account:**

| Role | Work in scope |
|---|---|
| **The author** | the repository, the benchmark, the CORAL port, the HydraRNA variant, the context experiments, the failure analysis, the probes |
| **Collaborator A** | the dataset builder `rbpkit`, three of the eight CORAL arms and the CORAL training code |
| **Collaborator B** | the MuSIC re-implementation, the ProtT5 embeddings, and the probes' train/validation window sets |
| **Collaborator C** | a 212,887-row rbpkit probe suite (thread T6) |

---

## How to read this report

This document is **self-contained**: it assumes no access to the repository or filesystem. It is one
of eight deliverables; where a topic has its own document, this report gives the full substance and
points there for the per-row detail.

| Companion | Use it for |
|---|---|
| `METHODOLOGY.md` | exact architectures, hyperparameters, splits, metric definitions, reproducibility verdict per thread |
| `EXPERIMENT_INVENTORY.md` | all **53 experiments**, each with question / hypothesis / design / results / limitations / status |
| `SCIENTIFIC_FINDINGS.md` | the graded synthesis and the 13-row defensible-conclusions table |
| `RESULTS_MASTER.csv` | 827 aggregate results, with provenance and comparability flags |
| `PER_RBP_RESULTS.csv` | 15,514 per-RBP results across six threads |
| `EVIDENCE_INDEX.md` | every claim → the file that holds it |
| `MISSING_INFORMATION.md` | gaps, discrepancies, unexecuted experiments |

**Evidence grades, used consistently in all eight documents:**

| Grade | Meaning |
|---|---|
| **[V]** | **Verified** — confirmed against an artifact on disk by this audit |
| **[C]** | **Computed** — newly calculated by the auditor; script preserved and named |
| **[D]** | **Documented only** — the project records it; **no artifact survives** |
| **[I]** | **Interpretation** — the auditor's reading, not a measurement |
| **[H]** | **Hypothesis** — consistent with the evidence, not established by it |
| **[M]** | **Missing** — recorded nowhere |

> ### Two warnings that change how everything below should be read
>
> **1. The project's two load-bearing claims have no surviving artifact.** "The task is learnable"
> (positional one-hot AUROC 0.7089, beating CORAL in 98 of 98 RBPs) and "composition alone explains
> it" (composition-only out-of-sample AUROC 0.714) **both exist only as prose in a log file.** The
> scripts and result tables were written to session scratch directories that have since been cleared.
> Both are recomputable from data still on disk; neither has been recomputed. **[V]**
>
> **2. The repository changed while this audit ran.** Three commits landed between 20:16 and 20:50
> CET on 2026-12-15 from a concurrent session, including a move of `linear_probing/` into
> `src/probing/`. All findings here are pinned to the repository as it stood **19:50–20:50 CET**;
> the path mapping is in `MISSING_INFORMATION.md`. **[V]**

---

# 1 · Scope of the investigation

## 1.1 What was searched

This audit was carried out by eleven independent read-only investigations plus the auditor's own
recomputation, covering:

- the git repository (`src/`, `conf/`, `scripts/`, `tests/`, `docs/`, notebooks, git history);
- the 86 GB data root and the 179 GB CORAL results tree outside the repository;
- **three collaborator trees outside the repository** that hold the dataset builder, three of the
  eight CORAL arms, the entire MuSIC track, and a previously unsurveyed 212,887-row probe suite;
- a sibling heterogeneity analysis and a **prior audit of this same project** (dated 2026-12-13) with
  its 43,887-row consolidated results table;
- 2,688 SLURM job records, 3,386 job logs, 3,485 result files, 247 figures;
- `docs/HANDOFF.md` — 4,042 lines, 282 dated entries — which is the project's real scientific record.

## 1.2 What the search established about scope itself

**[V] The project is substantially larger than its repository, and substantially different from it.**

- **The dataset builder is versioned upstream but the build is not pinned.** `rbpkit` lives at
  `github.com/AI-for-RNA-Biology/rbpkit` (25 commits, all by one author); but every dataset report
  records **`git_commit: null`**, and the working copy that built the data (in collaborator A's tree)
  has no `.git` at all. The code is recoverable; *which* code ran is not.
- **Three of the eight CORAL arms were produced by a colleague's un-versioned working copy.** Only
  one arm has an in-repo reimplementation, validated on **one RBP**.
- **MuSIC is not in the repository at all.**
- **A whole fourth body of experimental work — 212,887 metric rows over 137 RBPs, 5 encoders, 3 probe
  families, 11 context settings and 33 layers — was discovered by this audit.** It appears in no
  project document and in no prior audit.
- **Until 2026-12-15, every result produced after 2026-12-11 was uncommitted.** Every job log records
  `commit=98a52ad`, a commit that did not contain the code that ran. **The commit hash in the logs
  does not identify the code**, and the cleanup commits do not repair that.

**[I]** The practical consequence for a paper: the Methods section cannot be written from the
repository alone, and the acknowledgements must be specific about which results are whose.

---

# 2 · Research objectives and their evolution

## 2.1 The project had no written proposal

**[V] There is no protocol, no pre-registration, and no document stating a hypothesis before the work
that tests it.** The research question was re-stated, by the user, roughly once per phase, always as
a new instruction. Everything below graded **[D]** is a user instruction quoted from the log;
everything **[I]** is the auditor's reconstruction.

**[I]** This matters because several "hypotheses" that the final documents present as tested were
formulated *after* seeing the result they explain. Each such case is flagged.

## 2.2 The implicit founding hypothesis

**[I], reconstructed from the design of phases 1–5; never written down in advance:**

> *A pretrained RNA–protein interaction model (CORAL) should transfer zero-shot to discriminating
> eCLIP crosslink windows from matched non-crosslinked windows of the same gene; swapping its DNA
> encoder for an RNA-specific one should improve it; and more sequence context should improve it
> further.*

Each clause became an experiment. **[D]** The closest contemporaneous statement, from the prior
handover, is: *"the released CORAL, applied zero-shot to (window, protein) pairs, should rank true
crosslink windows above matched negatives; a better RNA encoder should help; longer context should
help."*

**[D]** The project's own retrospective framing — *"RNA–protein binding site prediction using eCLIP
data"* — first appears on **2026-12-15**, the second-to-last day, in a request to write a Methods
section.

## 2.3 The phase timeline

**[V]** From HANDOFF timestamps, `sacct` and log mtimes.

| Phase | Dates | Theme | Compute |
|---|---|---|---|
| 0 · Scaffold | 11-30 → 12-01 | repo, Hydra config, pixi, HANDOFF log | none |
| 1 · Dataset construction | 12-01 → 12-04 | explore rbpkit output; build and independently verify the windowing pipeline | 1 dataset built then deleted |
| 2 · Dataset extension | 12-07 → 12-09 | L101/401/801/1001 added beside L201 | 4 prepare + 4 verify |
| 3 · CORAL inference port | 12-10 → 12-11 | port inference; reproduce a colleague's QKI scores bit-for-bit | 10 diagnostics (**logs lost**) |
| 4 · Encoder swaps | 12-11 → 12-12 | merge frozen RNA-FM CORAL; build and train frozen HydraRNA CORAL | ~24 GPU-h |
| 5 · Context experiments | 12-12 | RNA-FM and HydraRNA context ladders | 139 + 143 array tasks |
| 6 · Failure analysis P1–P5 | 12-12 → 12-13 | unify 8 runs over 1.17 M sites; baselines, features, similarity, pairs | ~1,300 tasks, ~50 CPU-h |
| **7 · Composition pivot** | **12-13 14:41** | **composition-balanced re-evaluation — the interpretation of everything changes** | ~2 CPU-min |
| 8 · Heterogeneity analysis | 12-13 | T1–T11 tables, 8 figures | login node |
| 9 · Linear probing | 12-13 → 12-14 | 630 probes, 4 encoders × 2 readouts + 2 baselines × 63 RBPs | 12.4 GPU-h + 7.4 CPU-h |
| 10 · Motif analysis | 12-14 | why some RBPs are easier | login node |
| 11 · Release and audit | 12-15 | methods reconstruction; release audit; this audit | none |

## 2.4 The six re-statements of the question

**[D]** Each is a user instruction, quoted. These are the real hinge points.

| # | Date | The question, in the user's words | What changed |
|---|---|---|---|
| Q1 | 12-01 | *"explore the existing RBPKit-processed eCLIP data… Show me the findings before proceeding."* | project begins: dataset only |
| Q2 | 12-10 | *"can you identify how to run jobs on CORAL like run inference exactly"* | **first model question** |
| Q3 | 12-12 | *"Systematic performance and failure-mode analysis of CORAL across four variants… which factors are associated with the 0.45–0.60 AUROC spread"* | **the failure becomes the object of study** |
| Q4 | 12-13 | *"which next test explains best why CORAL fails on eCLIP"* | two distinct failures separated: **F1** chance-level, **F2** below-chance |
| Q5 | 12-13 | *"Implement a standalone linear probing experiment… independently of [a collaborator's] rbpkit probing pipeline"* | **from "is the model good" to "is the information there at all"** |
| Q6 | 12-14 | *"Did you look why certain RBPs perform better than others"* | between-RBP heterogeneity as a phenomenon |

## 2.5 The three findings that forced a change of direction

**(a) CORAL scores below chance (phase 3 → 6).** **[V]** The project's response was not to abandon the
model but to spend a full day on verification: that the port was faithful (bit-identical on QKI),
that the checkpoint was trained, that labels were not inverted, and that the windows matched the
genome. **Only when all four checks passed did the failure become the research object.**
**[I] This is the project's best methodological moment** — the negative result was interrogated
before it was interpreted.

**(b) Composition alone separates the classes (phase 7).** **[D]** The user's instruction was narrow
("run the balanced re-evaluation"); the result was not. Two things emerged: the *below-chance*
component is a composition artefact, and **composition alone, out of sample, reaches 0.669–0.714** —
as high as the best model trained on the data. The log records the consequence verbatim:
*"So the 'task is learnable' evidence (MuSIC, k-mer baselines) does not yet show binding signal
beyond composition."*

**(c) Frozen embeddings beat one-hot by only +0.035 (phase 9).** **[V]** This answered Q5
affirmatively but narrowly, and **[I]** killed the "the head is the problem, the representation is
fine" reading of (a).

## 2.6 Hypotheses: supported, contradicted, unresolved

| Hypothesis | Origin | Status | Key evidence |
|---|---|---|---|
| Pretrained CORAL transfers zero-shot | **[I]** design | **Contradicted** | 8 runs, 0.457–0.500, 1.17 M sites |
| The failure is an implementation or label bug | **[D]** | **Ruled out** | 4 independent checks; bit-identical reproduction |
| RNA-specific encoders beat the DNA encoder inside CORAL | **[I]** design | **Contradicted** | RNA-FM −0.022, RiNALMo −0.027, paired over 98 RBPs |
| More context improves prediction | **[I]** design | **Depends on the readout** | +0.0925 in a probe (45/45 RBPs); −0.00004 in CORAL's head |
| Below-chance ranking is a composition artefact | **[D]**, post-hoc | **Supported** | inverted RBPs 17 → 2 after balancing |
| The residual chance-level ranking is a genuine absence of binding signal | **[D]** | **Supported, weakly** | no arm exceeds 0.520 balanced |
| Pretrained representations contain linearly accessible site information | **[D]** Q5 | **Supported** | 630/630 probes; RNA-FM 0.790 [0.778, 0.802] |
| That information is local to the crosslinked nucleotide | **[D]**, post-hoc | **Supported** | mean-pooled − one-hot: Holm p = 1.000 |
| Protein information contributes | **[I]** design | **Contradicted** | MuSIC permuted control 0.7636 vs real 0.7631 |
| Strong-motif RBPs are easier (H1) | **[D]** | **Supported but confounded** | ρ 0.62–0.73; ρ(strength, GC shift) = 0.894 |
| One-dominant-motif RBPs are easier (H2) | **[D]** | **Not supported** | top-1-share ρ −0.56/−0.34 (wrong sign) |
| The task is learnable at all | **[D]** | **Unresolved** | the supporting artifact does not exist, and (b) questions what it shows |
| Task mismatch explains the failure | **[D]**, ranked leading | **Unresolved — the decisive experiment was designed and never run** | correlational evidence only |

## 2.7 Scientific problems encountered, in the order they appeared

**[D] All of these are the project's own observations, mostly recorded on the day.**

1. **Negatives are not matched on composition** (12-01). Noticed on day one — the source directory is
   named `..._no_gc` — and never addressed. It becomes the central confound seven phases later.
2. **Homologues cross splits** (12-01). ~29 % of test genes. Counted, never controlled.
3. **Padding at gene ends would leak the label** (12-01). Handled correctly by shifting inward — but
   the shift is itself label-correlated (negatives 6.3× more often shifted at L101) and is stored.
4. **Negatives have no matched partner** (12-12). The sampler draws against cell capacities, so only
   ~30 % of sites sit in an unambiguous pair. This invalidated the planned paired outcome.
5. **Splits are drawn per RBP *and* per cell line independently** (12-01, quantified 12-13).
6. **One seed, one epoch choice per encoder** (12-12). *"Encoder differences are confounded with epoch
   choice and run-to-run variance."*
7. **HydraRNA produces NaN in float16** (12-12). Fixed with a bfloat16 fallback.
8. **The pretrained arm is not an encoder-swap control** (12-12) — different training fold.
9. **The documented environment does not exist** (12-15).
10. **Nothing was committed after `98a52ad`** (12-15) — 85 log entries of work.
11. **Two code audits were stopped by model safeguards** (12-15). *(This audit covers both.)*

---

# 3 · Dataset and preprocessing

*Full detail in `METHODOLOGY.md` Part I.*

## 3.1 Provenance

**[V]** ENCODE eCLIP crosslink-count GFFs → `rbpkit` 0.1.0 (GRCh38.p14 + GENCODE v44, run
2026-11-28/29) → `clip_processed/` (897 parquet files, 299 reports with one identical parameter set)
→ this project's `prepare` task → five nested, site-aligned window sets.

**[V] `rbpkit` is versioned — but the build is not pinned.** The package lives at
`github.com/AI-for-RNA-Biology/rbpkit` (HEAD `e93aef9`, 25 commits, all by one author). However:
every one of the 299 dataset reports records **`git_commit: null`**; the working copy that actually
built the data (in collaborator A's tree) **has no `.git` at all**; and the workspace clone is **two
commits behind** the clone that produced the probe numbers and is missing its three run scripts.
**The source is recoverable; the exact code that produced this dataset is not identifiable.** This
remains the project's largest reproducibility gap, but it is a pinning failure, not an absence of
source. *(Corrected during the final completeness pass — an earlier draft of this report said rbpkit
was in no repository at all, which was true only of the un-versioned working copy.)*

## 3.2 Biological context, and two bounds on what is achievable

**[V]** eCLIP identifies UV-crosslink positions at nucleotide resolution. The input is **crosslink
counts**, not called peaks — **[M]** peak calls were never available. Cell lines: HepG2 and K562
(ENCODE's two reference lines). An `iCLIP` folder exists and is excluded from every experiment.

**[C] Two properties of the assay bound any model's ceiling, and are discussed nowhere in the
project:**
- mean Jaccard between the two eCLIP replicates is **0.0433** (range 0.0134–0.1603);
- only **8.2 %** of crosslink positions have more than one supporting read.

**The benchmark uses replicate 1 only.**

## 3.3 Positives, negatives, and what matching removes

**[V] Positive** = one nucleotide with ≥ 1 crosslink, inside an annotated CDS / 5′UTR / 3′UTR / intron,
randomly down-sampled. **No score filter** — ~95 % of positives are single-cDNA events.
**[V] Negative** = one nucleotide in the **same gene, same region type, same centre base, ≥ 512 nt
from any crosslink**. **[V] Negatives are drawn only inside genes that already carry a positive** —
rbpkit's own documentation calls this "a within-gene binding task". Genes with no crosslink for that
RBP never appear, in either class. **[I]** This narrows the question further than §3.7 states on its
own: the model is never asked whether a gene is bound, only which position within an already-bound
gene was crosslinked. The exclusion radius is measured against **all raw crosslink sites of every
replicate, before any filtering**, so it is stricter than the replicate-1-only positives imply.

**[V] Matching is by cell capacity, not by pair.** Negatives are drawn against (gene, region, centre
base) cells capped at that cell's positive count. **No positive–negative correspondence exists or can
be recovered**; only ~30 % of sites sit in a two-site cell.

**Removed by construction:** gene identity, region type, centre nucleotide, gross crosslink
proximity. **[D]** The centre-nucleotide control confirms this: centre base alone gives AUROC 0.5001.

**NOT removed — the project's central confound:**

| Property | Measurement | Grade |
|---|---|---|
| Composition matching | `match_composition: null`; **[M] no rationale anywhere** | **[V]** |
| GC difference, positives − negatives | **+0.0377** mean over 140 experiments (−0.0497 to +0.1166); GC-richer positives in **60/63** HepG2 RBPs, **across the whole window** | **[C]** |
| **GC alone as a classifier** | **AUROC 0.5822** (max 0.765 per experiment) | **[C]** |
| **Nearest-other-site distance** | **AUROC 0.6018**; median 2,236 nt (pos) vs 989 nt (neg) | **[C]** |
| Another crosslink inside the window | **label AUC 0.951** | **[V]** |

**[C] Matching is also lossy and region-biased:** 44.1 % of the positive quota (4,628,092 of 10.5 M)
was dropped for want of a matched negative; CDS/5′UTR/3′UTR retained 17.7/19.9/18.5 % against
intron's 72.0 %. A dataset drawn from ~75 %-intronic crosslinks ends up **90.3 % intronic**.

**[V] Final class balance is exactly 1:1** in all 140 experiments.

## 3.4 Windowing

**[V]** Each site becomes an L-nt window (L = 2W + 1) cut from its gene's strand-oriented **pre-mRNA**
sequence, site at index W. **Never padded**: within W nt of a gene end the window is shifted inward
and `clip_index` records the true position, *because negatives lie near gene ends more often and
padding would hand over the label*. Sites in genes shorter than L are dropped (0/0/0/2/4).

**[V] The inward shift is itself label-correlated and stored in the data**: L101 310 pos / 1,958 neg;
L201 870 / 3,904; L1001 9,410 / 14,555. `clip_index` is in every file — **a model given that column
has a label shortcut.**

**[V]** Letters stay DNA (A/C/G/T/N); T→U only where a model needs it. N appears in 23–140 windows by
length, **never at the centre**, and ~20× more often in negatives. No soft-masking exists.
**[C]** Nesting verified: 2,000/2,000 L101 windows are site-aligned substrings of their L1001
counterparts — **the five length sets are the same sites at five widths.**

## 3.5 Splits and four leakage channels

**[V]** `rbpkit` splits **by gene**, ~80/10/10, **independently per cell line per RBP**.

| Channel | Magnitude | Controlled? |
|---|---|---|
| Same RBP, same cell line, gene ids | **0** by construction | ✔ |
| Same RBP, near-duplicate windows | **2.20 %** of HepG2 test windows (11,355; 44.6 % positives) | ✔ **measured: effect ≤ 0.0013** |
| **Cross-cell-line** | **[C] 447,984 of 697,666 (64.2 %)** test windows of dual-cell-line RBPs sit in a *training* gene of the other line; same-line overlap is exactly 0 | ✘ documented upstream for one RBP only |
| **Homologous genes** | **[V] 851 of 2,828 test genes (30.1 %)** have a train homologue, and 4,384 of 12,736 homology links cross a split (read directly from a report's `split_leakage` block) | ✘ counted, never controlled — **although `rbpkit` implements `split_by: homology` (containment MinHash, k = 21, scaled = 50) and it was never used** |
| Cross-RBP, same cell line | QKI HepG2: **96 %** of test sites have a *training* site of another HepG2 RBP within 500 nt | ✘ matters for jointly-trained models |

**[V] This is not hypothetical:** a real per-cell-line split-leakage bug was found and fixed in the
MuSIC track (AGGF1 831/910/130 shared genes; 42 of 63 HepG2 RBPs affected).

## 3.6 Key statistics

| | Value |
|---|---|
| Windows (L201) | **1,170,024** (585,012 / 585,012) |
| Scored by all 8 runs | **1,170,006** **[C]** |
| RBPs / experiments / genes | **98 / 140 / 15,278** |
| HepG2 / K562 windows | 515,398 / 654,626 |
| Positives per experiment | 20,039 – 65,212 (mean 41,942) |
| Region mix | intron 90.3 %, CDS 5.9 %, 3′UTR 2.8 %, 5′UTR 1.0 % |
| Probing dataset | **5,190,065** windows, 63 HepG2 RBPs, exactly 50/50 in every RBP × split, 119 dropped |
| CORAL's own folds (for contrast) | 24,100–50,404 **pairs**, whole transcripts 15–5,999 nt, multi-species incl. **PDB chains**; only **2.7–3.8 %** of eCLIP sites share a gene with a CORAL training transcript, **exactly label-balanced** |

## 3.7 What is preserved and lost — and why it matters

| Stage | **Lost** |
|---|---|
| rbpkit matching | **56 % of positives**; **the positive↔negative correspondence**; read counts |
| rbpkit → windows | **gene structure** (re-derived from GENCODE later for the failure analysis) |
| windowing | **transcript identity — there is no transcript-level resolution anywhere in the benchmark** |
| → model input | coordinates, expression, mappability, conservation, structure |

**[I] The interpretive consequence.** After matching, the task is: *given two windows of the same
gene, in the same region, centred on the same nucleotide, ≥ 512 nt apart, say which was crosslinked.*
That is far harder and far narrower than "where does this protein bind", and almost everything RBP
binding depends on besides local sequence has been matched away or never recorded. **It is why a
model can only win through local sequence — and why composition differences that survived the
matching dominate what remains.**

---

# 4 · Methodology

*Full detail, with line references and mathematical formulations, in `METHODOLOGY.md` Part II.*

Four largely independent threads share the same test sites, plus two external threads.

## 4.1 Published CORAL, as implemented

**[V]** Two-tower bidirectional cross-attention model: DNABERT-2-117M RNA tower (768-d) + ESM-2 t30
150M protein tower (640-d), `Linear(640→768)` projection, **2 cross-modality layers with separate
`r2p` and `p2r` weight sets**, masked mean-pool per modality → LayerNorm → concat 1536 →
`Linear(1536→768)` → tanh → `Linear(768→2)`.

**Task:** binary **pair-level** RNA–protein interaction — one score per (whole RNA, whole protein)
pair. **It is not a per-nucleotide binding-site model.**

**Objective:**
$$\mathcal{L} = \mathcal{L}_{\mathrm{CE}}\big(\mathrm{softmax}(W_{\mathrm{cls}} h_{\mathrm{pool}}), y\big) + \lambda_{\mathrm{mlm}}\big(\mathcal{L}_{\mathrm{MLM}}^{\mathrm{RNA}} + \mathcal{L}_{\mathrm{MLM}}^{\mathrm{prot}}\big)$$
with $\lambda_{\mathrm{mlm}} = 1.0$, `mlm_probability = 0.15`. AdamW, linear decay, 5 % warm-up, bf16.
LoRA `r = 16`, `α = 8` on **both** trunks; the whole fusion stack trained densely. **[D]** 52.8 M
trainable parameters. Negatives in CORAL's own training: **degree-corrected random re-pairing**.

**[V] `val.csv` is CORAL's test set — there is no third split.** Every "best epoch" in this project is
therefore **selected on the same file that is reported**.

**[D] Published AUROC:** redundant 0.945, pairwise 0.939, **componentwise 0.72**.

## 4.2 How an eCLIP window is scored — the crux

**[V]** `src/coral_pipeline/predict.py:249`: the score is **softmax P(class 1 = "interacting") over
the 2-way interaction logits, for the window as a whole**. **There is no per-nucleotide pooling and no
aggregation across positions.** The window is tokenised once, pushed through both towers, mean-pooled
and classified.

**[I] The per-window score is the pair score with a 201-nt window standing in for the RNA.** The
quantity being thresholded answers "does this protein interact with this molecule", and it is being
asked "is this nucleotide a crosslink site". Mean pooling additionally dilutes any one nucleotide's
signal by the other L − 1. **This is the mechanism behind the task-mismatch hypothesis.**

## 4.3 The frozen-encoder variants

**[V]** Encoder frozen; a fresh `Linear(d→768)`, the 2-layer cross encoder, the pooler and the
classifier train (≈40 M parameters). Training RNA is tiled into 1,001-nt windows (stride 500), each
window yields $m_w = \mathrm{logit}_1 - \mathrm{logit}_0$, and the pair score is
$s = \log\sum_w e^{m_w} - \log W$, trained with BCE on $s$.

**[V] Documented nowhere:** eCLIP windows are exactly 1,001 nt, so **W = 1 and the pool is a no-op at
evaluation time.**

**[V] Identical protocol across all three** (fold `componentwise_splits_60_80/256`, 24,100 train /
3,744 val pairs, **[C]** train↔val RNA and protein overlap both 0, lr 1e-5, 10 epochs, 5 % warm-up,
seed 42, same ESM-2 cache). **Only the backbone and the selected epoch differ.** Best validation MCC:
RNA-FM 0.6170 (ep 4), DNABERT-2 0.5820 (ep 3), RiNALMo 0.5360 (ep 4), HydraRNA 0.5182 (ep 3).

**[V] There is no model-selection code.** All 10 epochs are written without optimizer state (so runs
are not resumable) and a human names the best-validation epoch in the config.

### Four threats to this comparison — all demonstrated

1. **[C] The RNA-FM epoch is a validation spike.** 0.6170 is **≈4.4 sd above** the mean of the other
   nine epochs (0.4642 ± 0.0349), with **both neighbours below that mean**, while training loss falls
   smoothly. Selection and reporting used the same split. **This checkpoint underpins every RNA-FM
   eCLIP score and the entire RNA-FM context experiment.**
2. **[C] The shared protein tower is contaminated.** It comes from the released adapter, which had
   already seen **70.5 %** of fold-256's validation pairs as positives, **70.1 %** of its proteins and
   **55.5 %** of its RNAs. The component-wise split is clean w.r.t. the fold but **not** w.r.t. the
   protein encoder.
3. **[V] No run is seeded** — importing `multimolecule` resets torch's global seed.
4. **[V] n = 1.** No replicate of any kind exists.

**[V] Also:** two of the four arms have **no trainable code in this repository**, and the RNA-FM
artifacts are byte-identical copies of the colleague's run. **This repository trained only the
HydraRNA variant.**

## 4.4 HydraRNA — the one model built here

**[V]** `HydraAttRNA12`, 84,176,852 parameters, 12 layers, hidden 1,024, layers 6 and 12
flash-attention and ten bidirectional Hydra SSM, `max_positions` 10,242, **no positional
embeddings**, per-nucleotide DNA dictionary. Pretrained on a corpus of **≈46.9 Gnt** **[C]** — but **[C] the released checkpoint stopped at
48,688 of a planned 200,000 updates (24.3 %), with `disable_validation: True` and no
best-checkpoint metric recorded** (read from the checkpoint's own pickle: `num_updates = 48688`,
`max_update = 200000`, `best = None`). **[I] The HydraRNA arm therefore rests on a backbone that is
roughly one-quarter trained and has never been validated on held-out data.** This is a limitation of
the published weights, not of this project's use of them, and it is recorded nowhere in the project. Because its conda
environment pins `hydra-core<1.1`, the design is a **state cache**: a 12.9 GB float16 memmap
(4,664 RNAs, 6,307,956 tokens) written in one environment and consumed in another.

**[V]** Trained 10/10 epochs in 1 h 48 min on one h100; best val MCC 0.5182 at epoch 3, then overfits.
**Worse than RNA-FM like-for-like (macro F1 0.752 vs 0.801).** **[M] No AUROC was ever computed for
any frozen variant on this fold**, so fold-level and eCLIP-level results cannot be compared on one
metric. **[V]** HydraRNA is **not padding-invariant** — relevant because the context arms vary length.

## 4.5 Linear probing

**[V]** 4 encoders × {target token, mean-pooled} + positional one-hot (804-d) + 4-mer frequency
(256-d) = **10 feature sets × 63 HepG2 RBPs = 630 probes**. `LogisticRegression(l2, lbfgs)` on
train-fitted z-scores; C from 10⁻⁵…10² chosen **on validation AUROC**; test scored **once**, no refit;
no CV, no repeats. **AUROC only.** All 630 converged.

**[V] A genuine methodological strength:** the first 15 RBPs (drawn with seed 42) were reported
**before** the other 48 ran, making the extension an honest replication.

**[V] Two confounds the study names itself and did not fix:** the GC shift (*"every probe can use
this"*) and ~29.1 % homologous test genes. **[C] Two more it does not name:** DNABERT-2's BPE target
token spans a mean of **5.74 nt** against exactly 1 nt for the RNA models (an uncontrolled confound in
the study's cleanest negative result, with the data to test it on disk), and **there is no
untrained-encoder control**.

## 4.6 MuSIC (external)

**[V]** RiNALMo-giga + RNAfold secondary structure + ProtT5 per-residue embeddings, 13.5 M parameters,
seed 0, trained jointly over all 63 HepG2 RBPs on **this project's own 201-nt windows**, inheriting
the gene-grouped split; the CLIP `test` split scored **once**, so held-out numbers are comparable with
CORAL's. Two readouts: `gpool` (global pooling) and `centre` (centre nucleotide).
**[V] Not in this repository; upstream commit unrecorded; ProtT5 code only on an unmerged branch.**

## 4.7 Collaborator C's probe suite (external, discovered here)

**[V]** 212,887 metric rows; 137 RBPs; 4 studies; 6 dataset builds; 5 encoders (ErnieRNA, RiNALMo
micro/base/giga, and a **feature-only "confounders" model**); 3 probe families (logistic, MLP,
XGBoost); 11 context settings; masked and unmasked variants; **all 33 RiNALMo-giga layers**; 10
metrics **including ECE, adaptive ECE and NLL** — calibration measures found nowhere else in the
project. Its own dataset builds, so absolute numbers are not comparable; its internal contrasts are.

## 4.8 Metrics, aggregation and statistics

**[V]** AUROC = Mann–Whitney with average ranks:
$$\mathrm{AUROC} = \frac{\sum_{i: y_i = 1} r_i - \tfrac{n_1(n_1+1)}{2}}{n_1 n_0}$$
Accuracy, balanced accuracy and macro-F1 use a **fixed 0.5 threshold** — **[M] no validation-selected
threshold exists anywhere**, which is why macro-F1 (0.41) looks far worse than AUROC (0.48): a
protein-dependent offset moves the operating point per RBP without changing the ranking.

**[V] Two aggregation conventions are in use and must be distinguished.** (1) *The headline and this
audit's default:* AUROC per (RBP × cell line) → mean over the RBP's cell lines → **mean over 98 RBPs**,
with a t-interval over RBPs. (2) Mean over the **140 experiments**. **[C]** They differ by ≤ 0.004, and
**the prior audit's table contains the eight runs twice under both conventions — averaging across
them double-counts.**

**[V] Statistical machinery:** gene-level Poisson bootstrap (1,000 reps, seed 20261212, **one shared
gene-weight matrix** so contrasts are paired), percentile and t intervals, Wald p, **BH-FDR**,
random-effects τ and I², **two-way cluster-robust covariance** (Cameron–Gelbach–Miller 2011) on gene
and RBP, grouped CV by gene and RBP, permutation tests, η², shallow trees; **Holm correction** in the
probing study.

**[I] Assessment.** The statistics are genuinely rigorous — more careful than most papers in this
area. **The weaknesses are in design and provenance, not in inference:** n = 1 seed, epoch selection
on the reported split, an unmatched composition confound, and results whose artifacts no longer
exist.

**[C] Comparability.** 1,170,006 of 1,170,024 sites (99.9985 %) are scored by all eight runs, and
restricting to the intersection changes every mean AUROC by **< 0.0001** — the eight-arm comparison is
sound. Explicitly **not** comparable: the HydraRNA context arms (gene-length-selected subsets of
1.15 % and 8.5 % of sites), probing vs zero-shot, MuSIC vs zero-shot (trained vs transferred),
collaborator C's suite vs anything here, and CORAL's published pair-level numbers vs any eCLIP number.

---

# 5 · Experimental inventory

**53 experiments** are catalogued in full in `EXPERIMENT_INVENTORY.md`, each with research question,
hypothesis, motivation, design, methods, dataset, results, interpretation, limitations, relationship
to what followed, evidence paths and status. Summary:

| Status | Count | Notable members |
|---|---|---|
| Completed | 34 | the benchmark, 8 zero-shot arms, 4 frozen trainings, 3 context experiments, P1–P5, 630 probes, MuSIC, collaborator C's suite |
| **Completed, all artifacts lost** | 4 | **F08 supervised baselines**, **F09 composition-balanced re-evaluation**, **F10 out-of-sample composition model**, F13 RBP homology |
| Completed then deleted | 1 | D04 (18.7 M-window L101 training set; **[M] no reason recorded**) |
| Completed but invalid as evidence | 1 | C03 parity run (**82.3 % memorisation**) |
| **Partially completed** | 1 | **A01 heterogeneity analysis — script 09 failed silently** |
| Superseded / contradicted | 1 | **X01 the 8-RBP context pilot** |
| Abandoned | 1 | X05 (56.5 GPU-h against a 25-h budget) |
| Failed within a completed family | 2 | F04 (57 tasks, diagnosed and fixed), M02 (one OOM) |
| **Designed, never executed** | 5 | **F14 eCLIP-trained CORAL head**, F06 structure, **P06 GC-matched probe re-evaluation**, X06 fair encoder comparison, M04 best model on test |
| **Blocked** | 1 | **F15 CORAL benchmark reproduction — the archive is not on disk** |
| Undefined | 1 | F07 "stage 11" |
| **Never proposed (auditor's addition)** | 1 | **P07 untrained-encoder control** |

**[C] Completeness reconciliation:** all 33 experiment groups and 1,577 granular ids in the prior
audit's index are mapped; every `sacct` job family with ≥ 10 jobs is attributed; all 247 figures and
all 282 HANDOFF entries are inventoried.

---

# 6 · Quantitative results

*All rows, with provenance and comparability flags, in `RESULTS_MASTER.csv` (827) and
`PER_RBP_RESULTS.csv` (15,514).*

## 6.1 The headline table

**Mean AUROC over RBPs, each RBP counted once.** Rows are grouped by comparability; **do not compare
across groups without reading the note.**

| Model / feature set | Training data | Eval | n RBPs | n obs. | **Mean AUROC** | 95 % CI | Grade |
|---|---|---|---|---|---|---|---|
| **— Zero-shot CORAL, the same 1.17 M sites —** | | | | | | | |
| CORAL released, L101 | CORAL fold 1596 | eCLIP test | 98 | 1,170,024 | **0.4722** | [0.4658, 0.4788] | V/C |
| CORAL released, L201 | " | " | 98 | 1,170,024 | **0.4819** | — | V/C |
| CORAL released, L401 | " | " | 98 | 1,170,024 | **0.4793** | — | V/C |
| CORAL released, L801 | " | " | 98 | 1,170,022 | **0.4873** | — | V/C |
| CORAL released, L1001 | " | " | 98 | 1,170,020 | **0.4962** | [0.4881, 0.5047] | V/C |
| CORAL + frozen DNABERT-2 | CORAL fold 256 | " | 98 | 1,170,020 | **0.4997** | [0.4881, 0.5107] | V/C |
| CORAL + frozen RNA-FM | " | " | 98 | 1,170,020 | **0.4777** | [0.4630, 0.4925] | V/C |
| CORAL + frozen RiNALMo-mega | " | " | 98 | 1,170,020 | **0.4732** | [0.4592, 0.4872] | V/C |
| **— Linear probes, 63 HepG2 RBPs, 201 nt, same windows —** | | | | | | | |
| RNA-FM, target token | per-RBP eCLIP train | eCLIP HepG2 test | 63 | 515,370 | **0.7902** | [0.778, 0.802] | V |
| RiNALMo-mega, target | " | " | 63 | 515,370 | 0.7864 | — | V |
| HydraRNA, target | " | " | 63 | 515,370 | 0.7825 | — | V |
| HydraRNA, mean-pooled | " | " | 63 | 515,370 | 0.7589 | — | V |
| **positional one-hot (baseline)** | " | " | 63 | 515,370 | **0.7551** | — | V |
| RNA-FM, mean-pooled | " | " | 63 | 515,370 | 0.7547 | — | V |
| RiNALMo-mega, mean-pooled | " | " | 63 | 515,370 | 0.7540 | — | V |
| DNABERT-2, target | " | " | 63 | 515,370 | 0.7422 | — | V |
| DNABERT-2, mean-pooled | " | " | 63 | 515,370 | 0.7408 | — | V |
| **4-mer frequency (baseline)** | " | " | 63 | 515,370 | **0.7217** | — | V |
| **— Trained jointly on this data, 63 HepG2 RBPs —** | | | | | | | |
| MuSIC, centre readout | eCLIP HepG2 train, 63 jointly | held-out test | 63 | 515,398 | **0.7631** | — | V |
| **MuSIC, centre, protein embeddings permuted** | " | " | 63 | 515,398 | **0.7636** | — | **V** |
| MuSIC, gpool readout | " | " | 63 | 515,398 | 0.6809 | — | V |
| MuSIC, gpool, permuted | " | " | 63 | 515,398 | 0.6645 | — | V |
| MuSIC, centre, 20k/class | " | **validation only** | 63 | — | 0.7700 | — | V |
| **— Supervised sequence baselines (NO ARTIFACT SURVIVES) —** | | | | | | | |
| **positional one-hot** | eCLIP train | eCLIP test | 98 | — | **0.7089** | — | **D** |
| 3-mer frequency | " | " | 98 | — | 0.6820 | — | **D** |
| 4-mer frequency | " | " | 98 | — | 0.6803 | — | **D** |
| mononucleotide frequency | " | " | 98 | — | 0.6479 | — | **D** |
| GC fraction | " | " | 98 | — | 0.5900 | — | **D** |
| centre nucleotide (control) | " | " | 98 | — | 0.5001 | — | **D** |
| **— Composition models (NO ARTIFACT SURVIVES) —** | | | | | | | |
| **composition only, extended, out of sample** | GroupKFold by gene | eCLIP test | 98 | — | **0.714** | — | **D** |
| composition only, 5 covariates | " | " | 98 | — | 0.669 | — | **D** |
| **composition only, extended, MuSIC's 63** | " | eCLIP HepG2 test | 63 | — | **0.736** | — | **D** |
| **— Published, pair-level, CORAL's own benchmark: NOT comparable —** | | | | | | | |
| CORAL, redundant split | RNAInter/PDB pairs | CORAL benchmark | — | — | 0.945 | ± 0.002 | **Published** |
| CORAL, pairwise split | " | " | — | — | 0.939 | ± 0.002 | **Published** |
| CORAL, componentwise split | " | " | — | — | 0.720 | ± 0.03 | **Published** |

## 6.2 The structure of the failure

**[V]** It is not uninformativeness but **systematic anti-correlation**:

- **[C] Six of eight runs are significantly below chance** (95 % CI over RBPs excludes 0.5 from
  below). Only the two DNABERT-2 L1001 arms include 0.5.
- **[V]** 61 of 98 RBPs are below chance at L1001; between 28 and 70 RBPs per variant have a CI lying
  **entirely** below 0.5.
- **[V]** τ 0.032–0.072, I² 0.958–0.988; RMS signal 5–10× the noise floor.
- **[V]** Frozen DNABERT-2 **collapses to one predicted class in 114 of 140 experiments**.
- **[C]** Cross-cell-line Spearman **0.628–0.867** over the 42 shared RBPs — **the failure is
  reproducible and RBP-specific**.
- **[C] 17 RBPs are below 0.5 in all eight runs**: AGGF1, CSTF2, EIF3D, FKBP4, GTF2F1, HNRNPU,
  HNRNPUL1, IGF2BP1, LSM11, NKRF, PPIL4, SND1, SRSF1, TROVE2, U2AF2, XRCC6, XRN2. **Exactly one
  (SUB1) is above 0.5 in all eight.**
- **[V]** The worst RBPs are CORAL's own training hubs: EWSR1 0.350, HNRNPU 0.366, TAF15 0.383,
  U2AF2 0.395; the best is SF3B4 0.643.
- **[C] A dissociation nobody reported:** `frozen_dnabert2_l1001` has AUPRC **0.5234** [0.5127, 0.5338]
  and `pretrained_dnabert2_l1001` **0.5134** [0.5055, 0.5217] — both **significantly above 0.5** —
  while their AUROC intervals include 0.5. At exact 1:1 balance this means the models rank the *top*
  of the list better than the list as a whole: a weak, high-precision signal inside an inverted
  ranking.

## 6.3 Paired contrasts

**All paired over the same RBPs with a shared bootstrap weight matrix. [V]/[C]**

| Contrast | Difference | 95 % CI | p | Direction |
|---|---|---|---|---|
| RNA-FM − frozen DNABERT-2 | **−0.0219** | [−0.0372, −0.0066] | 0.0002 | RNA encoder **worse** |
| RiNALMo-mega − frozen DNABERT-2 | **−0.0265** | [−0.0403, −0.0126] | < 1e-4 | RNA encoder **worse** |
| CORAL L1001 − frozen DNABERT-2 | −0.0035 | — | n.s. | — |
| CORAL L1001 − L101 (window length) | **+0.0240** | [+0.0147, +0.0333] | < 1e-4 | longer **better** (65/98) |
| …per doubling of length | +0.0059 | [+0.0030, +0.0089] | — | — |
| RNA-FM context − window (fixed readout) | **−0.00004** | ± 0.0012 | 0.55 | **precise null** |
| HydraRNA full-gene − window | +0.0079 | [−0.0057, +0.0216] | 0.27 | null; **reverses on a subset** |
| HydraRNA 10,239 − window | −0.0036 | [−0.0108, +0.0037] | 0.63 | null |
| HydraRNA 1,001 nt in **CDS** | **+0.0425** | [+0.0219, +0.0630] | — | **real, exon-specific; destroyed at 10 kb** |
| Probe: RNA-FM target − one-hot | **+0.0351** | — | Holm ≤ 2e-12 | 62/63 |
| Probe: RiNALMo target − one-hot | +0.0314 | — | Holm ≤ 2e-12 | 62/63 |
| Probe: HydraRNA target − one-hot | +0.0275 | — | Holm ≤ 2e-12 | 57/63 |
| **Probe: mean-pooled − one-hot (×3)** | **−0.001 … +0.004** | — | **Holm = 1.000** | **no effect** |
| Probe: DNABERT-2 target − one-hot | −0.0129 | — | Holm 5.7e-6 | **below** baseline, 17/63 |
| **MuSIC centre: real − permuted protein** | **−0.0005** | — | — | **control better for 31/63** |
| MuSIC gpool: real − permuted protein | +0.0165 | — | — | real better |
| **Collaborator C's probe: context_all − context_5** | **+0.0925** | [+0.0817, +0.1032] | 5.7e-14 | **45/45 RBPs** |
| CORAL protein swap: correct − wrong | **−0.010** | — | — | **wrong protein scores higher** |
| HepG2 − K562, frozen DNABERT-2 | −0.0153 | — | 0.0041 | cell-line effect |
| HepG2 − K562, frozen RiNALMo | −0.0178 | — | 0.0077 | cell-line effect |

## 6.4 Per-RBP and per-cell-line results

`PER_RBP_RESULTS.csv` holds **15,514 rows × 21 columns** across six threads: 98 RBPs (zero-shot and
context), 63 (probing, MuSIC) and 61 (collaborator C's suite), with AUROC, AUPRC, accuracy, balanced
accuracy, F1 and macro-F1 where available, per cell line where available, with confidence intervals,
sample counts, aggregation, provenance and source file on every row. A separate consolidated CSV
holds that suite in full (212,887 rows); it is **not tracked** (54 MB) and its filename on disk still
carries an account name.

## 6.5 Newly computed statistics — a complete list

**Everything in this audit graded [C].** Scripts preserved in `research_audit/_notes/data/`.

1. **Independent recomputation of all eight runs' mean AUROC** from the raw per-site predictions,
   reproducing the project's values **to four decimal places** — the central verification of this
   audit (`recompute_auroc.py`).
2. The aggregation convention, and that the alternative differs by ≤ 0.004.
3. Comparability: 1,170,006 common sites; intersection changes every mean by < 0.0001.
4. Six of eight runs significantly below chance.
5. The AUROC/AUPRC dissociation for the DNABERT-2 arms.
6. The identities of the 17 always-inverted RBPs and the one always-above.
7. **Weak between-run RBP-level rank agreement** (frozen DNABERT-2 vs pretrained L101 ρ = 0.007; vs
   L201 **ρ = −0.159**; L801 ↔ L1001 ρ = 0.976) — which bounds the "same RBPs" claim.
8. **Collaborator C's context ladder** (+0.0925, 45/45 RBPs) and **layer profile** (layer 0
   0.674 → layers 16–17 0.730, flat after) — the `J2_*_context_*.csv` trio in `_notes/data/`.
9. **The parity run is 82.3 % memorisation**; fold-256 protein-tower contamination 70.5 / 70.1 / 55.5 %.
10. **The RNA-FM epoch is a 4.4-sd validation spike.**
11. Trainable parameter counts for all four variants; encoder parameter counts from weight-file bytes.
12. DNABERT-2's target token spans a mean of 5.74 nt.
13. GC alone AUROC 0.5822; nearest-site distance AUROC 0.6018.
14. Cross-cell-line training-gene overlap 64.2 %.
15. Replicate Jaccard 0.0433; `score_frac_gt1` 0.0822.
16. Matching loss 44.1 % and its region bias.
17. Protein length vs per-RBP AUROC: null, all |ρ| ≤ 0.19.
18. Full reproduction of the motif notebook's conclusions (it has **zero saved outputs**).
19. Variance decomposition RBP 82.35 % / feature set 12.93 % / residual 4.73 %.
20. The compute record: 2,688 jobs, 85.5 wall-h, 275.9 CPU core-h, 36.2 GPU-h, by family.
21. The figure inventory: 247 figures.
22. **Script 09 of the heterogeneity analysis failed** (0-byte log; three promised outputs absent).

---

# 7 · Cross-experiment analysis

Each question is answered from the evidence, with the direction of the answer stated plainly.

### 7.1 Do pretrained models outperform simple sequence baselines? **No.**
**[D]** Positional one-hot reaches 0.7089 and beats every CORAL run **in 98 of 98 RBPs**; k-mer
baselines reach 0.65–0.70. **[V]** In the probing study, frozen embeddings beat positional one-hot by
only **+0.035**, and DNABERT-2 falls **below** it. **[V]** And in the one external, like-for-like
control, `onehot50nt + kmer1-4_512nt` **matches or beats** a 1280-dimensional frozen RiNALMo-giga
(TIA1 0.7877 vs 0.7817; TIAL1 0.8069 vs 0.8073) — a different person, a different dataset build, the
same conclusion. **Caveat: the 98-RBP baselines are [D] with no artifact, and the external control
covers 2 RBPs.**

### 7.2 Do RNA-specific encoders improve performance? **Not inside CORAL's head; yes relative to DNABERT-2 when probed.**
**[C]** Inside CORAL: RNA-FM −0.0219 (p = 0.0002) and RiNALMo −0.0265 (p < 1e-4) against DNABERT-2,
significantly worse in 81/140 and 93/140 experiments. **[V]** Probed: all three RNA encoders sit
0.040–0.048 **above** DNABERT-2 with **0/63 reversals**. **[I]** The two findings are consistent if
nothing in CORAL's head ranks eCLIP windows at all — in which case its encoder ordering is noise.
**Confound:** the CORAL comparison is n = 1 with per-encoder epoch selection on the reported split and
a contaminated shared protein tower.

### 7.3 Does increasing sequence context improve prediction? **It depends entirely on the readout — and the project's own documents contradict each other.**
Four experiments:

| Design | Result |
|---|---|
| **(a)** Window length, released CORAL, full benchmark **[C]** | **+0.0240** [0.0147, 0.0333], p < 1e-4, 65/98 — **monotone, but only toward chance**; macro-F1 moves the other way |
| **(b)** Receptive field at fixed readout, RNA-FM, full benchmark **[V]** | **−0.00004**, CI ± 0.0012, p = 0.55 — a **precise null**; yet ρ = 0.68 between arms, margins shift −0.25, **13–15 % of windows flip class** |
| **(c)** Receptive field, HydraRNA, gene-length subsets **[V]** | null and sign-unstable (+0.0079 → −0.002); the one real effect is **CDS +0.0425**, destroyed at 10 kb |
| **(d)** Encoder context, collaborator C's probe, 45 RBPs **[C]** | **+0.0925** [+0.0817, +0.1032], **45/45 RBPs**, p = 5.7e-14, monotone to ~500 nt then flat |

**[I] Reconciliation.** Context improves how a frozen encoder **represents a site**; it does not help
**CORAL's pair-level head rank windows**. The saturation point in (d) (~500 nt) agrees with the
exon-specific ~1 kb optimum in (c). **A paper reporting only (b) and (c) would state the opposite of
(d) and be wrong.**
**[I] And:** `CORAL_failure.md` §10.3's 8-RBP pilot concluded that longer context *hurts* and that
both rival hypotheses were *"rejected"*. **The full run contradicts it in sign. Do not cite the
pilot.**

### 7.4 Does embedding before window extraction change performance? **It changes the representation substantially and the ranking not at all.**
**[V]** This is exactly experiment (b): ρ = 0.68 between arms, mean margin shift −0.25, 13–15 % class
flips, AUROC difference −0.00004. **[C]** The HydraRNA 10-kb arm shows the same: margins shift down
(median −0.212 negatives, −0.167 positives, 8–12 % sign flips) with no ranking change — **"no effect"
holds for ranking, not for calibration.**
**Confound documented by the project:** the arms conflate receptive field with **position in the
input** (readout at 401–601 vs 1–201) and **no positional control exists**.

### 7.5 Do pretrained representations contain linearly accessible predictive information? **Yes, but modestly and strictly locally.**
**[V]** 630/630 probes converged; RNA-FM target 0.7902 [0.778, 0.802] vs one-hot 0.7551 (+0.0351,
62/63, Holm p ≤ 2e-12). **But mean-pooled embeddings are statistically indistinguishable from one-hot
(Holm p = 1.000 for all three RNA encoders)** — the signal lives in the token at the crosslinked
nucleotide and nowhere else. **[V]** Leakage-controlled (−0.0002 to −0.0013). **[C] Unresolved:**
there is no untrained-encoder control, so nothing separates "pretraining helps" from "any
640-dimensional nonlinear featurisation beats one-hot".

### 7.6 Do different embedding-extraction strategies matter? **Decisively.**
**[V]** Target-token vs mean-pooled is worth +0.035 and is the difference between beating one-hot and
not. **[C]** Layer choice matters comparably: in collaborator C's sweep, test AUROC rises from 0.674 at
layer 0 to 0.730 at layers 16–17 and is flat after — **the final layer, which every experiment in
this repository used, is not the best layer, and no other layer was ever tested here.**
**[C]** Tokenisation matters too: DNABERT-2's BPE "target" token spans 5.74 nt on average, not 1 — an
uncontrolled confound in the one clean negative result of the probing study.

### 7.7 Do models perform consistently across RBPs? **No, and the inconsistency replicates.**
**[V]** τ 0.032–0.072, I² 0.958–0.988. **[C]** Cross-cell-line Spearman 0.628–0.867 with side
agreement in 30–41 of 42 RBPs. **[D]** But after composition balancing the cross-cell-line Spearman
falls to **0.12–0.66** and the best RBPs shrink (SF3B4 0.585 → 0.521; PTBP1 0.573 → 0.524) —
**a substantial part of the between-RBP pattern is window composition, not protein biology.**

### 7.8 Are some RBPs systematically harder? **Yes — and it is not the same set across model families.**
**[C]** 17 RBPs below chance in all eight runs; one (SUB1) above in all eight. **[V]** The worst are
CORAL's training hubs. **[C] But the "same RBPs" claim must be stated at the right level:** the
between-run rank agreement is weak across model families (frozen DNABERT-2 vs pretrained L101
ρ = 0.007; vs L201 **ρ = −0.159**), while L801 ↔ L1001 correlate 0.976 (near-redundant evidence).
**[V]** The documented "encoders fail on the same pairs" claim *is* supported — κ 0.16–0.49,
all-wrong 0.262 vs 0.143 expected and all-right 0.234 vs 0.116 (q = 1.9e-17) — **but that is a
pair-level claim.** Sliding between the two levels would be an error.

### 7.9 Is performance associated with composition or motif properties? **Strongly with composition; with motifs only through composition.**
**[V]** H1 (strong recurring motifs → easier) is supported: ρ 0.62/0.73/0.71, partial 0.52/0.68/0.65.
**But raw motif strength correlates with the GC shift at ρ = 0.894**, and one-hot's correlation drops
from 0.70 to 0.38 once GC is controlled. **[V]** H2 (one dominant motif → easier) is **not** supported:
top-1-share ρ −0.56/−0.34, the wrong sign. **[V]** GGGG is enriched in 61 of 63 RBPs, UAUA depleted in
all 63, and **RBFOX2's canonical GCAUG ranks below the shared GC-rich 4-mers** — the "motifs" are
substantially a shared composition signature.
**Counterexamples both ways [V]:** HNRNPC reaches 0.833 with *no* GC shift; QKI ranks 54 of 63 despite
a clear ACUAA motif.
**[V] Circularity, stated by the project itself:** motifs and AUROC come from the same assay and the
same labels; 25 uncorrected correlations on 63 RBPs; n = 63 gives 80 % power only for |ρ| ≳ 0.35.

### 7.10 Do models exploit simple sequence features? **Yes — and the simple features win.**
**[C]** GC alone 0.5822; nearest-other-site distance 0.6018; **[V]** `xl_in_window` label AUC 0.951;
**[V]** `dust_diff` is the first split of every depth-3 tree predicting which pairs a model gets
right; **[D]** composition alone 0.669–0.714 out of sample. **[I] The benchmark contains at least
three features of its own construction that are individually more predictive than any transferred
model.**

### 7.11 Do multimodal models demonstrably benefit from protein information? **No. This is the project's cleanest negative result.**
**[V]** MuSIC's best model: real 0.76307 vs **permuted 0.76358** — the control is *better* for 31 of
63 RBPs and medians are identical to four decimals. **[D]** CORAL's 8-RBP swap: the **wrong** protein
scores higher (0.529 vs 0.519) and the correct one is best in 1 of 8; scoring every RBP against
LIN28B beats every protein's own score. **[V]** η²(RBP on logits) 0.413 vs η²(gene) 0.065, and an
exact training-protein match raises the predicted-positive fraction by +0.19 to +0.33 while ΔAUROC is
−0.035 to +0.027. **[I] And architecturally decisive: the protein state is broadcast constant within
an RBP, so it cannot change within-RBP AUROC by construction. The protein channel is a pure
per-protein offset.**
**[V] Nuance:** the *weaker* gpool readout does gain from real embeddings (+0.0165). **[I]** The better
the model gets, the less the protein matters — consistent with the best model learning a shared,
protein-independent sequence signature of crosslinking.
**[M] No protein-present-versus-absent architecture ablation exists** — only permutation.

### 7.12 Are the observed differences statistically supported? **The reported ones, yes. The design is the weak point.**
**[V]** Gene-level clustering, a shared bootstrap weight matrix for paired contrasts, BH-FDR,
random-effects heterogeneity and two-way cluster-robust covariance are all correctly applied.
**[V] But:** n = 1 seed everywhere; epoch selection on the reported split; **[C]** a 4.4-sd validation
spike behind the RNA-FM checkpoint; and the probing study's 10 feature sets are highly correlated
(median ρ 0.95 between their AUROCs).

### 7.13 Could task mismatch explain the poor transfer? **It is the leading explanation and it remains a hypothesis.**
**[V] Structural evidence:** CORAL was trained on whole-transcript pairs (multi-species, PDB-heavy)
and evaluated on 201-nt intronic excerpts of one gene against each other; 90.3 % of eval sites are
intronic pre-mRNA; our RBPs are 2.2× the median length of CORAL's training proteins (508 vs 234 aa);
CORAL's training labels are far more predictable from protein identity (LOO AUC 0.615) than from RNA
(0.362); **CORAL's own 4-mer training-composition score anti-predicts our label (0.429)**; 5′UTR
windows score 0.62–0.68 against introns' 0.46–0.49.
**[I] But all of it is correlational. The decisive intervention — an eCLIP-trained CORAL head,
changing only the training data — was specified down to the window length and the gene hold-out, and
never run.**

### 7.14 Do training and evaluation negative sampling differ meaningfully? **Fundamentally — they share nothing.**
**[V]** CORAL's negatives are **degree-corrected random re-pairings** of RNAs with non-partner
proteins: "this molecule does not interact with this protein". The benchmark's negatives are
**another nucleotide of the same gene, same region, same centre base, ≥ 512 nt away**: "this position
of this molecule was not crosslinked". **[I] A model trained on the first is being asked the second.
This, with §4.2's mean-pooled pair readout, is the mechanism of the task mismatch.**
**[M] No experiment isolates it.**

### 7.15 Patterns that emerged and were never investigated
**[C] All the auditor's own:**
1. **AUROC/AUPRC dissociate** for the DNABERT-2 arms — a weak high-precision signal inside an inverted
   ranking (§6.2).
2. **Replicate reproducibility of the assay is very low** (Jaccard 0.0433; 8.2 % multi-read
   crosslinks). This bounds every ceiling in the project and is discussed nowhere.
3. **Context saturates around 500 nt** in the one setting where the readout can use it — matching the
   exon-specific ~1 kb optimum.
4. **Middle layers beat the final layer** by 0.006–0.056; every experiment here used the final layer.
5. **Cross-cell-line leakage (64.2 %) is the largest uncounted leakage channel** in the benchmark.
6. **`dust_diff` is the single most useful predictor** of which pairs a model gets right — a
   sequence-complexity artefact.
7. **A smaller encoder beat a larger one, and a non-linear head beat a linear one.** In the
   superseded `allRegions_150k` probe study (17 RBPs, n = 173 test scores), **RiNALMo-Micro reached
   0.7848 against RiNALMo-Giga's 0.7719**, and **an MLP head reached 0.782 against logistic
   regression's 0.701** (ErnieRNA trailed at 0.6421). **[I]** Both cut against the project's framing:
   capacity is not the binding constraint, and the linear-probing protocol used everywhere else may
   understate what the representations hold. Neither comparison was ever repeated on the main panel.
8. **41 of 98 eCLIP RBPs (42.3 % of accessions) are positives in CORAL's own training set**, the same
   set across all 15 folds — and **no zero-shot result has ever been stratified by it.** The protein
   tower has seen these proteins as interacting partners; whether the 41 and the other 57 fail
   differently is unknown and answerable from saved predictions.

---

# 8 · Critical scientific assessment

Each issue is classified exactly as the brief requires.

| # | Issue | Classification | Evidence and reasoning |
|---|---|---|---|
| 1 | **Negative sampling bias (composition)** | **Demonstrated problem** | `match_composition: null`, **[M]** no rationale recorded; positives GC-richer in 60/63 (+0.045); **[C]** GC alone AUROC 0.5822; **[D]** composition alone 0.669–0.714 out of sample. **The single most consequential methodological issue in the project.** |
| 2 | **Data leakage — cross-cell-line** | **Demonstrated problem** | **[C]** 64.2 % of dual-cell-line test windows sit in a training gene of the other line. A real bug of this kind was found and fixed in the MuSIC track (42/63 RBPs affected) |
| 3 | **Data leakage — homologous genes** | **Unresolved concern, and avoidable** | **[V]** 851 of 2,828 test genes (30.1 %) have a train homologue; 4,384 of 12,736 homology links cross a split. Counted in every report, never controlled, no experiment measures its effect — **and `rbpkit` ships a `split_by: homology` mode (containment MinHash, k = 21) that would have prevented it and was never used** |
| 4 | **Data leakage — near-duplicate windows** | **Ruled out by existing evidence** | **[V]** 2.20 % of HepG2 test windows; removal changes probe AUROC by −0.0002 to −0.0013 — ≤ 1/20 of the headline effect, with counts independently reproduced for 63/63 RBPs |
| 5 | **Data leakage — CORAL training overlap with eCLIP** | **Ruled out as a cause** | **[V]** 2.7–3.8 % of sites, **exactly label-balanced** (familiarity label AUC 0.500); window-level familiarity touches 556 of 1.17 M sites and is region-confounded |
| 6 | **Data leakage — released checkpoint into CORAL's own folds** | **Demonstrated problem** | **[C]** 82.3 % of fold-2161 and 99.8 % of fold-256 validation positives were training positives. **Any number computed with the released checkpoint on a CORAL fold is memorisation, including the 0.9578 parity figure, whose `parity.json` carries no caveat** |
| 7 | **Data leakage — into the frozen protein tower** | **Demonstrated problem** | **[C]** The shared tower had seen 70.5 % of fold-256's validation pairs, 70.1 % of its proteins, 55.5 % of its RNAs. Clean w.r.t. the fold, contaminated w.r.t. the encoder. Unreported anywhere |
| 8 | **Validation bias — selection on the reported split** | **Demonstrated problem** | **[V]** CORAL has no third split; every "best epoch" was chosen on `val.csv`, which is also the reported set. **[C]** Acute for RNA-FM, whose selected epoch is **4.4 sd above the mean of the other nine**, with both neighbours below it. That checkpoint underpins every RNA-FM eCLIP score |
| 9 | **Statistical uncertainty — n = 1** | **Demonstrated problem** | **[V]** One seed and one epoch choice per encoder; **no replicate of any kind**; and importing `multimolecule` resets torch's seed, so runs are not even nominally seeded. The project states the confound itself |
| 10 | **Task mismatch** | **Plausible limitation, strongly supported, never tested** | §7.13. The decisive experiment was designed in full and never run |
| 11 | **Insufficient controls — no untrained encoder** | **Unresolved concern** | **[C]** Never proposed by anyone. Without it, nothing separates pretraining's contribution from nonlinear featurisation. **The strongest missing control in the project** |
| 12 | **Insufficient controls — no positive control on CORAL's own benchmark** | **Demonstrated problem, partly mitigated** | **[V]** E1 is blocked because the published archive is not on disk. **[C] The one near-positive control is contaminated but informative:** scoring the released checkpoint on fold 1596's `val.csv` — the very file it was trained on — gives **AUROC 0.9827 / accuracy 0.9394** against the paper's reported **0.945** accuracy. The accuracy lands within 0.006 of the paper, which makes a gross implementation error unlikely; but because the split is memorised, it is **not evidence of generalisation**, and the AUROC is far above any published figure. **[I] Reporting accuracy alone would have hidden the contamination entirely** |
| 13 | **Unfair model comparison — the pretrained arm** | **Demonstrated problem** | **[V]** It trained on a different fold (1596 train+val) than the three frozen arms (256). **It is not an encoder-swap control**, and the project says so |
| 14 | **Confounding — annotation artefacts** | **Demonstrated problem** | **[V]** `xl_in_window` label AUC 0.951; `clip_index` (the label-correlated inward shift) is stored in every file; **[C]** nearest-site distance AUROC 0.6018 |
| 15 | **Confounding — tokenisation** | **Plausible limitation** | **[C]** DNABERT-2's target token spans 5.74 nt vs 1 nt for the RNA models, in the study's cleanest negative result. Data to test it exist; never analysed |
| 16 | **Confounding — position in input** | **Plausible limitation, documented** | **[V]** The context arms conflate receptive field with position (readout at 401–601 vs 1–201). **No positional control exists** |
| 17 | **Class imbalance** | **Ruled out** | **[V]** Exactly 1:1 in all 140 experiments and in every probing RBP × split. No weighting needed, none used |
| 18 | **Non-independent observations** | **Addressed correctly** | **[V]** Sites within a gene are clustered; the analysis resamples **genes**, uses one shared weight matrix so contrasts are paired, and adds two-way cluster-robust covariance on gene and RBP |
| 19 | **Multiplicity** | **Partly addressed** | **[V]** BH-FDR and Holm where it matters; **[V]** but the motif analysis runs 25 uncorrected correlations on 63 RBPs and the composition work was explicitly uncorrected across 8 runs × 2 sets × 2 methods (effects agreed across all) |
| 20 | **Under/overfitting** | **Measured** | **[V]** Every frozen variant overfits after its selected epoch; DNABERT-2 hardest (val loss × 1.70); HydraRNA MCC 0.518 → 0.338. All 630 probes converged with C chosen on validation |
| 21 | **Dataset shift** | **Supported scientific explanation** | **[V]** Biotype is the best-supported axis (90.3 % intronic vs a mature-RNA/PDB-heavy training set; 5′UTR 0.62–0.68 vs intron 0.46–0.49). Length shift is **supported but insufficient** (flat 101–1001 nt). GC is **partly ruled out as a mechanism** (ρ(logit, GC) = 0.019 — CORAL does not respond to GC). Species shift is **unresolved** (training set not inspectable) |
| 22 | **Selection bias in the dataset** | **Demonstrated problem** | **[C]** 44.1 % of positives dropped for want of a matched negative, with 4× region bias; the benchmark is 90.3 % intronic against ~75 % in the raw data |
| 23 | **Assay-level ceiling** | **Unresolved concern** | **[C]** Replicate Jaccard 0.0433; 8.2 % multi-read crosslinks; replicate 1 only. Never discussed in the project |
| 24 | **Implementation inconsistencies** | **Demonstrated, mostly benign** | **[V]** `checks_failed: 1` with outputs written anyway; three documented RBD head sets; `docs/DATA.md` does not reproduce on eCLIP; `predict_window_attention_profiles.py` truncated and exits 0; the P4 drop-rule ids inverted; `profiling.memory_gb` off by 2.3 % |
| 25 | **A mis-specified published model** | **Demonstrated problem** | **[V]** `cpg_oe` is absent from the P5 model; a refit made it the largest term (OR 2.2/1.6/1.9) and showed it absorbs most of the published 5′UTR and coverage effects. **The refit script is deleted and the shipped coefficient table over-attributes effect.** Do not interpret it until refitted |
| 26 | **Silent analysis failure** | **Demonstrated problem** | **[C]** The heterogeneity analysis's script 09 — its synthesis and ranking step — failed or was interrupted: its log is 0 bytes and all three of its promised outputs are absent, while `README.md` still directs the reader to them. Later steps ran, so nobody noticed |
| 27 | **Reproducibility — the dataset** | **Demonstrated problem** | **[V]** `rbpkit` is versioned upstream (`github.com/AI-for-RNA-Biology/rbpkit`, 25 commits) but **no report records which commit ran** (`git_commit: null`, 299/299), the building working copy has no `.git`, and the workspace clone is 2 commits behind the one that produced the probe numbers. Recoverable source, unidentifiable build |
| 28 | **Reproducibility — the code provenance** | **Demonstrated problem** | **[V] The colleague's tree that produced three of the eight CORAL arms has no git history at all** — a single `.git` in the whole tree, belonging to a vendored RNA-FM clone, and its `AGENTS.md` declares the workspace a non-repository. `dnabert2_frozen.py`, `rinalmo_hf.py` and all 22 of its job scripts exist **only** there: the DNABERT-2 and RiNALMo-mega results have no versioned code anywhere. **[V]** Every log records `commit=98a52ad`, which did not contain the code that ran. Three of eight arms come from un-versioned external code; MuSIC is not in the repository; ProtT5 is on an unmerged branch; the documented conda environment does not exist and the prescribed smoke test cannot pass |
| 29 | **Reproducibility — lost results** | **Demonstrated problem** | **[V]** The supervised baselines, the composition-balanced re-evaluation, the out-of-sample composition model, the RBP homology analysis, the RBP covariate table, the day-one hand verification and the P5 refit **all exist only as prose.** Two of them are the project's load-bearing claims |
| 30 | **Biological interpretation** | **Plausible but under-determined** | **[V]** The hnRNP-vs-helicase split above and below the GC line is suggestive; **[V] the project itself says the residuals were labelled after seeing them.** HNRNPC (0.833, no GC shift) and QKI (54/63 with a clear motif) are counterexamples in both directions. **[I]** No biological claim in this project is currently separable from composition |

---

# 9 · Original contributions

**[I] Classified as the brief requires, with novelty claims kept to what the evidence supports.**

### Reproduction of existing work
- **[V]** A faithful reimplementation of CORAL inference, validated **bit-identically** against an
  independent implementation on one RBP.
- **[V]** The MuSIC upstream recipe reproduced at mean AUROC 0.6615 (one RBP below 0.5).
- **[V]** The CORAL architecture, LoRA configuration and training objective read out of the code and
  documented precisely — more precisely than the upstream README.

### Adaptation of existing methods
- **[V]** CORAL's fusion stack adapted to accept **frozen** RNA encoders of three different widths
  (768-d DNABERT-2, 640-d RNA-FM and RiNALMo, 1024-d HydraRNA) through a learned projection.
- **[V]** A **state-cache architecture** that lets a model whose dependencies are mutually exclusive
  with the repository's (HydraRNA / fairseq) be used inside it — encode in one environment, train in
  another, against a 12.9 GB float16 memmap.
- **[V]** MuSIC's `centre`-nucleotide readout, which lifts it from 0.6809 to 0.7631 — **this
  project's own variant, not upstream's.**

### New implementations
- **[V]** The eCLIP window benchmark itself: five nested, site-aligned window sets over 1.17 M sites,
  with an **independent genome-reconstruction verifier written against separate code** that reads the
  FASTA the pipeline never touches.
- **[V]** A failure-analysis pipeline (≈18,900 lines, 103 tests) implementing gene-level Poisson
  bootstrapping with a shared weight matrix, within-cell concordance, two-way cluster-robust
  covariance and grouped cross-validation.
- **[V]** A self-contained probing harness producing 630 probes with zero failures.

### New experimental comparisons
- **[V]** **Four pretrained encoders compared inside one fixed architecture on one fixed fold** with
  an otherwise identical protocol — the comparison is confounded (§4.3) but the *design* is sound and
  is not in the literature.
- **[V]** **The same four encoders compared as frozen embeddings against positional one-hot and 4-mer
  baselines on 63 RBPs** — with the target-vs-mean readout contrast that turns out to carry the
  result.
- **[V]** A window-length ladder over **identical sites** at five widths.
- **[V]** A receptive-field ablation at **fixed readout**, which is the right way to ask the context
  question and is rarely done.

### New empirical findings
1. **[V] A published pair-level RNA–protein interaction model, applied zero-shot to site-level eCLIP
   discrimination, is systematically *inverted*, not merely uninformative** — 0.472–0.500 over
   1.17 M sites and 98 RBPs, with six of eight arms significantly below chance, replicating across
   cell lines at Spearman 0.63–0.87. **This is the project's principal contribution and the field
   does not have it.**
2. **[V] Frozen RNA-LM embeddings carry real but modest and strictly local information about
   crosslink sites** — +0.035 over positional one-hot at the target token, and **nothing at all
   (Holm p = 1.000) under mean pooling.**
3. **[V] Within CORAL's head, RNA-specific encoders are significantly *worse* than its original DNA
   encoder** — and the ordering **inverts** between CORAL's own task and eCLIP.
4. **[V] Context changes the representation substantially and the ranking not at all** — ρ = 0.68
   between arms, 13–15 % class flips, ΔAUROC −0.00004.

### Methodological contributions
- **[V]** The **independent genome-reconstruction verifier**, built on the explicit argument that a
  pipeline's own checks share its assumptions. It is what makes the negative result credible.
- **[V]** The **evidence-graded documentation convention** (`CORAL_failure.md`'s [M]/[D]/[P]/[H]
  grades) and the HANDOFF discipline of recording options *not* taken — which is why this audit could
  reconstruct motivations at all.
- **[V]** The **gene-level bootstrap with one shared weight matrix across runs**, so that
  between-model contrasts are properly paired on a clustered design.

### Negative findings — the most robust part of the project
1. **[V] The protein channel contributes nothing to ranking.** MuSIC's permuted-protein control
   (0.7636 vs 0.7631, control better for 31/63) is the cleanest single result in the project; CORAL's
   swap matrix agrees (wrong protein 0.529 > correct 0.519).
2. **[V] Negative-set contamination is not the cause** — removing 81 % of negatives buys ≤ +0.047.
3. **[V] CORAL-training leakage is not the cause** — 2.7–3.8 % of sites, exactly label-balanced.
4. **[V] Implementation, labels and windows are not the cause** — four independent checks.
5. **[V] Motif *diversity* does not explain RBP difficulty** (H2, wrong sign).
6. **[V] No subset exists in which RNA-native encoders beat DNABERT-2** (excess +0.002, q = 0.98).

### Exploratory observations
- **[D]** That composition alone reaches 0.669–0.714 — **potentially the most important observation in
  the project, and it has no surviving artifact.**
- **[V]** The 5′UTR-vs-intron gradient (0.62–0.68 vs 0.46–0.49).
- **[V]** The hnRNP-vs-helicase split around the GC regression line — **labelled after the fact, by
  the project's own admission.**
- **[C]** The AUROC/AUPRC dissociation; the ~500-nt context saturation; the middle-layer optimum; the
  64.2 % cross-cell-line overlap; the 0.0433 replicate Jaccard.

### What is *not* novel, and should not be claimed
- The encoders, the architectures, the dataset builder and the splits are all other people's.
- "Simple baselines beat language models on biological sequence tasks" is a known result; what is new
  here is the specific, quantified, 98-RBP demonstration for *this* transfer.
- The benchmark is not validated as a benchmark — §8 items 1, 2, 3, 22 and 23 all bear on whether it
  measures binding.

---

# 10 · Scientific conclusions

## 10.1 What we know
The benchmark's construction, size and composition (§3); that all eight transferred arms score
0.472–0.500 with six significantly below chance; that this replicates across cell lines and is
RBP-specific; that four alternative causes are ruled out with real checks; that RNA encoders are
worse inside CORAL's head; that frozen embeddings beat one-hot by +0.035 at the target token and by
nothing when mean-pooled; that a model trained on the data reaches 0.763 and **ignores its protein
input**; and that at least three features of the benchmark's own construction are individually more
predictive than any transferred model.

## 10.2 What we have demonstrated
The negative transfer result, with its alternative explanations excluded; the protein channel's
irrelevance to ranking; the locality of whatever signal the embeddings carry; and — newly, in this
audit — that the one high AUROC in the CORAL thread (0.9578) is 82.3 % memorisation, that the shared
protein tower is contaminated, and that the RNA-FM checkpoint sits on a 4.4-sd validation spike.

## 10.3 What the evidence suggests
That **task mismatch** is the reason for the chance-level component, and that **window composition**
is the reason for the below-chance component. That **sequence context matters for representation, not
for this readout**, saturating around 500 nt. That **sequence-specific RBPs are easier beyond GC** —
a hypothesis generated post hoc from labelled residuals.

## 10.4 What remains uncertain
Whether anything in the project demonstrates binding signal **beyond composition**; whether
pretraining contributes anything beyond nonlinear featurisation; whether the encoder ranking is real
at n = 1; whether this stack reproduces CORAL's published numbers at all; whether intronic dominance
is *the* explanation; the role of structure; and what the project's best model would score on the
held-out split.

## 10.5 What we cannot conclude
That pretrained RNA language models are poor RNA representations (they were tested zero-shot on a
task they were not trained for). That RNA-specific pretraining is useless (probed, all three RNA
encoders beat DNABERT-2 in 63/63). That protein information is useless for RNA–protein binding in
general (it was shown not to contribute **in these two models on this benchmark**, where matching
removes most of what distinguishes one RBP's sites from another's). That longer context does not help
(§7.3d: +0.0925 across 45/45 RBPs). That the task is unlearnable (0.763 and 0.790 exist). And nothing
resting on `CORAL_failure.md` §10.3, the P5 coefficient table, or the 0.9578 parity figure.

## 10.6 Which original hypotheses remain unanswered
- **"More context improves prediction"** — answered four ways, the answers conflict, and the
  reconciliation (§7.3) was never articulated by the project.
- **"The task is learnable"** — the supporting evidence has no artifact and its interpretation is
  contested by the composition finding.
- **"Pair-level training teaches protein priors rather than site discrimination"** — the project's own
  leading explanation, **never tested**, because the experiment that would test it was superseded on
  the day it was designed.

## 10.7 The defensible-conclusions table

| Research question | Evidence | Main result | Strength of evidence | Limitations | Defensible conclusion |
|---|---|---|---|---|---|
| Does a pretrained pair-level RNA–protein model transfer zero-shot to eCLIP site discrimination? | 8 runs × 1.17 M sites × 98 RBPs; 4 alternative causes ruled out; independent recomputation reproduces all 8 means to 4 dp | **No.** 0.472–0.500; 6 of 8 significantly below chance; 61/98 RBPs below chance | **Strong** | No positive control that this stack reproduces CORAL's published numbers; 3 of 8 arms from external un-versioned code | **Pretrained CORAL does not transfer; it is systematically inverted, not merely uninformative.** |
| Is the failure an artifact of implementation, labels, windows, negatives or leakage? | Bit-identical reproduction; checkpoint hash; 996/996 genome checks; label polarity on 3 experiments; −81 % negatives → ≤ +0.047; gene overlap label-balanced (AUC 0.500) | **No.** All five ruled out | **Strong** | The independent window-check scripts are no longer on disk | **The negative result is real and not a bug.** |
| Do RNA-specific encoders improve CORAL? | Paired over 98 RBPs, fold 256, L1001 | **No, significantly worse.** RNA-FM −0.0219 (p = 0.0002), RiNALMo −0.0265 (p < 1e-4) | **Moderate** | n = 1 seed; epoch chosen per encoder on the reported split; RNA-FM's epoch is a 4.4-sd spike; shared protein tower contaminated (70.5 %) | **Within CORAL's head, swapping to an RNA encoder does not help and probably hurts — but the comparison is confounded and must be reported as such.** |
| Does more sequence context improve prediction? | Four experiments, three designs | **Depends on the readout.** Probe: **+0.0925, 45/45 RBPs**. CORAL length ladder: +0.0240, only toward chance. CORAL fixed readout: **−0.00004**. HydraRNA: null, sign-unstable | **Mixed; (d) strong, (b) strong null, (c) weak** | (c) uses 1.15 % of sites; (b)/(c) conflate receptive field with position and lack a positional control; (d) is collaborator C's dataset build | **Context improves how a frozen encoder represents a site (large, monotone, saturating ~500 nt) and does not rescue a head that cannot rank these windows.** |
| Do frozen pretrained representations contain linearly accessible site information? | 630 probes, 5.19 M windows, 63 RBPs, all converged; leakage control | **Yes, but barely above one-hot.** RNA-FM target 0.790 vs one-hot 0.755 (+0.035, 62/63, Holm p ≤ 2e-12) | **Strong for the contrast, weak for its meaning** | **No untrained-encoder control**; GC confound untested on the saved predictions; DNABERT-2's target token spans 5.74 nt | **Frozen RNA-LM embeddings carry real, strictly local, modest information about crosslink sites beyond position-aware one-hot encoding.** |
| Is that information local or distributed? | mean-pooled vs target-token, 3 encoders | **Strictly local.** mean − one-hot = −0.001…+0.004, **Holm p = 1.000** | **Strong** | Mean pooling is one of many aggregations | **Whatever the encoders know about a crosslink site lives in the token at that site.** |
| Do multimodal models benefit from protein information? | MuSIC permuted-protein control (63 RBPs); CORAL 8-RBP swap; η² decomposition; the broadcast-constant architecture | **No, for the best model.** 0.7631 real vs **0.7636 permuted**; CORAL's wrong protein scores higher (0.529 vs 0.519) | **Strong for MuSIC-centre, moderate overall** | One architecture, one dataset, one cell line; the weaker gpool readout does gain (+0.0165); no architecture ablation | **On this benchmark the protein channel contributes a per-protein offset and no ranking; the best model is effectively protein-blind.** |
| Do models exploit simple sequence features? | GC alone 0.5822 [C]; nearest-site distance 0.6018 [C]; GC-richer positives in 60/63; k-mer baselines 0.65–0.70 [D]; composition-only out-of-sample 0.669–0.714 [D]; external sequence-only control matches the LM | **Yes — and the simple features beat the pretrained models** | **Moderate** (the strongest pieces are [D]) | The decisive numbers have no surviving artifact and were never recomputed; the external control covers 2 RBPs | **Composition and site geometry alone separate the classes better than any transferred model. How much of any model's performance is binding rather than composition is unresolved.** |
| Are performance differences between RBPs real? | τ 0.03–0.07, I² 0.96–0.99; cross-cell-line Spearman 0.63–0.87, side agreement 30–41/42 | **Yes, real and reproducible** | **Strong** | Partly composition: after balancing, cross-cell-line Spearman falls to 0.12–0.66 | **Between-RBP differences replicate across cell lines; a substantial part of them is window composition rather than protein biology.** |
| Do all models fail on the same RBPs? | κ 0.16–0.49; all-wrong 0.262 vs 0.143, all-right 0.234 vs 0.116 (q = 1.9e-17); between-run RBP-level Spearman 0.007 to −0.159 | **At pair level yes; at RBP level no** | **Strong (pairs), contradicted (RBPs)** | The two levels have been conflated in the project's prose | **The encoders share a pair-level failure mode; their per-RBP rankings do not agree across model families.** |
| Are easy RBPs the ones with strong motifs? | ρ 0.62/0.73/0.71 (H1); top-1-share ρ −0.56/−0.34 (H2); ρ(motif strength, GC shift) = 0.894 | **H1 supported but confounded; H2 not supported** | **Weak** | Circular (motifs and labels from the same assay); 25 uncorrected correlations on 63 RBPs; the notebook has no saved outputs (reproduced by this audit) | **Motif strength correlates with predictability but is nearly collinear with the GC shift; motif diversity does not explain difficulty.** |
| Could task mismatch explain the poor transfer? | 90.3 % intronic; protein length 2.2×; CORAL labels predictable from protein (0.615) not RNA (0.362); composition score anti-predicts (0.429); 5′UTR 0.62–0.68 vs intron 0.46–0.49 | **Consistent, never tested** | **Weak (correlational only)** | **The decisive experiment was specified and not run**; CORAL's training set is not on disk | **Task mismatch is the leading explanation and remains a hypothesis.** |
| Do train and evaluation negative sampling differ meaningfully? | CORAL: degree-corrected random re-pairing. Benchmark: same gene, same region, same centre base, ≥ 512 nt away | **Yes, fundamentally** | **Strong (by construction)** | No experiment isolates it | **CORAL was trained to tell apart molecules that do and do not interact, and evaluated on telling apart two windows of the same molecule. The negative definitions share nothing.** |
| Is the benchmark free of leakage? | Gene ids disjoint; 2.20 % near-duplicates (≤ 0.0013); **64.2 % cross-cell-line training-gene overlap**; ~29 % homologous test genes; 77,639 identical sequences with opposite labels | **No** | **Strong** | Homologue leakage counted, never controlled; cross-cell-line overlap newly quantified here | **Within-cell-line, same-RBP leakage is measured and negligible. Cross-cell-line and homologue leakage are large, uncontrolled, and bear on the probing and MuSIC results more than the zero-shot ones.** |
| Does this implementation reproduce CORAL's published performance? | 3 sample pairs (cognate 0.965); bit-identical reproduction of independent code; parity run 0.9578 | **Unknown** | **Weak** | **The benchmark archive is not on disk; the 0.9578 is 82.3 % memorisation** | **No evidence in this project establishes that the CORAL implementation used here reproduces its published numbers. Implementation error is nonetheless unlikely.** |

---

# 11 · Missing analyses and future work

**[I] None of these were executed — the brief forbids it. Each states its purpose and the specific
uncertainty it resolves.** Ordered by value per unit of effort.

## A · Possible with existing results and predictions (no new inference)

| # | Analysis | Resolves | Why it is first |
|---|---|---|---|
| **A1** | **Re-run the composition-balanced re-evaluation.** All inputs are on disk (`site_features/rbps/*.parquet`, `unify/{sites,predictions}.parquet`) and the method is documented in full | Whether the below-chance component is composition and whether the residual is chance — **the project's most important finding, currently prose only** | Recovers a lost load-bearing claim for a few CPU-hours |
| **A2** | **GC-matched re-evaluation of the 630 saved probe predictions** | How much of the +0.035 embedding-over-one-hot advantage survives composition matching | The predictions *are* saved; the project proposed this and never did it |
| **A3** | **Refit the P5 pairs model with `cpg_oe`** | Whether the published 5′UTR and coverage effects are real or absorbed | A shipped table is currently mis-specified |
| **A4** | **Re-run script 09 of the heterogeneity analysis** | Produces the absent `REPORT.md`, `MASTER_TABLE_hypotheses.csv` and `T12_partial_correlations.csv` that its own README promises | A silent failure, trivially fixed |
| **A5** | **Report AUPRC, balanced accuracy and F1 for the probing study** | The probes report AUROC only; the AUROC/AUPRC dissociation in the CORAL arms suggests the extra metrics carry information | Cheap; the predictions are saved |
| **A6** | **Threshold selection on validation, everywhere** | Whether macro-F1 0.41 vs AUROC 0.48 is a real calibration failure or an artefact of the fixed 0.5 threshold | One line of code |
| **A7** | **Quantify the homologue-leakage effect** by removing test genes with a train homologue and recomputing | Turns a counted ~29 % into a measured effect — the largest uncontrolled leakage channel in the probing study | Gene homology is already annotated |
| **A8** | **Quantify the cross-cell-line leakage effect** on MuSIC and the probes | **[C]** 64.2 % overlap, newly measured here, effect unknown | A real bug of this kind already bit once |
| **A9** | **Test the DNABERT-2 tokenisation confound** by stratifying its probe results on target-token span | Whether DNABERT-2's sub-one-hot performance is real or a tokenisation artefact | The span data are on disk and were never analysed |
| **A10** | **Report the full RNA-FM training curve** and re-select the epoch by a stated rule | Whether the 4.4-sd spike is signal or noise | Honesty about §8 item 8, at zero cost |
| **A11** | **Separate region, composition and region length** in the 5′UTR-vs-intron gradient | Whether biotype or composition drives the largest stratified effect in the project | They are collinear and were never separated |
| **A12** | **Report the assay's own reproducibility ceiling** (replicate Jaccard, multi-read fraction) alongside every model number | Puts 0.76 in context against an assay whose replicates agree at Jaccard 0.043 | Already computed here |
| **A13** | **Stratify every zero-shot result by whether the RBP is one of the 41 CORAL training positives** | Whether familiarity with the *protein* explains any of the per-RBP spread — the most direct test of the protein-prior hypothesis still available without new inference | 41 vs 57 RBPs, predictions saved, never done |
| **A14** | **Analyse the attention profiles at the other four window lengths** | **[C] 161 GB of per-head attention profiles exist for all five lengths × 98 RBPs; only L201 was ever analysed.** Whether the null attention-localisation result (mean 0.5002) holds as the receptive field grows | The most expensive artifact in the project, 80 % unexamined |
| **A15** | **Re-split by homology using `rbpkit`'s own `split_by: homology` mode and re-evaluate** | Converts the 30.1 % homologue overlap from a counted risk into a measured effect, using a control the builder already implements | No new code needed |

## B · Requiring additional inference (no training)

| # | Analysis | Resolves |
|---|---|---|
| **B1** | **Recompute the supervised sequence baselines** on all 98 RBPs and **save the per-site scores** | Restores the project's positive control with an artifact, and makes A1 extensible to the baselines — closing the one circularity that currently blocks the main conclusion |
| **B2** | **Probe a randomly initialised encoder of each architecture** | Separates pretraining's contribution from nonlinear featurisation. **The strongest missing control in the project** |
| **B3** | **Probe layers other than the last** | **[C]** Middle layers beat the final layer by up to 0.056 in collaborator C's sweep; every experiment here used the final layer |
| **B4** | **Score CORAL on its own published benchmark** (requires obtaining the archive) | The absent positive control (§8 item 12) |
| **B5** | **Score `joint63_centre_20k` on the held-out test split** | The project's best model has never been evaluated |
| **B6** | **A positional control for the context arms** — same receptive field, readout slice moved | Disentangles receptive field from position in the input (§8 item 16) |
| **B7** | **Extend the sequence-only confounder control to the full RBP panel** | Turns the strongest external check (n = 2) into a general result |
| **B8** | **Score the benchmark with `clip_index` given and withheld** | Measures the label shortcut carried by the stored inward shift |

## C · Requiring additional model training

| # | Analysis | Resolves |
|---|---|---|
| **C1** | **The eCLIP-trained CORAL head**, exactly as specified on 2026-12-13: same frozen RNA-FM head, same cached protein states, same loss, trained on the eCLIP train split, gene-held-out, with shuffled-protein and k-mer controls in the same job | **Task mismatch, by intervention.** The leading explanation for the entire negative result is currently correlational. **This is the single most valuable experiment the project could run.** |
| **C2** | **Replicate seeds** — at least 3 per encoder, with the seed bug fixed | Every encoder comparison is n = 1 and not even nominally seeded |
| **C3** | **Train the frozen variants with a held-out third split** | Removes the selection-on-the-reported-split bias (§8 item 8) |
| **C4** | **A protein-present-versus-absent architecture ablation** | The protein finding rests on permutation only |
| **C5** | **Train on composition-matched negatives** | Whether a model can learn binding when composition is removed by design rather than by post-hoc balancing. **The definitive version of A1/A2** |
| **C6** | **A per-nucleotide readout on CORAL's architecture** | Whether the failure is the training task or the mean-pooled pair readout — the two are currently confounded |

## D · Longer-term directions

- **A composition-matched benchmark.** Everything in §8 items 1, 22 and 23 points the same way: the
  benchmark's negative design is the limiting factor. Rebuilding with composition matching, at the
  cost of yet more positives, would make every result interpretable.
- **Transcript-level resolution.** There is none anywhere; isoform structure is invisible, and for a
  task that is 90 % intronic that is a substantial omission.
- **Multi-replicate labels.** With a replicate Jaccard of 0.043, label noise plausibly dominates the
  residual.
- **Structure.** Never measured; ViennaRNA was never installed; MuSIC's structure channel was never
  ablated.
- **Calibration as a first-class outcome.** Collaborator C's suite records ECE and NLL; nothing else in
  the project does, and the one project finding about calibration (margins shift without ranking
  changing) was never followed up.
- **Evaluation on called peaks** rather than raw crosslinks, which would change what a positive means.

---

# 12 · Figures and visualisations

## 12.1 What exists

**[C]** **247 figures** on disk (PNG/PDF/SVG, excluding `.pixi` and vendored-model assets):

| Location | Count | What they show |
|---|---|---|
| `failure_analysis/features` | 72 | per-site feature distributions and strata |
| `linear_probing/motifs/positional` | 63 | positional 4-mer profiles per RBP |
| `failure_analysis/baseline` | 36 | per-run metric distributions, heterogeneity |
| `performance_heterogeneity_analysis/figures` | 16 (8 × PNG+PDF) | the T1–T11 analysis |
| `failure_analysis/pairs` | 12 | within-cell concordance, trees |
| `failure_analysis/similarity` | 10 | training-set overlap |
| `coral_hydra_rna/context`, `coral_rna_fm/context` | 8 + 8 | the context arms |
| `linear_probing/summary` + `summary_all63` | 10 | probe AUROC distributions and contrasts |
| `linear_probing/motifs` | 2 | motif strength vs AUROC |
| `CORAL/results/eclip_l201_attention_localization` | 2 | attention–crosslink localisation |

**Tables:** T1–T11 (+ T4b, T8b, T8c). **[C] T12 is absent — script 09 failed.**
**[V]** `CORAL_failure.md` §8.7 records its own figures as **"Not produced."**

## 12.2 Figures the existing results could support, and the question each answers

**[I] Not restricted to what would fit in a paper.** Grouped by what they would establish.

### The headline
1. **Forest plot of all eight runs' mean AUROC with CIs over RBPs, chance line marked.** — *Is the
   failure systematic?* The single most important figure the project does not have.
2. **Per-RBP AUROC heatmap, 98 RBPs × 8 runs, ordered by mean, diverging colour centred on 0.5.** —
   *Which RBPs fail, and do the runs agree?* Would show the 17 always-inverted RBPs and the weak
   between-family agreement in one panel.
3. **HepG2 vs K562 scatter of per-RBP AUROC, one panel per run, with the Spearman.** — *Does the
   failure replicate?*
4. **A single ladder plot of all comparable mean AUROCs** — 8 CORAL arms, 10 probe feature sets,
   MuSIC real and permuted, the 6 supervised baselines, the 3 composition models — with comparability
   groups shaded and provenance marked. — *How do the numbers in this project actually relate?*
   **This is the figure a reader needs most and no document contains it.**

### Context — the reconciliation
5. **All four context experiments on one axis** (CORAL length ladder, CORAL fixed-readout, HydraRNA
   ladder, collaborator C's probe ladder), x = context in nt, y = mean AUROC, one line each. — *Why do the
   context results appear to contradict each other?*
6. **Margin-shift vs AUROC-change scatter per experiment for the context arms.** — *Does context
   change calibration without changing ranking?*
7. **The CDS-specific context effect by region and gene length.** — *Where does context help, and why
   is it lost at 10 kb?*

### Composition — the confound
8. **Per-RBP GC shift (positives − negatives) vs mean AUROC, coloured by model family.** — *How much
   of the between-RBP pattern is composition?*
9. **Raw vs composition-balanced AUROC, paired, per run** (needs A1). — *What survives balancing?*
10. **ROC curves of GC alone, nearest-site distance alone, and `xl_in_window` alone, against the best
    model.** — *Do construction artefacts out-predict the models?*
11. **Distribution of `xl_in_window` by label.** — *How large is the annotation artefact?*

### Probing
12. **Target vs mean-pooled, paired per RBP, all four encoders, with the one-hot line.** — *Is the
    signal local?* The cleanest result in the study and it has no figure.
13. **Layer-by-layer probe AUROC** (collaborator C's data, 33 layers). — *Is the final layer the right layer?*
14. **Probe AUROC vs assay reproducibility (replicate Jaccard) per RBP.** — *Is the per-RBP spread
    label noise?* Never asked.
15. **Leakage-removal effect per RBP, with the headline contrast for scale.** — *Is the control
    adequate?*

### Protein
16. **MuSIC real vs permuted protein, paired per RBP, both readouts.** — *Does the model use the
    protein?* **The project's cleanest result, with no figure.**
17. **The 8×8 CORAL protein-swap matrix as a heatmap.** — *Does CORAL distinguish proteins at all?*
18. **Predicted-positive fraction vs training positive share per protein.** — *The per-protein offset.*

### Training and selection
19. **All four frozen variants' validation MCC by epoch, with the selected epoch marked.** — *Was the
    RNA-FM epoch a spike?* **Would make §8 item 8 visible at a glance.**
20. **Fold-leakage bar chart: fraction of each fold's validation positives seen in training.** — *Why
    is the parity number not evidence?*

### Dataset
21. **The exclusion cascade**, raw crosslinks → matched → final, by region. — *What does matching
    remove?*
22. **The four leakage channels to scale**, as a single bar chart. — *Which leakage matters?*
23. **Window-shift fraction by label and length.** — *How large is the padding-avoidance artefact?*
24. **Replicate Jaccard distribution across 140 experiments.** — *What is the assay ceiling?*

---

# 13 · Evidence and reproducibility

## 13.1 Traceability

Every number in these documents carries a grade (**[V]/[C]/[D]/[I]/[H]/[M]**) and is mapped in
`EVIDENCE_INDEX.md` to the file that holds it or to the script that computed it. `RESULTS_MASTER.csv`
and `PER_RBP_RESULTS.csv` carry a `provenance` field on every row. Nothing in these documents is
invented; where a value could not be established, it is marked **[M]** rather than estimated.

## 13.2 The central verification

**[C]** The auditor recomputed all eight runs' mean AUROC directly from the raw per-site predictions
(`unify/predictions.parquet`, 9,360,160 rows) using an independent Mann–Whitney implementation, and
**reproduced the project's reported values to four decimal places**:

```
0.4722  0.4819  0.4793  0.4873  0.4962  0.4997  0.4777  0.4732
```

Reproduce with:

```bash
cd <repository root>
.pixi/envs/default/bin/python -I appendix/research_audit/_notes/data/recompute_auroc.py
```

The same recomputation established the aggregation convention, confirmed comparability across the
eight arms, and produced the new findings listed in §6.5.

## 13.3 Discrepancies investigated

**[V] Resolved:**
- 1,170,024 vs 1,170,006 vs 1,170,020 sites — all correct for different things; the choice changes
  every mean by < 0.0001.
- The two aggregation conventions — they differ by ≤ 0.004, and the prior audit's table contains both.
- The P4 drop-rule identifiers are inverted relative to the prose; the prose is right.
- `docs/DATA.md`'s intronic fraction and positive counts do not reproduce on eCLIP (47.4 % and
  20,039–65,212 measured against "38 %" and "19.7k–70.1k" documented).

**[V] Demonstrated problems, unresolved:**
- The 8-RBP context pilot contradicts the full run **in sign**.
- The P5 pairs model omits `cpg_oe`, and the refit that showed it matters is deleted.
- The parity run's 0.9578 is 82.3 % memorisation, with no caveat in `parity.json`.
- The RNA-FM epoch is a 4.4-sd validation spike, presented as "best validation".
- `unify/metadata.json` records `checks_failed: 1` and outputs were written anyway.
- Script 09 of the heterogeneity analysis failed silently; three promised outputs are absent.
- Three different RBD attention-head sets are documented.
- HANDOFF quotes 872,088 MuSIC test windows; 515,398 were scored.
- 202 rows of the prior audit's table are transcriptions with no result file on disk.

**[V] Prior-audit coverage boundary.** `PROJECT_SCIENTIFIC_HANDOVER.md` self-dates to 2026-12-13 and
contains no 14/15 December material. Its measurements were verified against `ALL_RESULTS.csv` and
**no contradictions were found**; one claim (GC-as-score 0.618/0.556) is unverifiable because no row
supports it. **Its gap list is stale** — several analyses it calls missing now exist, including the
63-RBP probe it names as decisive. It must not be quoted as a current statement of what is missing.

## 13.4 The reproducibility verdict

| Thread | Rerunnable by an outsider? | Blocker |
|---|---|---|
| Dataset | **No** | `rbpkit` source is on GitHub, but `git_commit: null` in all 299 reports and the building copy has no `.git`: the exact build cannot be identified |
| Zero-shot CORAL | **Partly** | 1 of 4 arms has in-repo code, validated on 1 RBP; 2 arms have no trainable code here; the attention script is truncated |
| HydraRNA | **Partly** | No environment lock file |
| Context | **Partly** | The full HydraRNA run was abandoned |
| Probing | **Yes, with caveats** | Inputs in two collaborators' trees; the motif notebook has no saved outputs (reproduced here) |
| MuSIC | **No** | Not in the repository; commit unrecorded; ProtT5 on an unmerged branch |
| Collaborator C's probes | **No** | Another person's unversioned trees |
| Supervised baselines | **No** | Code absent, logs gone |
| Composition work | **No, but recomputable** | Scripts deleted; **all inputs on disk** |

**[V] The provenance failure that affects everything:** every job log from the HydraRNA, context,
probing and failure-analysis runs records `commit=98a52ad`, which **did not contain the code that
ran**. The 2026-12-15 cleanup commits do not repair this.

## 13.5 Audit integrity

**[V]** No project code, configuration, dataset or result was modified. No training or inference job
was launched. Nothing was committed or pushed. The only new path created by this audit is
`research_audit/`. Three repository commits occurred during the audit window, by a **concurrent
session**, not by this audit; they are documented in `MISSING_INFORMATION.md` with their path mapping.

---

# 14 · For the person writing the paper

**[I] The auditor's recommendation. Three points, in order.**

**1. The negative transfer result is the solid contribution.** It is large, it replicates across cell
lines and RBPs, four alternative explanations are ruled out with real checks, and it has been
independently recomputed from raw predictions. *A published pair-level RNA–protein interaction model,
applied zero-shot to site-level eCLIP discrimination, is systematically inverted* is a result the
field does not have. Pair it with the protein-permutation control, which is the cleanest single
experiment in the project.

**2. The composition confound belongs in the paper, not the supplement.** The project found it
itself, with numbers. The honest headline is conditional on it: simple composition reaches 0.67–0.71
where the transferred models reach 0.47–0.50 and the best trained model reaches 0.76. Publishing the
transfer failure without the confound overstates the benchmark; publishing the benchmark without it
overstates the task. The project's own sentence is the right framing: *"the 'task is learnable'
evidence does not yet show binding signal beyond composition."*

**3. Two cheap analyses would convert the biggest weakness into a measurement, and need no new
training.** Recompute the supervised sequence baselines (§11 B1 — the positive control, currently
prose only), and re-evaluate the 630 **saved** probe predictions with positives and negatives matched
on composition (§11 A2). Both use data already on disk. Together they turn "we suspect it is
composition" into a number.

**Four things not to write.** Do not cite `CORAL_failure.md` §10.3's context pilot (contradicted in
sign). Do not cite the 0.9578 parity figure as performance (82.3 % memorisation). Do not interpret
the P5 coefficient table (mis-specified). Do not state "all models fail on the same RBPs" without
saying *pair-level* — at RBP level, across model families, they do not.

---

# 15 · Final completeness audit

**[I] The brief requires a reconciliation against all discovered experiments and result directories
before finishing. This section records it, including what the last sweep changed.**

## 15.1 Result directories reconciled

Every output directory found under the data root, the CORAL tree, the repository and the three
collaborator trees is attributed to an experiment id in `EXPERIMENT_INVENTORY.md` or classified as
input/vendor/upstream material:

| Tree | Status |
|---|---|
| `results/{coral_hydra_rna, coral_rna_fm, failure_analysis}` and all 10 subdirectories | ✔ attributed (H01–H03, X02–X04, F01–F13) |
| `CORAL/results/` — 24 directories | ✔ attributed (C01–C13) |
| `predictions/{coral, coral_hydra_rna, coral_rna_fm}` | ✔ attributed |
| `linear_probing/` incl. `extension/`, `motifs/`, `summary_all63/` | ✔ attributed (P01–P05) |
| `sequences/L{101,201,401,801,1001}` + `reports/` | ✔ attributed (D01–D06) |
| `protein_embedding{,_esm2raw,_prott5}` | ✔ attributed (D07 — the ESM-2 t33 650M set is a **dead input**, used by no experiment) |
| `clip_processed/` (897 parquet, 299 reports) | ✔ input, from `rbpkit` |
| `Models/{Coral,HydraRNA}`, `annotation/`, `checkpoints/` | ✔ vendor/input |
| `Models/Coral/analyses/{luad_analysis,RBD_analysis}` | ✔ **upstream repository content**, tracked at `MarioCatalano99/Coral` commit `2ad656c` — **not this project's work**, despite shipping result tables |
| The three collaborator trees (A, B, C) | ✔ attributed (C01–C03, M01–M05, R01–R05, and the 212,887-row suite) |
| `performance_heterogeneity_analysis/` | ✔ attributed (A01, partially completed — script 09 failed) |
| `projects/{RNA-LM-benchmark, RNA_LM, RinalMSA}` | ✔ **out of scope — unrelated or sibling projects.** `RNA-LM-benchmark` (4 commits, all 2026-12-15) is a **sibling, not a predecessor**: dataset QC only, no model run, no shared code, data or people. **It must not be described as prior work.** |
| The author's own `{configs,results}` beside the repository | ✔ **empty**; the one prepare job (23961091) was **terminated 19 s after start and never retried** — no independent dataset build was ever completed in this workspace |

**[C] Also reconciled:** all 2,688 `sacct` job records (every family with ≥ 10 jobs attributed), all
247 figures, all 282 HANDOFF entries, all 33 experiment groups and 1,577 granular ids of the prior
audit's index, and all 43,887 rows of its consolidated results table — **of which 52.8 % (23,192)
originate outside the main repository**, with artifacts at **both** ends of its 0.2982–0.9578 AUROC
range (anti-correlated predictions below, a memorised split above).

## 15.2 What the final sweep changed

**[V] One headline claim was reversed.** An earlier draft stated that `rbpkit` was in no git
repository. The **working copy that built the data** has no `.git`, but the package itself is
versioned at `github.com/AI-for-RNA-Biology/rbpkit` (HEAD `e93aef9`, 25 commits). The corrected
claim — recoverable source, unidentifiable build — is in §3.1, §8 item 27, §13.4, `METHODOLOGY.md`,
`EVIDENCE_INDEX.md` and `MISSING_INFORMATION.md`.

**[C] Six findings were added**, each verified by the auditor at the artifact rather than taken from
the report that raised it:

1. **The HydraRNA backbone is ~one-quarter trained and never validated** — `num_updates = 48688` of
   `max_update = 200000`, `disable_validation = True`, `best = None`, read from the checkpoint pickle.
2. **`rbpkit` implements a homology-aware split (`split_by: homology`) that was never used**, while
   its own reports count the leakage it would have prevented (851/2,828 test genes).
3. **Negatives are drawn only inside genes that already carry a positive** — explicitly "a within-gene
   binding task"; the exclusion radius covers all replicates' raw sites before filtering.
4. **161 GB of per-head attention profiles exist for all five window lengths × 98 RBPs; only L201 was
   ever analysed** (§11 A14).
5. **41 of 98 eCLIP RBPs are positives in CORAL's own training set and no result is stratified by it**
   (§11 A13).
6. **A smaller encoder and a non-linear head won** in the superseded legacy study — RiNALMo-Micro
   0.7848 > Giga 0.7719, MLP 0.782 > logistic 0.701 (§7.15 item 7).

**[V] One claim did not reproduce and was not propagated.** A report that `CSTF2`/`CSTF2T` record
`group_column: null` — which would mean two RBPs were split without gene grouping — **could not be
confirmed**: the field appears in none of the 160 `clip_processed` reports checked, all of which
record `split_by: gene`. It is logged as unverified in `MISSING_INFORMATION.md` rather than reported
as a finding.

**[V] One provenance fact needs the author's attention, not a paper's.** The L201 train and
validation window files that every MuSIC number rests on were produced by collaborator B running this
project's own pipeline at commit `a4f5082` and writing into the shared directory. Their README states
that the `test.parquet` files and reports were never modified — the pipeline ran with
`preprocessing.overwrite: false`, which refuses to overwrite. Recorded because the provenance of the
MuSIC inputs depends on it, and because the held-out test files are confirmed untouched. The same
README also remarks on who had and had not been told at the time; that is a matter between the people
involved rather than a finding about the science, and it is deliberately not reproduced here.

## 15.3 Coverage limits of this audit

**[M]** Three things were not resolved and are not resolvable from disk: the contents of CORAL's
published benchmark archive (blocking the one true positive control); the scripts behind the four
scratchpad-only result sets (recomputable, not recoverable); and the per-job logs of the ten
2026-12-10 diagnostics, which `sacct` confirms ran but for which no log file exists.

**[I]** Two of this audit's own limits should be stated plainly. First, the recomputation covers the
**zero-shot CORAL thread end-to-end** and spot-checks the others; the probing, MuSIC and collaborator
numbers were verified against their saved tables, not recomputed from raw predictions. Second, the
repository changed during the audit window, so file paths in `EVIDENCE_INDEX.md` are pinned to
2026-12-15 19:50–20:50 CET and the `linear_probing/` → `src/probing/` move postdates them.
