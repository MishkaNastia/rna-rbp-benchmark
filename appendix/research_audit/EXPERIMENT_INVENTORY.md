# EXPERIMENT_INVENTORY.md

**Complete indexed catalogue of every experiment conducted in the `rna-rbp-benchmark` project**,
including unsuccessful, negative, preliminary, exploratory, superseded and planned-but-not-executed
work.

Audit date 2026-12-15. Labels: **[V]** verified against an artifact · **[C]** computed by the auditor ·
**[D]** documented only, no surviving artifact · **[I]** auditor's inference · **[M]** missing.

People are referred to by role, never by name or cluster account: **collaborator A** built the
dataset (`rbpkit`) and ran three of the eight CORAL arms, **collaborator B** ran MuSIC, the
ProtT5 embeddings and the probes' train/validation windows, **collaborator C** ran the rbpkit
probe suite (thread T6), and **the author** ran everything else.

> **How to read this.** The project's own records contain **1,577 granular `experiment_id` strings**
> across 33 groups. Those are configurations, not experiments. This catalogue defines **52 experiments
> at the scientifically meaningful level** — the level at which a question was asked and answered —
> and points to the granular rows for detail. Numbers quoted here are cross-checked against
> `RESULTS_MASTER.csv` and `PER_RBP_RESULTS.csv`.
>
> **Path note.** `linear_probing/` was moved into the package layout at 2026-12-15 20:29; paths below
> are those under which the experiments ran. See `MISSING_INFORMATION.md` for the mapping.

---

## Index

| ID | Title | Thread | Status |
|---|---|---|---|
| **D01** | eCLIP source-data exploration | Dataset | completed |
| **D02** | Sequence-window pipeline, steps 1–10 | Dataset | completed |
| **D03** | Independent genome reconstruction of L201 | Dataset | completed |
| **D04** | Full L101 training dataset (18.7 M windows) | Dataset | **completed then deleted** |
| **D05** | Length series L101/401/801/1001 | Dataset | completed, **4 of 5 unverified** |
| **D06** | Protein registry construction | Dataset | completed |
| **D07** | ESM-2 t33 650M mean-pooled embeddings | Dataset | **completed, dead input** |
| **D08** | ProtT5 per-residue embeddings | Dataset | completed, **on an unmerged branch** |
| **C01** | CORAL positive control on sample pairs | T1 | completed |
| **C02** | CORAL inference port + QKI parity | T1 | completed |
| **C03** | Inference-path parity (cached vs live protein tower) | T1 | **completed, invalid as evidence** |
| **C04** | Released CORAL zero-shot at L201 | T1 | completed |
| **C05** | Released CORAL window-length ladder | T1 | completed |
| **C06** | Frozen DNABERT-2 CORAL — fold-256 training | T1 | completed |
| **C07** | Frozen RNA-FM CORAL — fold-256 training | T1 | completed, **epoch is a validation spike** |
| **C08** | Frozen RiNALMo-mega CORAL — fold-256 training | T1 | completed |
| **C09** | Three frozen variants zero-shot on eCLIP | T1 | completed |
| **C10** | Eight-run unification over 1.17 M sites (P1) | T1 | completed, `checks_failed: 1` |
| **C11** | Attention–crosslink localisation | T1 | completed, negative |
| **C12** | CORAL smoke tests | T1 | completed (pipeline only) |
| **C13** | Fold-leakage audit of the released checkpoint | T1 | **completed by the auditor** |
| **H01** | HydraRNA integration + state cache | T2 | completed |
| **H02** | HydraRNA CORAL — fold-256 training | T2 | completed |
| **H03** | HydraRNA GPU-memory probe | T2 | completed (misnamed) |
| **X01** | Window-length pilot, 8 RBPs | T3 | **completed, superseded, contradicted** |
| **X02** | RNA-FM context vs window, full benchmark | T3 | completed, **precise null** |
| **X03** | HydraRNA full-gene context (exp 1) | T3 | completed, null, sign-unstable |
| **X04** | HydraRNA increasing context 100k (exp 2) | T3 | completed, null |
| **X05** | HydraRNA increasing context, all sites | T3 | **abandoned (budget)** |
| **X06** | Fair HydraRNA vs RNA-FM comparison | T3 | **designed, never implemented** |
| **F01** | P2 — baseline metrics, heterogeneity, contrasts | T7 | completed |
| **F02** | P3 — similarity to CORAL's training data | T7 | completed, negative |
| **F03** | P4 — negative-exclusion sensitivity | T7 | completed, negative |
| **F04** | P4 — per-site features and strata | T7 | completed, 57 tasks failed then fixed |
| **F05** | P5 — within-cell pair analysis | T7 | completed, **model mis-specified** |
| **F06** | P6 / stage 9 — secondary structure | T7 | **planned, never started** |
| **F07** | Stage 11 | T7 | **undefined anywhere** |
| **F08** | Supervised sequence baselines | T7 | **completed, all artifacts lost** |
| **F09** | Composition-balanced re-evaluation | T7 | **completed, all artifacts lost** |
| **F10** | Out-of-sample composition model | T7 | **completed, all artifacts lost** |
| **F11** | 8-RBP protein-swap matrix | T7 | completed, negative |
| **F12** | Protein prior / per-protein offset | T7 | completed |
| **F13** | RBP all-vs-all homology vs score | T7 | **completed, artifacts lost** |
| **F14** | eCLIP-trained CORAL head | T7 | **designed in full, never run** |
| **F15** | CORAL benchmark reproduction (E1) | T7 | **blocked — archive not on disk** |
| **P01** | Probing step 1 — site table | T4 | completed (built twice) |
| **P02** | Probing — 15-RBP pilot | T4 | completed |
| **P03** | Probing — extension to 63 RBPs | T4 | completed |
| **P04** | Probe leakage control | T4 | completed |
| **P05** | Motif predictability (H1/H2) | T4 | completed, **no saved outputs** |
| **P06** | GC-matched re-evaluation of saved probes | T4 | **proposed, never run** |
| **P07** | Untrained-encoder control | T4 | **never proposed** |
| **M01** | MuSIC sanity check | T5 | completed (PASS) |
| **M02** | MuSIC joint-63 training series | T5 | completed (1 OOM failure) |
| **M03** | MuSIC permuted-protein identity control | T5 | completed, **decisive negative** |
| **M04** | MuSIC `joint63_centre_20k` on test | T5 | **not executed** |
| **M05** | MuSIC split-leakage bug | T5 | found and fixed |
| **R01** | Collaborator rbpkit probe suite | T6 | completed (collaborator) |
| **R02** | `allRegions150k` legacy probe sweep | T6 | completed, superseded |
| **R03** | Validation-selected prediction thresholds | T6 | completed |
| **R04** | TCGA LUAD stage association | T6 | completed (orphan) |
| **A01** | Performance-heterogeneity analysis T1–T11 | Analysis | **partially completed — script 09 failed** |
| **A02** | Independent recomputation of the benchmark | Analysis | **completed by the auditor** |

---

# Dataset experiments

## D01 — eCLIP source-data exploration

**Research question.** What is in the rbpkit-processed eCLIP data: which files, RBPs, cell lines,
columns, coordinate conventions, and how are positives and negatives represented?
**Hypothesis.** None — this was reconnaissance. **[D]** The user's instruction was explicitly
*"Show me the findings before proceeding."*
**Motivation [D].** The project began as a dataset-construction task; nothing could be designed
before the inputs were understood.
**Design.** Read-only inspection of all of `paths.clip_dir`; coordinate conventions checked against
the genome FASTA for three experiments (AUH, HNRNPU K562, FUS iCLIP).
**Methods.** `src/data/clip.py`, `src/data/sites.py`, `src/data/discover.py`.
**Dataset.** 897 parquet files; 299 reports with one identical rbpkit parameter set.
**Results [V].** eCLIP_HepG2 63 RBPs, eCLIP_K562 77 (HNRNPU rep1 only), iCLIP 20. **837 split files**
in the configured protocols; 42 RBPs in both cell lines, **98 distinct**. Coordinates confirmed:
`seq_col` is the gene span, uppercase, reverse-complemented on the − strand; `start_col`/`end_col` are
0-based half-open 1-nt; the base at `pos_col` equals the genome base (**300/300** verified on AUH).
Labels 1:1 per gene and region, same centre base, negatives ≥ 513 nt away.
**Interpretation.** Established the data model for everything that followed, and — on day one —
identified three of the project's eventual central problems.
**Limitations.** Exploration scripts were deliberately kept in a session scratchpad and are gone.
**Relationship.** Directly produced D02. The three risks it raised (homologue leakage, padding leak,
the CGI99→NUDT21 mis-alias) became long-standing open questions.
**Evidence.** `docs/DATA.md`; `docs/HANDOFF.md` 2026-12-01 12:48; `_notes/A_data.md`.
**Status.** Completed.

## D02 — Sequence-window pipeline, steps 1–10

**Research question.** Can a reproducible, configuration-driven pipeline turn rbpkit site tables into
fixed-length sequence windows with verifiable correctness?
**Motivation [D].** Explicit user instruction, built one approved step at a time.
**Design.** Ten steps: discovery → cleaning → windowing → explode → `src/` refactor → metadata →
stable identifiers → multi-file `process_file` → Hydra config and entry point → full dataset.
Step 3 was **redefined mid-stream** from "explode" to "windowing", changing the pipeline order.
**Methods.** `src/data/{discover,clip,sites,windows,labels,identifiers,metadata,schema,pipeline,
prepare,checks,validation}.py`; `conf/prepare.yaml`; `scripts/prepare_sequences.py`.
**Results [V].** The L201 test set: 140 files, **1,170,024 sites**, 286 s, ≤ 3.45 s and 2.14 GB per
file.
**Interpretation.** The benchmark exists and its construction is auditable.
**Limitations.** Depends entirely on rbpkit, which is unversioned.
**Relationship.** The substrate of every later experiment.
**Evidence.** `README.md`; `docs/HANDOFF.md` 2026-12-01 13:20 → 19:55; `_notes/A_data.md`.
**Status.** Completed.

## D03 — Independent genome reconstruction of L201

**Research question.** Are the windows correct, as judged by code that does not share the pipeline's
assumptions?
**Hypothesis [D].** *"The pipeline's own checks share its code and assumptions, so a shared mistake
(strand, off-by-one, which end `pos_col` counts from) would pass them."*
**Motivation [D].** The user asked for a test that *"makes sure all the columns exist and all the
values make sense"*; the independent rebuild was Claude's addition and the user kept it.
**Design.** `src/verify` redoes every row from the raw rbpkit files with separate code, compares every
window against the genome FASTA — **which the pipeline never reads** — and checks coordinate columns
nothing else checks.
**Results [V].** **996/996 checks passed**, no error found, ~3 min and 0.9 GB per set (job 24529943).
Separately, **67,126 windows, 0 mismatches** on the L101 *training* set.
**Interpretation.** **This is the single strongest piece of evidence in the project that the negative
transfer result is not a data bug.** It is the reason the failure was treated as a finding.
**Limitations.** **[V] Only L201 was independently verified.** L101/401/801/1001 rely on in-pipeline
checks only. The 2026-12-03/04 hand-verification scripts (`check_by_hand.py`, `genome_check.py`,
`battery.py`) are **gone**.
**Relationship.** Made D05 and all of T1 interpretable.
**Evidence.** `src/verify/`; `conf/verify.yaml`; `docs/HANDOFF.md` 2026-12-04 19:27 → 21:26.
**Status.** Completed for L201; unverified for four of five length sets.

## D04 — Full L101 training dataset, then deleted

**Research question.** Can the pipeline produce the full training-scale dataset?
**Results [V].** Job 24227220 COMPLETED; **18,740,250 windows** (train, both replicates), 3.73 GB
against a 3.80 GB prediction (2 % error). **[C]** The auditor independently reproduced the count from
the source files.
**Interpretation.** The pipeline scales.
**Limitations.** **[M] The dataset was deleted and no entry records why.** Its statistics survive only
in the saved outputs of an untracked notebook.
**Status.** **Completed then deleted.**

## D05 — Length series L101/401/801/1001

**Research question.** Produce the same sites at four further window widths for the context work.
**Motivation [D].** User instruction: *"prepare to run on both cell lines replicate 1 but only split
test on lengths 101, 401, 801, 1001."*
**Design.** Four prepare jobs, each gated `afterok` on a verify job. `conf/data/default.yaml` was not
edited (lengths passed as Hydra overrides), so the default stays `length: 201`.
**Results [V].** 1,170,024 / 1,170,024 / 1,170,024 / 1,170,022 / 1,170,020 sites; 0/0/0/2/4 sites
dropped; 0.19/0.41/0.85/1.67/2.05 % windows shifted inward. **[C]** Nesting verified: 2,000/2,000 L101
windows are site-aligned substrings of their L1001 counterparts.
**Interpretation.** A clean length series over identical sites — the correct design for a context
ablation.
**Limitations.** Independent verification covers L201 only. The shifted-window fraction is
label-correlated and grows with L.
**Status.** Completed; **4 of 5 sets independently unverified.**

## D06 — Protein registry construction
**Results [V].** 126 manifest labels → 125 UniProt-resolved (all reviewed) → **111** at ≤ 1022 aa
(126 − 1 − 14 = 111). The one identity failure is TBRG4/FASTKD4; the 14 are length exclusions.
**[C]** The 111 labels are only **109 distinct accessions**. Four CSV SHA-256 hashes reproduced
exactly.
**Limitations.** **[M] No UniProt release recorded.** `CGI99 → NUDT21 (O43809)` is a flagged,
never-resolved mis-alias (harmless: iCLIP-only).
**Status.** Completed.

## D07 — ESM-2 t33 650M mean-pooled embeddings
**Results [V].** 111 × 1280 mean-pooled vectors produced.
**Interpretation.** **A dead input.** Nothing in `src/`, `scripts/` or `conf/` reads
`embeddings.npz`, and the producing script is not in the repository. **Do not confuse this model with
CORAL's protein tower (`esm2_t30_150M`, 640-d).**
**Status.** Completed; unused.

## D08 — ProtT5 per-residue embeddings
**Results [V].** ProtT5-XL-UniRef50, encoder-only, float32, per-residue (L_P, 1024), 111 files,
229 MB, U/Z/O/B→X, `</s>` dropped — MuSIC's own recipe. **4 min 11 s on one rtx4090**, MaxRSS 1.1 GB
(job 24351654).
**Limitations.** **[V] All of the code is on an unmerged remote branch, `*/prott5-embedding`**
(a collaborator's; 8 commits, tip 2026-12-03). On the shipped branch there is no `protein_prott5_dir` and no
transformers/sentencepiece in `pixi.toml`, so **the run is unreproducible from the release**.
**Status.** Completed; off the release branch.

---

# T1 — Zero-shot CORAL on eCLIP

## C01 — CORAL positive control on sample pairs
**Research question.** Does the released checkpoint behave sensibly on inputs of the kind it was
trained on?
**Results [V].** Job 24830028, 2 min 56 s. Three PDB complexes; the cognate 1VBX pair scores **0.965**.
Nine pair combinations recorded.
**Interpretation.** The checkpoint works on pair-level inputs. **This is the only positive control in
the project that the model is functional at all**, and it covers 3 complexes.
**Limitations.** Three pairs. It does **not** establish that the implementation reproduces CORAL's
published benchmark numbers — see **F15**.
**Status.** Completed.

## C02 — CORAL inference port and QKI parity
**Research question.** Does an in-repo reimplementation of CORAL inference reproduce the colleague's
external code exactly?
**Motivation [D].** Three of the four arms came from a colleague's un-versioned working copy; the
project needed at least one arm it owned.
**Design.** Port the inference path into `src/coral_pipeline/`, score QKI L201, compare with the
colleague's parquet row by row.
**Results [V].** **Bit-identical: max Δ = 0.0 over 21,756 rows.** The colleague's `epoch-4.pt` also
re-evaluates to every digit.
**Interpretation.** **Decisive.** The implementation is faithful and the failure is not an inference
bug.
**Limitations.** **[V] One RBP.** The other 97 RBPs and the other three arms were never
cross-validated. `predict_window_attention_profiles.py` is **truncated and exits 0 doing nothing**.
**Relationship.** Made every later T1 conclusion defensible.
**Evidence.** `src/coral_pipeline/predict.py`; `docs/HANDOFF.md` 2026-12-11 18:00; `_notes/B_coral.md` §11.2.
**Status.** Completed.

## C03 — Inference-path parity, cached vs live protein tower
**Results [V].** On componentwise fold 2161, the cached-protein path matches the live path to
max |Δp| = **1.013e-06**, with AUROC **0.9578**.
**Interpretation.** The caching is correct. **But the 0.9578 is not evidence of model quality.**
**[C]** **1,726 of 2,098 (82.3 %)** of that fold's validation positives are pairs the released
checkpoint trained on as positives. **The number is memorisation, and `parity.json` carries no
caveat.**
**Status.** Completed as a parity check; **invalid as performance evidence.**

## C04 — Released CORAL zero-shot at L201
**Research question.** Does the released CORAL rank true crosslink windows above matched negatives?
**Hypothesis [I, reconstructed].** Yes — this is the project's implicit founding assumption.
**[D]** stated retrospectively in the prior handover: *"the released CORAL, applied zero-shot to
(window, protein) pairs, should rank true crosslink windows above matched negatives."*
**Design.** One (window, protein) pair per site; score = softmax P(interacting); no training.
**Dataset.** 1,170,024 L201 windows, 98 RBPs, 140 experiments, test split.
**Results [V, C].** Mean AUROC over 98 RBPs = **0.4819** (convention 1). 26 of 98 RBPs above 0.5.
Macro accuracy 0.4943, macro-F1 0.4118. Best PTBP1, worst KHDRBS1.
**Interpretation.** **The model does not transfer.** And it is not merely uninformative: the ranking
is systematically inverted.
**Limitations.** Zero-shot by design; no positive control on CORAL's own benchmark exists (F15).
**Relationship.** Everything after 2026-12-10 follows from this result.
**Evidence.** `<root>/CORAL/results/eclip_l201_test_classification_metrics/`;
`B_coral_eclip_classification_metrics.csv`.
**Status.** Completed.

## C05 — Released CORAL window-length ladder
**Research question.** Does widening the window improve the zero-shot ranking?
**Hypothesis [I].** Yes — more context, less distribution shift.
**Design.** Same sites, five widths (L101–L1001); only window width changes; nested windows.
**Results [V, C].**

| Length | Mean AUROC | RBPs > 0.5 |
|---|---|---|
| 101 | 0.4722 | 17 |
| 201 | 0.4819 | 26 |
| 401 | 0.4793 | — |
| 801 | 0.4873 | — |
| 1001 | 0.4962 | — |

**[C]** L1001 − L101 = **+0.0240 [0.0147, 0.0333]**, p < 1e-4, improved in **65/98** RBPs;
Spearman(length, mean AUROC) = 0.900, p = 0.037; **+0.0059 [+0.0030, +0.0089] per doubling**.
L401 is a local dip (L401 − L201 = −0.0026). **Macro-F1 moves the other way (−0.0085).**
**Interpretation.** Length helps monotonically **toward chance and no further**. A real effect with no
practical consequence.
**Limitations.** Longer windows contain more crosslinks of the same experiment, so part of the gain
may be annotation artefact rather than context. The shifted-window fraction also grows with L.
**Relationship.** Motivated X02–X04 (receptive field at fixed readout), and **contradicts X01**.
**Evidence.** `B_coral_length_comparison_{aggregate,per_rbp,relationship}.csv`;
`J_recomputed_length_trend.csv`.
**Status.** Completed.

## C06–C08 — Frozen-encoder CORAL training on fold 256
**Research question.** Does replacing CORAL's LoRA-adapted DNA encoder with a frozen RNA-specific
encoder, keeping the fusion stack, produce a better model?
**Hypothesis [I].** Yes — an RNA encoder should represent RNA better than a DNA encoder.
**Design.** Identical protocol across all three: fold `componentwise_splits_60_80/256` (24,100 train /
3,744 val pairs; **[C]** train↔val RNA and protein overlap both 0), lr 1e-5, 10 epochs, 5 % warm-up,
seed 42, `parent_batch_size 1`, the same ESM-2 state cache. **Only the backbone and the selected epoch
differ.** Frozen encoder; trained parts = fresh projection + 2 cross layers + pooler + classifier.
**Results [V].** Best validation MCC: **RNA-FM 0.6170 (ep 4)**, **DNABERT-2 0.5820 (ep 3)**,
**RiNALMo-mega 0.5360 (ep 4)**. DNABERT-2 overfits hardest (val loss × 1.70).
**Interpretation.** On CORAL's own task the ranking is RNA-FM > DNABERT-2 > RiNALMo. **This reverses on
eCLIP (C09).**
**Limitations — four, and they are serious.**
1. **[C] The RNA-FM epoch is a validation spike**: 0.6170 is ≈4.4 sd above the mean of the other nine
   epochs (0.4642 ± 0.0349), with **both neighbours below that mean**, while training loss falls
   smoothly. **[V] `val.csv` is the test set**, so selection and reporting used the same split.
2. **[C] The shared protein tower is contaminated**: it comes from the released adapter, which had
   seen **70.5 %** of fold-256's validation pairs as positives, 70.1 % of its proteins, 55.5 % of its
   RNAs.
3. **[V] No run is seeded** — importing `multimolecule` resets torch's seed.
4. **[V] n = 1.** No replicate exists.
**[V]** Also: `dnabert2_frozen.py` and `rinalmo_hf.py` are not vendored, so C06 and C08 have **no
trainable code in this repository**; the RNA-FM artifacts are **byte-identical copies of the
colleague's run**.
**Evidence.** `B_train_*_metrics.csv` (21 rows each); `results/coral_rna_fm/.../arguments.txt`.
**Status.** Completed; **confounded.**

## C09 — Three frozen variants zero-shot on eCLIP
**Research question.** Does the fold-256 ranking transfer to eCLIP?
**Results [V, C].** Mean AUROC over 98 RBPs at L1001: frozen DNABERT-2 **0.4997** [0.4881, 0.5107],
frozen RNA-FM **0.4777** [0.4630, 0.4925], frozen RiNALMo-mega **0.4732** [0.4592, 0.4872].
Paired over the same 98 RBPs: **RNA-FM − DNABERT-2 = −0.0219 [−0.0372, −0.0066], p = 0.0002**;
**RiNALMo − DNABERT-2 = −0.0265 [−0.0403, −0.0126], p < 1e-4**. Per experiment, RiNALMo is
significantly worse in **93/140** and RNA-FM in **81/140**.
**Interpretation.** **The fold-256 ranking inverts.** The encoder that is best on CORAL's own task is
worst on eCLIP, and vice versa. **[I]** The most natural reading is that nothing in either ranking
reflects the eCLIP task, because no arm ranks eCLIP windows at all.
**Limitations.** Inherits all four confounds of C06–C08. The pretrained arm trained on a **different
fold**, so it is not an encoder-swap control.
**Status.** Completed.

## C10 — Eight-run unification over 1.17 M sites (P1)
**Research question.** Are the eight runs scored on the same sites, so that contrasts are paired?
**Results [V].** `unify/sites.parquet` (1,170,024 × 36), `predictions.parquet` (9,360,160 × 8),
`windows.parquet`, `metadata.json`. **[C] 1,170,006 of 1,170,024 sites (99.9985 %) are scored by all
eight runs**; 18 differ (14 negatives absent from `pretrained_dnabert2_l1001`, 2 windows, rounding).
**[C] Restricting to the intersection changes every mean AUROC by < 0.0001.**
**Limitations.** **[V] `metadata.json` records `checks_failed: 1`** and the combine job wrote its
outputs anyway — the integrity gate does not gate.
**Status.** Completed with one unenforced check.

## C11 — Attention–crosslink localisation
**Research question.** Do CORAL's cross-attention heads concentrate on the crosslinked nucleotide?
**Results [V].** Best of 12 heads: AUROC **0.517**; heads span 0.4921–0.5169. 5,880 per-RBP-per-head
rows with crosslink-enrichment metrics.
**Interpretation.** **Negative.** No head localises the site.
**Limitations.** **[V] Three different RBD head sets are documented** — `[1, 2]` in the code, `[0, 7]`
in the docstring, `"5, 10, 11"` in CORAL's README. Which the authors intended is unresolved. Run at
L201 only.
**Status.** Completed, negative.

## C12 — CORAL smoke tests
Two pipeline tests. **[V]** They confirm the plumbing, not any scientific result.
**Status.** Completed (pipeline only).

## C13 — Fold-leakage audit of the released checkpoint **[C — the auditor's own experiment]**
**Research question.** How much of each evaluation fold did the released checkpoint already see?
**Methods.** Match `(RNA_id, protein_id)` pairs between
`Models/Coral/data/datasets/redundant/1596/{train,val}.csv` and each componentwise fold's `val.csv`.
**Results [C].** Fold 2161: **1,726/2,098 (82.3 %)** of validation positives were training positives;
only 71/2,098 (3.4 %) of its negatives appear, and as negatives. Fold 256:
**1,869/1,872 (99.8 %)** of validation positives, 987/987 RNAs, 232/235 proteins. Fold 2161 also
2,041/2,098.
**Interpretation.** **Any number computed with the released checkpoint on a CORAL fold is
memorisation.** This invalidates C03's 0.9578 as evidence and must be stated wherever that figure
appears.
**Status.** Completed by the auditor; **newly computed, not previously known.**

---

# T2 — HydraRNA CORAL variant

## H01 — HydraRNA integration and state cache
**Motivation [D].** HydraRNA is a full-length RNA encoder (`max_positions` 10,242) and so is the only
available encoder that can take whole-gene context — the direct motivation for X03/X04.
**Design.** HydraRNA's conda environment pins `hydra-core<1.1` while the repository uses 1.3, so the
design is a **state cache**: encode once in `coral-hydra-rna`, train and score in `coral-rna-fm`.
**Results [V].** `RNAStateWriter`/`RNAStateStore` (`src/coral_pipeline/hydra_rna.py:146-311`) write a
**12.9 GB float16 memmap**, 4,664 RNAs, **6,307,956 tokens** (the doc's 6,298,628 counts nucleotides
only — a documented discrepancy).
**Limitations.** **[M] No environment lock file exists.** **[V] HydraRNA is not padding-invariant**
(perturbation 5.16 vs rms 0.911) — relevant because the context arms vary input length.
**Status.** Completed.

## H02 — HydraRNA CORAL training on fold 256
**Results [V].** 10/10 epochs, **1 h 48 min on one h100**, lr 1e-5, pairwise BCE on the pooled margin.
Best val MCC **0.5182 at epoch 3**, then overfits (MCC → 0.338, val loss 0.504 → 1.026).
**Worse than RNA-FM like-for-like: macro F1 0.752 vs 0.801.** Trainable parameters **40,271,618**
(frozen 84,176,852-parameter encoder + `Linear(1024→768)` + cross encoder + pooler + classifier).
**Interpretation.** The only model this repository trained end to end, and it is the weakest of the
four frozen variants on CORAL's own task.
**Limitations.** **[M] No AUROC was ever computed for any frozen variant on this fold** — only MCC,
F1 and accuracy, so the fold-level and eCLIP-level numbers cannot be compared on the same metric.
Three failures occurred and were fixed (torch 2.3 `safe_globals`; float16 NaN → bfloat16 fallback;
OOM at batch 64 → 32). **[C] The frozen backbone itself is roughly one quarter trained**: the
released checkpoint records `num_updates = 48688` of `max_update = 200000` with
`disable_validation: True` and `best = None`, so HydraRNA being the worst of the four encoders is
confounded with its backbone being the least trained and the only one with no held-out quality
signal. Recorded in no project document.
**Status.** Completed.

## H03 — HydraRNA GPU-memory probe
**[V]** `scripts/probe_coral_hydra_rna.py` is a **GPU-memory probe** (peak 12.6–12.9 GB), **not a
linear probe**. The name has already misled at least one reader. The real HydraRNA linear probe is
P03. **Renamed on 2026-12-16** to `scripts/measure_coral_hydra_rna_memory.py`.
**Status.** Completed (misnamed).

---

# T3 — Sequence-context experiments

## X01 — Window-length pilot, 8 RBPs
**Research question.** Does window length change the zero-shot ranking?
**Hypotheses tested [D].** (i) longer sequences reduce distribution shift and add context;
(ii) shorter sequences reduce motif dilution under mean pooling.
**Design.** Sites present at **all** lengths, 300 positives + 300 negatives per RBP (seed 0), 8 RBPs,
same `site_id`, same centre nucleotide, same label at every length. **4,800 sites.**
**Results [V].** Macro AUROC 0.5094 / 0.5185 / 0.4893 / 0.4808 / 0.4848 at L = 101/201/401/801/1001.
The project concluded both hypotheses were *"rejected"* and that longer windows **hurt**.
**Interpretation at the time.** Context does not help and may hurt.
**Interpretation now — the pilot is wrong.** **[C, V]** The full 98-RBP, 1.17 M-site run (C05) finds
the **opposite sign**: +0.0240 [0.0147, 0.0333], p < 1e-4, 65/98 improved. The pilot used 4,800 sites
and is underpowered. **Three independent audits reached this conclusion separately.**
**Limitations.** Underpowered; 8 RBPs; 600 sites each.
**Relationship.** **Superseded and contradicted by C05. `CORAL_failure.md` §10.3's "rejected" verdict
must not be quoted.**
**Evidence.** `CORAL_failure.md` §10.3.
**Status.** **Completed, superseded, contradicted.**

## X02 — RNA-FM context vs window, full benchmark
**Research question.** If the encoder sees 1,001 nt but the margin is read from the same 201-nt
slice, does discrimination improve?
**Hypothesis [I].** Yes — a wider receptive field should produce a better representation of the site.
**Design.** Three arms over the full benchmark. Control = `window_201`. Only the encoder's input
extent changes; the readout slice is identical.
**Dataset.** 1,170,020 sites, 140 files, 98 RBPs.
**Results [V].** `context − window` = **−0.00004** AUROC, fixed-RBP CI ± 0.0012, Wilcoxon **p = 0.55**.
**[V] And yet:** the arms correlate only **ρ = 0.68**, margins shift by **−0.25** on average, and
**13–15 % of windows flip predicted class**. The sign flips between cell lines (HepG2 +0.0042,
K562 −0.0034).
**Interpretation.** **A precise null, and a stronger statement than "no effect": context
substantially changes the representation and contributes nothing whatsoever to discrimination.**
**Limitations — documented by the project itself.** The arms **confound receptive field with position
in the input** (the readout sits at 401–601 in the context arm, 1–201 in the window arm) and **no
positional control exists**. GC of the 201-nt slice alone scores 0.618/0.556 — above every arm.
**Relationship.** The strongest evidence against the context hypothesis *inside CORAL's head*.
**Contrast with R01**, where the same question with a readout that can use context gives +0.0925.
**Evidence.** `B_rna_fm_context_*.csv` (8 files); `src/coral_pipeline/rna_fm_context.py`.
**Status.** Completed; precise null.

## X03 — HydraRNA full-gene context (experiment 1)
**Design.** Checkpoint epoch-3. Control `window_201`; arms `context_1001` and `full_context`
(whole gene). Genes 1,001–10,240 nt.
**Dataset.** **13,398 sites — 1.15 % of all sites**, 98 RBPs.
**Results [V].** Mean AUROC: window_201 **0.4742**, context_1001 **0.5009**, full_context **0.4822**.
Primary `full − window` = **+0.0079 [−0.0057, +0.0216]**, p = 0.27, τ = 0, I² = 0 — **and the sign
reverses to −0.002** when 33 small files are dropped.
**Interpretation.** Null, and not robust.
**Limitations.** 1.15 % of sites; gene-length-selected, so not comparable with the full benchmark;
inputs were built twice with **[M] no recorded reason**.
**Status.** Completed; null.

## X04 — HydraRNA increasing context 100k (experiment 2)
**Dataset.** **99,960 sites** (357 positives × 140 files — that is what "100k" means), genes > 10,240 nt.
**Results [V].** Ladder **0.4515 / 0.4492 / 0.4473 / 0.4480** (window_201 / 1,001 / 4,095 / 10,239).
Primary `10239 − window` = **−0.0036 [−0.0108, +0.0037]**, p = 0.63, 51/98 above.
Heterogeneity is real: **τ = 0.0339, I² = 0.79**; 53/140 files move > 0.05; cross-cell-line Spearman
**0.526** (p = 3.5e-4).
**The one real local effect [V].** In **CDS**, 1,001 nt gains **+0.0425 [+0.0219, +0.0630]**
(0.506 → 0.549) — and it is **destroyed at 10 kb** (−0.032 vs 4,095; **[C]** −0.041 vs 1,001). The
same pattern appears in 10–20 kb genes (−0.0235 [−0.0359, −0.0110], 79 RBPs; **[C]** reproduced
exactly from `strata.csv`).
**[C] Undocumented finding.** The 10-kb context shifts margins **down** (median per-file mean change
−0.212 for negatives, −0.167 for positives, 8–12 % sign flips). *"No effect" holds for ranking, not
for calibration.*
**Interpretation.** Context neither helps nor hurts on average; there is a genuine, modest,
**exon-specific** benefit at ~1 kb that is lost at 10 kb. **[I]** Consistent with a useful receptive
field of a few hundred to ~1,000 nt — which is also what R01 shows.
**Limitations.** Every condition sits at or below chance (0.447–0.502) and below the RNA-FM (−0.021)
and DNABERT-2 (−0.029) references on the same sites. **The context question is being asked inside a
model whose head does not rank.**
**Status.** Completed; null with an interesting interior.

## X05 — HydraRNA increasing context, all sites
**[V]** Inputs built; **only HepG2 SND1 scored**; 56.5 GPU-h projected against a 25-h budget.
**Status.** **Abandoned (budget).**

## X06 — Fair HydraRNA vs RNA-FM comparison
**[V]** Designed on 2026-12-12 15:07 with `/experimental-design`; never implemented.
**Why it matters.** The encoder comparison is otherwise confounded with epoch selection and
single-seed variance.
**Status.** **Designed, never implemented.**

---

# T7 — Failure-mode analysis and baselines

> **Scope note [V].** Two distinct bodies of work share the name "failure analysis":
> `CORAL_failure.md` (1,626 lines, a read-only diagnostic of the released checkpoint at 201 nt,
> 2026-12-10) and the productionised pipeline `src/failure_analysis/` (15.6 k lines + 3,096 lines of
> tests / 103 tests; 18,911 lines total), run as **P1 unify → P2 baseline → P3 similarity → P4 site
> features → P5 pairs**. 3,485 result files, 3,386 SLURM logs, 130 figures.

## F01 — P2: baseline metrics, heterogeneity, contrasts
**Research question [D, the user's words].** *"Systematic performance and failure-mode analysis of
CORAL across four variants … which factors are associated with the 0.45–0.60 AUROC spread."*
**Results [V].** All eight runs' metrics over 1,170,006 sites, 98 RBPs, 140 experiments, 15,278 genes,
**276,348 balanced match cells**. **Every run's RBP-level 95 % CI contains or lies below 0.5.**
61/98 RBPs below chance at 1001 nt. **τ 0.032–0.072, I² 0.958–0.988**, RMS signal 5–10× the noise
floor. Cross-cell-line Spearman **0.63–0.87** (p < 1e-5). Frozen DNABERT-2 **collapses to one class in
114 of 140 experiments**. 73–91 % of score variance is between experiments.
**Worst RBPs are CORAL's training hubs:** EWSR1 0.350, HNRNPU 0.366, TAF15 0.383, U2AF2 0.395; best
SF3B4 0.643.
**Interpretation.** The failure is **systematic, reproducible and RBP-specific** — not noise.
**Statistics [V].** Gene-level Poisson bootstrap (1,000 reps, seed 20261212, one shared gene-weight
matrix so contrasts are paired), percentile + t intervals, Wald p, BH-FDR, random effects.
**Status.** Completed.

## F02 — P3: similarity to CORAL's training data
**Hypothesis.** Performance tracks familiarity with CORAL's training set.
**Results [V].** Gene overlap touches only **2.7–3.8 %** of sites and is **exactly label-balanced
(familiarity label AUC = 0.500)**. Window-level familiarity touches **556 of 1.17 M** sites, is 4:1
positive-biased and **region-confounded** (within introns the effect flips sign). Exact
protein-sequence matches: 43/98 RBPs for the released checkpoint, 35/98 for fold 256; seen 0.4916 vs
unseen 0.4747. **CORAL's own 4-mer training-composition score anti-predicts our label (0.429).**
**Interpretation.** **Leakage is ruled out as the cause of the failure.** Training familiarity has a
small effect in the *wrong* direction for an explanation.
**Status.** Completed; negative.

## F03 — P4: negative-exclusion sensitivity
**Hypothesis.** The negatives are contaminated with real binding sites.
**Results [V].** Deleting **81 % of negatives (475,322 sites)** buys at most **+0.047** AUROC.
**Interpretation.** **Negative-set contamination is ruled out as the cause.**
**Limitations.** **[V]** The drop-rule experiment ids (`drop_negatives_beyond_1kb`/`2kb`) are named in
the **opposite** direction to the documentation; the numbers are right and the prose reading is
correct, but the CSV ids are a trap.
**Status.** Completed; negative.

## F04 — P4: per-site features and strata
**Results [V].** Site geometry dominates: **5′UTR 0.62–0.68 vs intron 0.46–0.49** — the largest
stratified effect in the project. Repeat fraction > 0.75 → 0.44. **`xl_in_window` has label AUC 0.951**
(an annotation artefact: high-crosslink strata collapse to 0.22–0.28). 176 strata rows.
**Interpretation.** **[I]** Whatever structure exists in the scores is explained by where the window
sits and what it is made of, not by which protein is being asked about.
**Limitations.** Biotype, composition and region length are collinear and were not separated.
**[V] 57 of 98 array tasks failed** with `KeyError: 'motif_site_max'` (`features.py:432`) — exactly
the 57 RBPs with no MEME motif; fixed with a NaN fill at `features.py:144` and rerun to 98/98.
**[M] `site_features/report.md` is promised by the code and absent.**
**Status.** Completed after a fixed failure.

## F05 — P5: within-cell pair analysis
**Design.** 3,845,390 within-cell pairs; within-cell concordance replaces the planned paired
`delta_score`, **because the sampler makes pairing unrecoverable, not merely unrecorded**.
**Results [V].** κ 0.16–0.49; **all-wrong 0.262 against 0.143 expected and all-right 0.234 against
0.116 (q = 1.9e-17)** — the models fail on the same *pairs*. `rna_native_only` excess **+0.002
(q = 0.98)** — **no subset in which RNA-native encoders beat DNABERT-2**. Grouped CV: encoder-only
0.513 → + RNA/site features 0.646 → + protein 0.649; deviance explained ≤ 0.049. **`dust_diff` is the
first split of every depth-3 tree.**
**Interpretation.** The encoders share a failure mode, and the single most useful predictor of which
pairs a model gets right is a **sequence-complexity artefact**.
**Limitations — one is severe. [V, D5] `cpg_oe` is absent from `pairs.model.continuous`.** A scratch
refit made it the largest term (OR 2.2 / 1.6 / 1.9) and showed it **absorbs most of the published
5′UTR and coverage effects**. **The scratch script is deleted.** The shipped coefficient table
(`D_failure_pairs_model_coefficients.csv`, 197 rows) therefore **over-attributes effect to region and
coverage, and must not be interpreted until refitted.**
**[I] Careful:** the all-wrong/all-right concordance is a **pair-level** claim. At RBP level the
between-run rank agreement is weak across model families (**[C]** frozen DNABERT-2 vs pretrained L101
Spearman 0.007; vs L201 **−0.159**), while L801 ↔ L1001 correlate 0.976. **"All models fail on the same
RBPs" is not supported.**
**Status.** Completed; **model mis-specified.**

## F06 — P6 / stage 9: secondary structure
**[V]** Awaiting approval since 2026-12-13; ViennaRNA never installed.
**Status.** **Planned, never started.**

## F07 — Stage 11
**[M] Undefined anywhere.** Named in the staged plan and never specified.
**Status.** **Unresolved.**

## F08 — Supervised sequence baselines
**Research question.** Is the task learnable at all from sequence?
**Hypothesis [I].** Yes — otherwise CORAL's 0.47 would be unremarkable.
**Design [D].** Supervised models on the same 98 RBPs and the same windows.
**Results [D].** GC **0.5900**; mononucleotide **0.6479**; 4-mer **0.6803**; 3-mer **0.6820**;
**positional one-hot 0.7089, beating CORAL in 98/98 RBPs**; centre nucleotide alone **0.5001**;
best single RBP (one-hot) HNRNPM 0.866.
**Interpretation.** **The project's positive control.** It is what makes CORAL's 0.47–0.50 a failure
rather than an impossible task. The 0.5001 centre-nucleotide control confirms the matching worked.
**Limitations — and this is the project's worst reproducibility gap. [V] No artifact survives.**
`CORAL_failure.md:1618-1620` attributes them to job `rrb-coral-diag2`; `sacct` confirms the job ran
(24767153, 2026-12-10T00:23:35, 9 min 20 s) but **no log exists for it or for any of the ten 12-10
diagnostics**, no output directory exists, no per-RBP table was written, the fitting code is not in
the repository, and §8.7 records figures as *"Not produced."*
**[I] Furthermore, F09/F10 cast doubt on what it establishes:** if composition alone reaches
0.669–0.714, a positional one-hot model at 0.7089 may be measuring composition, not binding.
**Recoverable?** **Yes, cheaply** — site tables, labels and splits are all on disk.
**Status.** **Completed; all artifacts lost. Recompute before publication.**

## F09 — Composition-balanced re-evaluation
**Research question [D].** Is the *below-chance* component of the failure a composition artefact?
**Hypothesis [D].** Yes for the inversion; the residual chance-level ranking is a genuine absence of
binding signal.
**Motivation [D].** Proposed at 14:24 as the cheap first test for failure mode F2 (below-chance
ranking), as distinct from F1 (chance-level ranking).
**Design [D], recorded in unusual detail.** Per experiment and window length, a propensity model =
logistic regression (C = 1) of the label on cubic B-spline bases (5 uniform knots on
quantile-transformed covariates) plus region dummies. Primary AUROC = 20 quantile strata of the
propensity, each positive ranked only against negatives of its own stratum, positive-weighted
(covariate-adjusted AUC, Janes & Pepe). Check: negatives weighted by e/(1−e), e clipped to
[0.01, 0.99]. **Covariate sets:** primary = GC, repeat share, DUST, entropy, log region length;
extended = primary + 15 dinucleotide frequencies, longest homopolymer, homopolymer share, CpG o/e,
3-mer entropy, log1p splice distance. Settings chosen **before** the run, not tuned on the result.
**Results [D].** RBP-mean AUROC moves from **0.472–0.500 → 0.494–0.520** (extended; 0.482–0.511 with
5 covariates). RBPs inverted in all eight runs: **17 → 12 → 2** (extended: DDX3X, U2AF2). Largest
gains RiNALMo **+0.038 [0.026, 0.050]** and RNA-FM **+0.028 [0.014, 0.042]**. Best arm after balancing
frozen DNABERT-2 **0.520 [0.516, 0.525]**. Between-RBP pattern is largely composition: cross-cell-line
Spearman falls from 0.63–0.87 to **0.12–0.66**; SF3B4 0.585 → 0.521, PTBP1 0.573 → 0.524.
**Positive controls [D]:** GC as a score 0.564–0.584 → 0.498–0.503; repeat share 0.379–0.411 → 0.504–0.506.
Median |SMD| falls from up to 0.45 to ≤ 0.045. Raw AUROCs reproduce P2's to 1.4e-7.
**Interpretation.** **The inversion is composition. The residual is chance.** This is the most
consequential single analysis in the project.
**Limitations [D, the project's own].** Composition can be part of real binding preference (U/AU-rich
motifs), so the extended balancing may remove genuine signal — **the balanced AUROC is a
conservative, composition-free estimate; it cannot create the inversion, which runs the other way.**
Exploratory, no correction across 8 runs × 2 sets × 2 methods (effects agree across all of them).
Coverage, expression and mappability were not balanced.
**[V] No artifact survives** — `/tmp/.../balanced_eval/` and all six result files are gone.
**Recoverable?** **Yes — the inputs are all on disk** (`site_features/rbps/*.parquet`,
`unify/sites.parquet`, `unify/predictions.parquet`) and the method above is complete.
**Status.** **Completed; all artifacts lost. This is the highest-value recomputation available.**

## F10 — Out-of-sample composition model
**Research question [D, emergent].** How much of the benchmark can composition alone explain?
**Design [D].** 5-fold `GroupKFold` by gene within each experiment's test sites, 201 nt.
**Results [D].** Mean AUROC **0.669** (5 covariates) and **0.714** (extended) over 98 RBPs; on MuSIC's
63 HepG2 experiments **0.695** and **0.736** against **MuSIC's own 0.681**. MuSIC's per-RBP AUROC
tracks composition separability (**Spearman 0.77, p = 1e-13**); the extended model is higher in **62 of
63** RBPs.
**Interpretation [D, the project's own words].** *"So the 'task is learnable' evidence (MuSIC, k-mer
baselines) does not yet show binding signal beyond composition."*
**[I]** This is the finding that should shape the paper. It does not say the models are bad; it says
the benchmark may be measuring composition.
**Limitations.** Same as F09, plus: it was never extended to the supervised baselines because
**their per-site scores were never saved**.
**[V] No artifact survives.**
**Status.** **Completed; all artifacts lost.**

## F11 — 8-RBP protein-swap matrix
**Research question.** Does the protein channel contribute specificity?
**Design.** Score 8 RBPs' windows against all 8 proteins; compare diagonal with off-diagonal.
**Results [V].** Diagonal (**correct** protein) **0.519** vs off-diagonal (**wrong** protein)
**0.529**; the correct protein is best in **1 of 8**. **[V]** Scoring every RBP against LIN28B beats
every protein's own score.
**Interpretation.** **Negative, and in the wrong direction.** The protein adds no specificity.
**Limitations.** 8 RBPs. It confirms the absence of specificity; it does not explain it.
**Status.** Completed; negative.

## F12 — Protein prior / per-protein offset
**Results [V].** CORAL's training labels are far more predictable from **protein identity**
(LOO AUC 0.615; RBD family 0.595; max protein degree 1,759) than from **RNA** (LOO 0.362). An exact
training-protein match raises the predicted-positive fraction by **+0.19 to +0.33** (ρ +0.69 to +0.73
with training positive share) while **ΔAUROC is −0.035 to +0.027**; for frozen DNABERT-2 the AUROC
effect is significantly **negative** (−0.037 [−0.061, −0.014]). η²(RBP on logits) **0.413** vs
η²(gene) 0.065, ρ(logit, GC) 0.019.
**[I] And architecturally decisive:** the protein state is **broadcast constant within an RBP**, so it
*cannot* change within-RBP AUROC by construction. The per-protein prior is a pure offset.
**[C] Protein length vs per-RBP AUROC is null** (all |ρ| ≤ 0.19, n = 98) — computed nowhere in the
project.
**Status.** Completed.

## F13 — RBP all-vs-all homology vs score
**[V] Artifacts gone, and the project says so itself** (2026-12-15 16:21: the outputs *"were scratch
only and are gone"*). Protein-family cohesion tests and top/bottom cohesion survive as prose only.
**Status.** **Completed; artifacts lost.**

## F14 — eCLIP-trained CORAL head
**Research question.** Does CORAL's architecture fail because of its *training task*, or because of
its *architecture*?
**Hypothesis [D].** Pair-level training teaches protein priors rather than site discrimination.
**Design [D], fully specified.** The same head (frozen RNA-FM, the same cached protein states, the
same architecture and loss) trained on the rbpkit eCLIP **train** split and tested on held-out test
windows. **Only the training data changes.** L201 windows (same length as the k-mer baselines, MuSIC,
and the X02 window reference). **Gene hold-out across all RBPs**, because splits were drawn per RBP
and ~80 % of one RBP's test genes are another's training genes. Controls **in the same job**: protein
labels shuffled across RBPs, and k-mer baselines on the same split.
**Pre-registered interpretation [D].** Near the k-mer baselines (0.65–0.70) → the zero-shot failure
comes from pair training. Near 0.5 → the head or its readout is the limit, and a probe comes next.
**Why it matters.** **This is the only designed experiment that tests task mismatch by intervention.**
Everything the project says about task mismatch otherwise rests on correlations.
**Why it was not run [D].** Superseded the same afternoon by F09, which argued that the baselines it
would be compared against are themselves composition.
**Relationship.** Its branch condition ("if the head fails, probe the embeddings next") was executed
anyway, as T4.
**Status.** **Designed in full, never run. The single most important gap in the project.**

## F15 — CORAL benchmark reproduction (E1)
**Research question.** Does this inference stack reproduce CORAL's published 0.945 / 0.939 / 0.72?
**Why it matters.** **It is the positive control for the entire negative result.** Without it, "CORAL
scores 0.48 on eCLIP" cannot be separated from "our CORAL scores 0.48 on everything".
**Why it was not run [V].** CORAL's benchmark archive is **not on disk**, and the only high number
available (C03's 0.9578) is **82.3 % memorisation** (C13).
**Mitigating evidence.** C01 (3 sample pairs, cognate 0.965) and C02 (bit-identical reproduction of a
colleague's independent implementation) together make an implementation error unlikely.
**Status.** **Blocked. No evidence anywhere in this project shows the implementation used here
reaching CORAL's published numbers.**

---

# T4 — Frozen-embedding linear probing

## P01 — Step 1: the site table
**Research question [D, the user's words].** *"Implement a standalone linear probing experiment using
scikit-learn, independently of [a collaborator's] rbpkit probing pipeline."*
**Design.** 15 HepG2 RBPs drawn without replacement (seed 42) from the 63 eligible; the project's own
201-nt windows, labels and gene-level splits; a self-contained folder that does not touch existing
pipelines.
**Results [V].** First build (21:42): **1,293,041 windows** of 15 RBPs, content hash `99604c80…6845`.
Every run-stopping check passed (run settings, 45 source hashes, row checks, gene overlaps 0 in
15/15) — **but 17 val/test splits were flagged** against the matching limit, so the work stopped
before step 2. Removed: 13/0/4 non-ACGT; 381 val + 469 test cross-split duplicates, **848 of 854 of
them positives**.
**Interpretation at the time [D].** *"The same crosslink site lies in two overlapping genes in
different splits, while negatives are drawn per gene and almost never coincide. So these removals are
real leakage, and they leave each site's matched negative without its positive."*
**Second build [D, user instruction].** *"Undo the removal of cross-split duplicate sequences and
restore the original matching. Keep the exclusion of non-ACGT windows."* Content hash
`fe5588bf…38ab`.
**Interpretation.** The decision keeps the 1:1 matching intact at the cost of 2.20 % near-duplicate
windows — a trade-off **later measured directly in P04 and shown to be the right call** (effect
≤ 0.0013).
**Limitations.** The config claims a balance violation *"stops the pipeline"*; it only warns.
Train/val windows come from collaborator B's tree (hashes checked, durability not guaranteed).
**Status.** Completed (built twice, deliberately).

## P02 — The 15-RBP pilot
**Results [V].** Reported **before** the other 48 RBPs were run. The 15: CDC40, CSTF2, DKC1, HNRNPK,
LIN28B, NCBP2, PTBP1, QKI, SF3A3, SF3B4, SFPQ, SMNDC1, SUB1, TAF15, U2AF1.
**Interpretation.** Because it was reported first, the extension is an **honest replication** rather
than a re-analysis — a genuine methodological strength.
**Status.** Completed.

## P03 — Extension to 63 RBPs
**Research question [D].** Do frozen final-layer embeddings linearly encode whether a nucleotide is an
eCLIP crosslink site?
**Design.** 4 encoders × {target, mean} + positional one-hot (804-d) + 4-mer frequency (256-d) =
**10 feature sets × 63 RBPs = 630 probes**. `LogisticRegression(l2, lbfgs)` on train-fitted z-scores;
C from 10⁻⁵…10² (extendable to 10⁻⁸/10⁵) chosen on **validation AUROC** (ties → smaller C); test
scored **once**; no refit on train+val; no CV, no repeats, no seeds. **AUROC only.**
**Dataset.** 5,190,065 windows (train 4,161,069 / val 513,626 / test 515,370), **exactly 50/50 classes
in every RBP × split**, 119 windows dropped.
**Results [V].** All 630 converged; 0 refits; 0 missing.

| Feature set | Mean test AUROC | 95 % t-interval |
|---|---|---|
| RNA-FM target | **0.7902** | [0.778, 0.802] |
| RiNALMo-mega target | 0.7864 | |
| HydraRNA target | 0.7825 | |
| HydraRNA mean | 0.7589 | |
| **positional one-hot** | **0.7551** | |
| RNA-FM mean | 0.7547 | |
| RiNALMo-mega mean | 0.7540 | |
| DNABERT-2 target | 0.7422 | |
| DNABERT-2 mean | 0.7408 | |
| **4-mer frequency** | **0.7217** | |

**Three contrasts [V].** (1) `target − one-hot` = **+0.0351 / +0.0314 / +0.0275** in **62/62/57 of 63**
RBPs, Holm p ≤ 2e-12. (2) `mean − one-hot` = **−0.001 to +0.004, Holm p = 1.000 for all three** —
**the signal is strictly local.** (3) **DNABERT-2 is below one-hot** (−0.0129 target, −0.0142 mean) and
0.040–0.048 below every RNA encoder, in **0/63** RBPs. All eight embeddings beat 4-mer (+0.019…+0.068).
**Replication [V].** 15 → 48: **29/32 contrasts keep their sign**; nothing reverses; two
DNABERT-2-vs-one-hot contrasts *gain* significance.
**[C] Variance decomposition:** RBP **82.35 %**, feature set **12.93 %**, residual 4.73 % (reproduces
`PROBING.md`).
**Interpretation.** **Yes — but barely, and only locally.** Pretrained RNA embeddings carry real
information about crosslink sites beyond position-aware one-hot encoding; the margin is +0.035 and it
vanishes under mean pooling.
**Limitations.** (a) **[C] No untrained/randomly-initialised encoder control** — the strongest missing
control in the project; nothing separates "pretraining helps" from "any nonlinear 640-d featurisation
beats one-hot". (b) The GC confound (P05) is untested on the saved predictions. (c) **[C] DNABERT-2's
BPE target token spans a mean of 5.74 nt (median 6, max 32)** against exactly 1 nt for the RNA models
— an uncontrolled tokenisation confound for the study's cleanest negative result, **with the data to
test it on disk and never analysed**. (d) one-hot is window-aligned while `target` is site-aligned
(~0.4 % of windows shifted), slightly favouring embeddings. (e) **[C] The final layer is not the best
layer** (R01: layers 16–17 beat layer 33 by ~0.006–0.056) and no other layer was tested.
**Cost [V].** ≈12.4 GPU-h (rtx4090) + 7.37 CPU-h (5,056 logistic fits, median 34 s/probe). Nothing
failed, nothing preempted.
**Status.** Completed.

## P04 — Probe leakage control
**Design.** Remove test windows with a train window of the same RBP, chromosome and strand centred
< 201 nt away; recompute AUROC.
**Results [V].** **11,355 of 515,370 removed (2.20 %)**, 0.67–4.87 % per RBP, 44.6 % positives. Mean
AUROC change **−0.0002 to −0.0013** — at most **1/20** of the headline effect. Removal counts reproduce
step 1's independent count for **63/63** RBPs. one-hot is the only feature set whose interval includes 0.
**Interpretation.** **Within-RBP, within-cell-line near-duplicate leakage is measured and
negligible.** This is a properly executed control.
**Limitations.** **[V] Unaddressed: ~29.1 % of test genes have a train homologue** — acknowledged, not
fixed. **[C] Also unaddressed: 64.2 % cross-cell-line training-gene overlap** (irrelevant here, since
probes are per-RBP and HepG2-only, but relevant to MuSIC).
**Status.** Completed.

## P05 — Motif predictability (H1 / H2)
**Research questions [D, the user's words].** *(1)* are recurring motifs responsible for the good
performance of one-hot and 4-mer; do RBPs with strong recurring motifs score higher? *(2)* does motif
diversity influence difficulty; are RBPs with one or a few dominant motifs easier?
**Motivation [D] and a scope change.** A large brief on 2026-12-14 17:15 (k = 4/5/6, logos, motif
families, RBNS comparison, figures A–F) was **deliberately dropped** at 19:12 in favour of *"a much
simpler exploratory analysis using our existing data and results"*.
**Design.** A notebook reading only existing tables. Strength = top 4-mer log2 enrichment and the mean
of the top 5, raw and RBP-specific. Concentration = share of the positives' excess 4-mer frequency
carried by the top 1 and top 5, plus effective number exp(entropy). *Not* used: counting significant
4-mers, because **86–144 of 256** are significant per RBP.
**Results [V, C].** **H1 supported:** ρ 0.62 / 0.73 / 0.71; partial (controlling GC) 0.52 / 0.68 / 0.65.
**H2 not supported:** top-1-share ρ **−0.56 / −0.34** — the wrong sign. **The confound:** raw motif
strength vs GC shift **ρ = 0.894**; one-hot's correlation drops 0.70 → 0.38 once GC is controlled.
GGGG is enriched in 61 of 63 RBPs; UAUA is depleted in all 63; **RBFOX2's canonical GCAUG ranks below
the shared GC-rich 4-mers.**
**Interpretation.** Motif strength correlates with predictability but is **nearly collinear with the
GC shift**; motif *diversity* does not explain difficulty.
**Limitations [D, the project's own].** Circularity (motifs and AUROC come from the same assay and the
same labels); chance coverage (a 4-mer occurs in ~54 % of random 201-nt windows); 25 uncorrected
correlations on 63 RBPs; n = 63 gives 80 % power only for |ρ| ≳ 0.35; the 10 AUROCs are correlated
(median ρ 0.95). Counterexamples both ways: **HNRNPC reaches 0.833 with no GC shift; QKI ranks 54 of
63 despite a clear ACUAA motif.**
**[V] The notebook has zero saved outputs** (20/20 cells `execution_count: None`) — its conclusions
existed only as markdown. **[C] The auditor recomputed all of them and they are exact.**
**Status.** Completed; **no saved outputs (reproduced by the auditor).**

## P06 — GC-matched re-evaluation of the saved probes
**[V]** Proposed in `linear_probing/motifs/report.md` (*"every probe can use this"*), never done.
**Why it matters.** **The 630 probe predictions are saved.** This is the cheapest remaining
high-value analysis in the project and would say directly how much of the +0.035 embedding advantage
survives composition matching.
**Status.** **Proposed, never run.**

## P07 — Untrained-encoder control
**[C] Never proposed by anyone.** A probe on randomly initialised encoders of the same architecture.
**Why it matters.** It is the only way to separate "pretraining provides useful RNA representations"
from "a 640-dimensional nonlinear featurisation of a 201-nt window beats one-hot".
**Status.** **Never proposed. The strongest missing control in the project.**

---

# T5 — MuSIC

## M01 — MuSIC sanity check
**[V]** Completed, PASS.

## M02 — MuSIC joint-63 training series
**Research question.** How well can a model trained *directly on this data* do?
**Design.** RiNALMo-giga + RNAfold structure + ProtT5, 13.5 M parameters, seed 0, trained jointly over
all 63 HepG2 RBPs on this project's 201-nt windows, inheriting the gene-grouped split. CLIP `test` →
`heldout.fa`, scored **once**.
**Results [V].** `joint63` val 0.6462 → `joint63_finetune` gpool **test 0.6809** → `joint63_gpool`
val 0.7048 → `joint63_centre` **test 0.7631** (515,398 windows, 63/63 RBPs) → `joint63_centre_20k`
val **0.7707**. Upstream recipe reproduced at mean 0.6615 with **one RBP below 0.5**.
MuSIC − CORAL deltas +0.1878…+0.2267; **Spearman −0.017…−0.089 — no rank agreement whatsoever.**
**Interpretation.** Training on the task works. **[I]** The complete absence of rank agreement with
CORAL says the two are not solving a harder and an easier version of one problem; they are solving
different problems.
**Limitations.** One cell line; one seed; **[V] `joint63_oom_24808270` failed (OOM-killed, no rerun
found)**; MuSIC is not in this repository and its upstream commit is unrecorded.
**[D] The result is undercut by F10:** composition alone reaches 0.736 on these same 63 RBPs against
MuSIC's 0.681, and MuSIC's per-RBP AUROC tracks composition separability at Spearman 0.77.
**Status.** Completed (one OOM failure).

## M03 — MuSIC permuted-protein identity control
**Research question.** Does MuSIC use the protein information?
**Design.** MuSIC's own `shuffled()` control: permute protein embeddings between RBPs, change nothing
else, rescore.
**Results [V].** Centre readout: real **0.76307** vs permuted **0.76358** — **Δ = −0.0005**, the
control is **better for 31 of 63 RBPs**, and medians are identical to four decimals. gpool readout:
real **0.6809** vs permuted **0.6645** (Δ = +0.0165).
**Interpretation.** **The decisive negative control of the project. The best model is effectively
protein-blind.** The apparent protein benefit in the weaker readout is capacity, not specificity.
Combined with F11 and F12, **no experiment in this project shows a measurable ranking benefit from
protein information.**
**Limitations.** One architecture, one dataset, one cell line. There is **no protein-present-versus-
absent architecture ablation** — only permutation.
**Status.** Completed; decisive negative.

## M04 — `joint63_centre_20k` on test
**[V]** Best validation AUROC in the project (0.7707); finished 2026-12-15 16:30; **never scored on
the held-out test split.**
**Status.** **Not executed.**

## M05 — MuSIC split-leakage bug
**[V]** A real per-cell-line split-leakage bug: AGGF1 had 831/910/130 shared genes and **42 of 63
HepG2 RBPs were affected**. Found, fixed; `--cell-line HepG2` is now the default.
**Interpretation.** Evidence that the cross-cell-line leakage channel is not hypothetical — it
actually bit.
**Status.** Found and fixed.

---

# T6 — The collaborator's rbpkit probe suite

> **[V] Discovered by this audit.** Absent from the project's documentation and from the prior
> handover's consolidated table. It is on **its own dataset builds**, so its absolute numbers are not
> comparable with this benchmark's; its internal contrasts are.

## R01 — rbpkit probe suite
**Scope [V].** 212,887 metric rows; **137 RBPs**; 4 studies; 6 dataset builds; 5 encoders (**ErnieRNA**,
RiNALMo **micro/base/giga**, and a **`confounders`** feature-only model); 3 probe families
(**logistic, MLP, XGBoost**); 11 context settings; **masked and unmasked** site variants; all 33
RiNALMo-giga layers; 10 metrics **including ECE, adaptive ECE and NLL** — calibration measures that
appear nowhere else in the project.
**Headline test AUROCs [C].** `allRegions150k`: RiNALMo-micro 0.7743, RiNALMo-base 0.7544 (max
0.9045), ErnieRNA 0.6248. `rbpkit_probes`: RiNALMo-micro 0.7440, RiNALMo-giga 0.7185, ErnieRNA 0.6802.
Probe family barely matters (logistic 0.7172, MLP 0.7263, XGBoost 0.7133).
**[C] Context — the project's only clean positive context result** (paired, 45 RBPs, RiNALMo-giga,
logistic, layer chosen on validation):

| Context | Mean test AUROC |
|---|---|
| ±5 nt | 0.6694 |
| ±10 nt | 0.7136 |
| ±50 nt | 0.7485 |
| ±500 nt | 0.7623 |
| whole | 0.7619 |

`all − 5` = **+0.0925 [+0.0817, +0.1032]**, better in **45/45**, Wilcoxon p = 5.7e-14; monotone and
significant at every step to 500 nt, flat beyond (`all − 500` = −0.0004, p = 0.21). **Robust to three
layer-selection rules.**
**[C] Layer profile.** Monotone rise from layer 0 (0.674) to layers 16–17 (0.730), flat thereafter.
**Interpretation.** **Context does help — when the readout can use it.** Together with X02 (a precise
null for the same question inside CORAL's head) this reconciles the project's apparently
contradictory context results, and it is the strongest evidence that the final layer is the wrong
layer to probe.
**Limitations.** A different person's dataset builds, no versioning, not surveyed by the project.
**Status.** Completed (collaborator).

## R05 — Sequence-only confounder control **[V, the strongest independent check in the project]**

**Research question.** Does a frozen RNA language model carry signal beyond hand-made local sequence
features?
**Design [V].** `rbpkit/datasets/{eCLIP/TIA1, iCLIP/TIAL1}/probes/{logistic,mlp}/confounders/` run the
*same probe pipeline* on hand-made feature sets instead of LM embeddings — a direct, like-for-like
substitution.
**Results [V/C], test AUROC:**

| Feature set | eCLIP TIA1 logistic | eCLIP TIA1 MLP | iCLIP TIAL1 logistic | iCLIP TIAL1 MLP |
|---|---|---|---|---|
| `onehot50nt` | 0.7618 | 0.7716 | 0.7700 | 0.7771 |
| `kmer1-4_10nt` | 0.6680 | 0.6823 | 0.6844 | 0.6895 |
| `kmer1-4_50nt` | 0.6661 | 0.6825 | 0.6584 | 0.6740 |
| `kmer1-4_512nt` | 0.6535 | 0.6734 | 0.6583 | 0.6909 |
| **`ctx_region_genelength_relpos_genedist`** | **0.5515** | 0.5601 | **0.5380** | 0.5431 |
| `onehot50nt + kmer1-4_10nt` | 0.7662 | 0.7747 | 0.7754 | 0.7820 |
| `onehot50nt + kmer1-4_50nt` | 0.7748 | 0.7801 | 0.7826 | 0.7887 |
| **`onehot50nt + kmer1-4_512nt`** | **0.7813** | **0.7877** | **0.7929** | **0.8069** |

Against the best **LM-embedding** probe for the *same* RBP and split **[C]**:

| RBP | Best frozen LM embedding | Best sequence-only control | Verdict |
|---|---|---|---|
| eCLIP **TIA1** | 0.7817 (RiNALMo-giga, MLP, layer 16, `context_all`) | **0.7877** | **the control wins** |
| iCLIP **TIAL1** | 0.8073 (RiNALMo-giga, MLP, layer 32, `context_all`) | **0.8069** | indistinguishable |

**Interpretation [I].** On this task and dataset, the frozen 1280-dimensional RNA-LM representation
carries **essentially no signal beyond local nucleotide identity (±25 nt one-hot) plus k-mer
composition**. And the driver is specifically *local sequence composition*, not annotation: the
positional/annotation confounders alone sit near chance at **0.54**.
**Why this matters more than its size suggests.** It is an **independent replication — different
person, different dataset build, different probe family — of P03's central contrast** (frozen
embeddings beat positional one-hot by only +0.035). Here the same comparison, strengthened by adding
k-mer features to one-hot, **erases the advantage entirely**. It is also the one place in the project
where the one-hot baseline was *combined* with k-mers rather than compared against them separately.
**Limitations.** **Only two RBPs**, and the control was never run across the 32-RBP headline panel.
A different dataset build, so the absolute numbers are not this benchmark's. **n = 2 bounds how far
it generalises — but it does not weaken it as a replication of the direction.**
**Relationship.** Directly strengthens P03's limitation (a) and P06/P07's urgency.
**Evidence.** The probe-suite working note §8, and the consolidated sweep CSV (not tracked).
**Status.** Completed (collaborator); **under-recognised.**

## R02 — `allRegions150k` legacy probe sweep
**[V]** 2,040 rows, 17 RBPs, **AUROC up to 0.9239 at ±15 nt**, with ECE and NLL. The prior handover
claims this sweep does not exist. 166 granular experiment ids.
**Status.** Completed; superseded.

## R03 — Validation-selected prediction thresholds
**[V]** The only place in the project where a decision threshold is chosen on validation rather than
fixed at 0.5. Includes AAV and MALAT1 construct scoring.
**Status.** Completed.

## R04 — TCGA LUAD stage association
**[V]** `Coral_LUAD_analysis_table`: IGF2BP1 ρ = −0.274, q = 0.031. **The only disease-biology
analysis anywhere in the project.** An orphan — connected to no research question in any document.
**Status.** Completed (orphan).

---

# Analyses

## A01 — Performance-heterogeneity analysis (T1–T11)
**Research question [D].** *"Did you look why certain RBPs perform better than others"* —
between-RBP heterogeneity as a phenomenon in its own right.
**Design.** 13 scripts (2,115 lines) producing tables T1–T11 (plus T4b, T8b, T8c), 6 derived data
tables and 8 figures.
**Results [V].** Reproduced exactly by this audit. Key tables: T1 (three questions), T3 (association
summary), T5 (cell-line paired differences — frozen DNABERT-2 HepG2 − K562 = −0.0153, p = 0.0041;
frozen RiNALMo −0.0178, p = 0.0077, both reproduced exactly).
**[V] Limitations — the analysis is incomplete and nobody noticed.** `README.md` directs the reader to
`REPORT.md` and `tables/MASTER_TABLE_hypotheses.csv`; **neither exists**, nor does
`tables/T12_partial_correlations.csv`. `logs/09_master.log` is **0 bytes** while every other log has
content, and `code/09_master_table.py` writes exactly those files (`:224`, `:384`).
**Conclusion [C]: script 09 — the synthesis and ranking step — failed or was interrupted. Steps 1–8
completed. The figures and 05b ran afterwards, so the failure went unnoticed.**
**Status.** **Partially completed.**

## A02 — Independent recomputation of the benchmark **[C — the auditor's own]**
**Research question.** Do the project's headline numbers reproduce from the raw saved predictions?
**Methods.** Mann–Whitney AUROC with average ranks and average precision, computed directly from
`unify/predictions.parquet` + `unify/sites.parquet`; gene-level and RBP-level resampling for
intervals. Scripts preserved at `research_audit/_notes/data/recompute*.py`.
**Results [C].** All eight runs' mean AUROC reproduce to **four decimal places**
(0.4722 / 0.4819 / 0.4793 / 0.4873 / 0.4962 / 0.4997 / 0.4777 / 0.4732). The aggregation convention
was established (AUROC per RBP × cell line → mean over cell lines → mean over 98 RBPs) and the
alternative (mean over 140 experiments) shown to differ by ≤ 0.004. Comparability confirmed
(1,170,006 of 1,170,024 sites common; intersection changes every mean by < 0.0001).
**New findings not in any project document.** Six of eight runs significantly below chance; the
AUROC/AUPRC dissociation for the DNABERT-2 arms; the identities of the 17 always-inverted RBPs and
the one always-above (SUB1); the weak between-run RBP-level rank agreement that limits the
"same RBPs" claim; and the 64.2 % cross-cell-line training-gene overlap.
**Status.** **Completed by the auditor.**

---

# Completeness audit

**[C]** Reconciliation of this catalogue against everything discovered:

| Source of experiments | Count | Covered here |
|---|---|---|
| `G3_experiment_index.csv` granular ids | 1,577 in 33 groups | all 33 groups mapped to an entry above |
| `RESULTS_MASTER.csv` rows | 827 in 8 threads | yes |
| `PER_RBP_RESULTS.csv` rows | 15,514, 6 threads, 98/63/61 RBPs | yes |
| `sacct` job families, the author's account | 2,688 jobs | every family above ≥ 10 jobs is attributed |
| Figures on disk | 247 | inventoried in `_notes/data/FIGURE_INVENTORY.txt` |
| `docs/HANDOFF.md` entries | 282 | digested in `_notes/G1_handoff_digest.md` |

**Experiments by status.**

| Status | Count | IDs |
|---|---|---|
| Completed | 34 | D01–D03, D05–D08, C01, C02, C04–C13, H01–H03, X02–X04, F01–F05, F12, P01–P05, M01–M03, M05, R01–R04, A02 |
| Completed, **all artifacts lost** | 4 | F08, F09, F10, F13 |
| Completed then deleted | 1 | D04 |
| Completed but invalid as evidence | 1 | C03 |
| **Partially completed** | 1 | A01 |
| Superseded / contradicted | 1 | X01 |
| Abandoned | 1 | X05 |
| Failed (within a completed family) | 2 | F04 (57 tasks, fixed), M02 (one OOM) |
| **Designed, never executed** | 5 | F06, F14, P06, X06, M04 |
| **Blocked** | 1 | F15 |
| **Undefined** | 1 | F07 |
| **Never proposed (auditor's addition)** | 1 | P07 |
