# MISSING_INFORMATION.md

**Unresolved discrepancies, inaccessible results, incomplete experiments and missing methodological
information in the `rna-rbp-benchmark` project.**

Audit date: 2026-12-15. Compiled by the lead auditor from eleven independent read-only
investigations plus the auditor's own recomputation. Every item states what is missing, how it was
established to be missing, what depends on it, and whether it can be recovered.

> ## ⚠ The repository changed while this audit ran
>
> **VERIFIED.** A concurrent session committed three times between 20:16 and 20:50 CET on
> 2026-12-15, during this audit: `60cffcf` "Snapshot all in-progress work before the public-release
> cleanup", `2d641b5` "Move the linear probing sub-project into the package layout", and `83fb53e`
> "Keep weights and a colleague's code out of the repository; fix the declared dependencies".
>
> **Consequences for reading this audit.**
> 1. **Two findings reported below as "untracked" were resolved mid-audit.** `src/failure_analysis/`
>    (17 files) and `src/coral_pipeline/` (15 files) are now tracked. The provenance problem is *not*
>    resolved: the job logs still record `commit=98a52ad`, which did not contain that code, so the
>    commit hash in the logs still does not identify what ran.
> 2. **`linear_probing/` no longer exists as a directory.** Every `linear_probing/...` path in this
>    audit's notes refers to the pre-20:29 layout. The mapping is:
>
>    | Audit note path | Path after `2d641b5` |
>    |---|---|
>    | `linear_probing/*.py` | `src/probing/` |
>    | `linear_probing/*.yaml` | `conf/probing/` |
>    | `linear_probing/scripts/` | `scripts/probing/` |
>    | `linear_probing/slurm/` | `scripts/slurm/probing/` |
>    | `linear_probing/tests/` | `tests/probing/` |
>    | `linear_probing/PROBING.md` | `docs/PROBING.md` |
>    | `linear_probing/selected_rbps.txt` | `conf/probing/selected_rbps.txt` |
>
>    Storage paths under `<root>/linear_probing/` are **unchanged**, so all run outputs are still
>    where the notes say.
> 3. **`tests/test_coral_proteins.py` was broken, then committed broken, then restored.** At 19:55 it
>    had an indented module docstring (`IndentationError`, blocking both `ruff` and pytest
>    collection) and had lost the 56-line test proving the protein-cache writer matches the
>    colleague's GPU cache to < 1e-4. `git rev-parse HEAD:tests/test_coral_proteins.py` confirmed the
>    broken version was committed in `60cffcf`; `2d641b5` restored it from `98a52ad`.
> 4. **Items §3.9, §3.4f and parts of §4 were measured before these commits** and may now be partly
>    addressed. They are retained because they describe the state in which every experimental result
>    in this project was produced.
>
> All findings in this audit are pinned to the repository as it stood **2026-12-15 19:50–20:50 CET**.

**Severity key**
- **S1 — blocks a claim.** A result the paper would want to make cannot be supported from what is on
  disk.
- **S2 — weakens a claim.** The result exists but cannot be independently reproduced or checked.
- **S3 — gap in the record.** Methodological detail that an outside reader would need and that is
  not written down anywhere.
- **S4 — noted inconsistency.** A discrepancy that is resolved, or resolvable, but must not be
  repeated uncritically.

---

## 1 · Results with no surviving artifact (S1/S2)

These were computed, their numbers were transcribed into prose, and the files were deleted. All were
run in per-session scratch directories (`/tmp/claude-150305/s/<id>/scratchpad/`) that have since
been cleared. **VERIFIED absent** by exhaustive search of `logs/`, `outputs/`, `results/`,
`<root>/`, every surviving session scratchpad, and `grep -rl` over the whole repository.

### 1.1 The supervised sequence baselines — **S1, the most serious single gap**

| Baseline | Reported mean AUROC over 98 RBPs |
|---|---|
| Centre nucleotide alone | 0.5001 |
| GC fraction of the window | 0.5900 |
| Mononucleotide frequency | 0.6479 |
| 4-mer frequency | 0.6803 |
| 3-mer frequency | 0.6820 |
| **Positional one-hot** | **0.7089** (beats CORAL in **98/98** RBPs) |
| Highest single RBP (one-hot) | HNRNPM 0.866 |

- **Where the numbers live.** `CORAL_failure.md` §1.5, as a prose table.
- **Attribution.** `CORAL_failure.md:1618-1620` states these *"were computed for all 98 RBPs in the
  `rrb-coral-diag2` job; the macro summary is in §1.5"*.
- **What exists.** `sacct` confirms the job: `24767153 rrb-coral-diag2 COMPLETED 2026-12-10T00:23:35
  00:09:20`. Nine sibling diagnostics ran the same night (`rrb-coral-diag` 24767018, `gpudiag`
  24767257, `diag3` 24767407, `coral-genome` 24767656, `coral-gff` 24767692 FAILED / 24767703
  COMPLETED, `coral-perrbp` 24767741, `coral-negaudit` 24768080).
- **What does not exist.** No `logs/` file for any of the ten. No output directory. No per-RBP
  table. `grep -rl 'rrb-coral-diag2'` matches only `CORAL_failure.md` and the auditor's own `sacct`
  dump. `CORAL_failure.md` §8.7 records figures as *"Not produced."* The code that fitted these
  models is not in the repository (confirmed independently by the failure-analysis audit, D2).
- **Why it matters.** This is the project's **positive control** — the evidence that the benchmark is
  learnable at all, and the comparison that makes CORAL's 0.47–0.50 a failure rather than an
  impossible task. It is quoted in `CORAL_failure.md`, in `PROJECT_SCIENTIFIC_HANDOVER.md`, and in
  the strategic reasoning of 2026-12-13 14:24.
- **Recoverable?** **Yes, cheaply.** The site tables (`<root>/sequences/L201/`), the labels and the
  gene-level splits are all on disk. Refitting k-mer and positional-one-hot logistic regressions on
  98 RBPs is a few CPU-hours. **Recommendation: recompute before publication.** Until then, cite as
  a documented but unreproduced observation.

### 1.2 The composition-balanced re-evaluation — **S1, the most consequential gap**

- **What it found** (`docs/HANDOFF.md` 2026-12-13 14:41): with positives and negatives balanced on
  composition, the eight CORAL runs move from 0.472–0.500 to **0.494–0.520**; RBPs inverted in all
  eight runs fall from **17 → 12 (5 covariates) → 2 (extended: DDX3X, U2AF2)**; the largest gains
  are RiNALMo +0.038 [0.026, 0.050] and RNA-FM +0.028 [0.014, 0.042]; the best arm after balancing
  is frozen DNABERT-2 at 0.520 [0.516, 0.525]. **And, out of sample (5-fold GroupKFold by gene),
  composition alone reaches mean AUROC 0.669 (5 covariates) and 0.714 (extended) over 98 RBPs, and
  0.695 / 0.736 on MuSIC's 63 HepG2 experiments against MuSIC's own 0.681.**
- **What does not exist.** `/tmp/claude-150305/s/953253058483/scratchpad/balanced_eval/` and every
  file in it: `balanced_eval.py`, `report.py`, `cv_propensity.py`, and the results
  (`experiments.csv`, `summary.csv`, `balance.csv`, `balance_experiments.csv`,
  `cv_propensity_l201.csv`, `metadata.json`). **VERIFIED gone.** The failure-analysis audit reached
  the same conclusion independently (its discrepancy D6).
- **Why it matters.** This single analysis reframes the entire project. It is the basis for the
  project's own statement that *"the 'task is learnable' evidence (MuSIC, k-mer baselines) does not
  yet show binding signal beyond composition"*. Without it the paper cannot distinguish "models
  cannot find binding signal" from "there is little binding signal to find beyond composition".
- **Recoverable?** **Yes.** The per-site covariates it used are on disk
  (`<root>/results/failure_analysis/site_features/rbps/*.parquet`), the site table is on disk
  (`unify/sites.parquet`), and the eight runs' per-site scores are on disk
  (`unify/predictions.parquet`). The HANDOFF entry records the method in unusual detail (propensity
  = logistic regression, C = 1, cubic B-splines with 5 uniform knots on quantile-transformed
  covariates plus region dummies; 20 quantile strata; positives ranked within stratum,
  positive-weighted per Janes & Pepe; both covariate sets listed in full). **Recommendation:
  recompute. This is the highest-value single analysis still available.**
- **Caveat recorded by the project itself, and worth preserving:** composition can be part of real
  binding preference (U/AU-rich motifs), so the extended balancing may remove genuine signal; the
  balanced AUROC is therefore a *conservative, composition-free* estimate. It cannot create the
  inversion, which runs the other way.

### 1.3 Other scratchpad-only analyses — **S2**

| Analysis | Numbers that survive | Status |
|---|---|---|
| **RBP all-vs-all homology vs score** (BLAST+ 2.14) | protein-family cohesion tests, top/bottom cohesion | **GONE.** The project records this itself: the 2026-12-15 16:21 entry states the outputs *"were scratch only and are gone"*. Only the log entry's numbers survive |
| **Per-RBP ranking / training-prior table** (`rbp_ranking.csv`) | the ρ +0.69…+0.73 correlation between predicted-positive fraction and training positive share | **GONE** |
| **RBP covariate table** (`rbp_covariates.csv`, 2026-12-14 16:27) | ρ 0.83 (4-mer enrichment spread), ρ 0.58 (GC shift), ρ 0.88 between them, HNRNPC 0.833 with no GC shift, QKI 54/63 | **GONE.** Partially recoverable: `motifs/enrichment.csv` and `summary_all63/auroc_per_rbp.csv` are on disk |
| **Day-one hand verification of the windows** (`check_by_hand.py`, `genome_check.py`, `battery.py`) | "996/996 passed"; "67,126 windows, 0 mismatches" | **GONE.** These were the *independent* correctness checks of the dataset — the only evidence that the pipeline's own self-checks were not circular |
| **P5 `cpg_oe` refit** | OR 2.2 / 1.6 / 1.9; absorbs most of the published 5′UTR and coverage effects | **GONE** — see §3.4, this is the most damaging of the losses because it invalidates a published model |
| **GC-as-a-score AUROC 0.618 HepG2 / 0.556 K562** | in `docs/HANDOFF.md` Open questions | **UNVERIFIABLE.** Independently confirmed: the prior handover's `ALL_RESULTS.csv` has no row for this claim. Related but not identical numbers exist in `failure_analysis/baseline/` |

### 1.4 Deleted datasets — **S3**

- **An 18.7 M-window dataset was deleted** (L101 train, both replicates, job 24227220). No entry
  records why. Its statistics survive only inside the saved outputs of an **untracked** notebook.
  **VERIFIED:** the auditor independently reproduced the window count
  (train rep1+2 = 18,740,250) from the source files.
- **Scratch caches of 627 GB + 1.2 TB** (MuSIC embeddings) will be purged 30 days after creation.

---

## 2 · Experiments designed and never executed (S1 where they would decide a question)

**VERIFIED** absent from disk and from the 2,688-job `sacct` record.

| Plan | Specified | Why it is missing matters | Severity |
|---|---|---|---|
| **eCLIP-trained CORAL head** (2026-12-13 14:24) | In full: same frozen RNA-FM CORAL head, same cached protein states, same architecture and loss, trained on the rbpkit eCLIP *train* split; L201; gene hold-out across all RBPs; shuffled-protein and k-mer controls in the same job | **The only designed experiment that tests task mismatch by intervention.** Everything the project says about "pair-level training teaches protein priors" rests on correlations (η², predicted-positive fraction vs training positive share, the 8-RBP swap). This would have settled it | **S1** |
| **Composition-balanced re-evaluation of the supervised baselines and MuSIC** | Proposed in the same breath as the result that motivated it | Would establish whether *anything* in the project shows binding signal beyond composition. Blocked for a storage reason, not a compute one: *"their per-site scores are not saved (k-mers) or not on this site table (MuSIC)"* | **S1** |
| **GC-matched re-evaluation of the 630 saved probe predictions** | Proposed in `linear_probing/motifs/report.md` | The probe predictions **are** saved, so this is the cheapest remaining high-value analysis. It would say how much of the 0.790 vs 0.755 embedding advantage survives composition matching | **S1** |
| **P6 / stage 9: secondary structure** | Stages named; ViennaRNA never installed | Would test whether structure explains residual between-RBP heterogeneity. Awaiting approval since 2026-12-13; **stage 11 is undefined anywhere** | S3 |
| **`CORAL_failure.md` E1–E7** | Described in §15 | **E1 is the positive control that this inference stack reproduces CORAL's published numbers.** It is blocked because the official CORAL benchmark archive is not on disk. **Consequence: there is no evidence anywhere in this project that the CORAL implementation used here reproduces the published 0.945/0.939/0.72** | **S1** |
| **E2: length-stratified CORAL on its own benchmark** | §15 | Would separate "bad at short RNAs" from "bad at this task". Same blocker | S2 |
| **Full `increasing_context` HydraRNA run** | Inputs built; only HepG2 SND1 scored | 56.5 GPU-h against a 25-h budget. Leaves the context conclusion resting on a 357-positive-per-file subset | S2 |
| **Fair HydraRNA vs RNA-FM comparison** | Designed with `/experimental-design` on 2026-12-12 15:07 | The encoder comparison is otherwise confounded with epoch selection and single-seed variance | S2 |
| **Any replicate seed, for any trained model** | Never proposed | **Every encoder comparison in this project is n = 1.** The project states this itself: *"One seed each, so encoder differences are confounded with epoch choice and run-to-run variance"* | **S1** |
| **Untrained / randomly-initialised encoder control for the probes** | Never proposed by anyone (auditor's observation) | The strongest missing control in the probing study. Without it, nothing separates "pretraining is useful" from "any 640-dimensional nonlinear featurisation of a 201-nt window beats one-hot" | **S1** |
| **`attention_localization` beyond L201** | — | Attention-head analysis exists only at one length | S3 |

---

## 3 · Demonstrated discrepancies between documentation, code and results

### 3.1 Benchmark size: 1,170,024 vs 1,170,006 vs 1,170,020 — **S4, resolved**
All three are correct for different things. `unify/metadata.json` records **1,170,024** prepared
L201 sites; **1,170,006** is the set scored by all eight runs; **1,170,020** is the L1001 set (4
sites have no L1001 window). The 18-site difference is 14 negatives missing from
`pretrained_dnabert2_l1001` plus 2 windows and rounding. **The auditor verified that restricting to
the eight-run intersection changes every mean AUROC by < 0.0001**, so the choice is immaterial —
but a paper must pick one number and say which.

### 3.2 `unify/metadata.json` records `checks_failed: 1` and the job wrote its outputs anyway — **S4**
The failing check is `pretrained_dnabert2_l1001: sites missing = 14`. Benign, but it means the
pipeline's integrity gate does not gate.

### 3.3 The context-length pilot contradicts the full run — **S4, resolved; do not cite the pilot**
`CORAL_failure.md` §10.3 reports a context ladder over 8 RBPs × 600 sites finding AUROC
0.5094 / 0.5185 / 0.4893 / 0.4808 / 0.4848 at L = 101/201/401/801/1001 — i.e. **longer windows
hurt**, and concludes that both rival hypotheses are *"rejected"*. The full 98-RBP, 1.17 M-site run
finds the **opposite sign**: L1001 − L101 = **+0.0240 [0.0147, 0.0333]**, p < 1e-4, 65/98 RBPs
improved. The pilot used 4,800 sites and is underpowered. **Three independent audits reached this
conclusion separately.** `CORAL_failure.md` §10.3's "rejected" verdict must not be quoted.

### 3.4 The published P5 pairs model is mis-specified — **S2, demonstrated, and the fix is lost**
`cpg_oe` is absent from `pairs.model.continuous`. A scratch refit that added it made it the largest
term (OR 2.2 / 1.6 / 1.9) and showed it **absorbs most of the published 5′UTR and coverage
effects**. The scratch script is deleted. **Consequence: the P5 coefficient table on disk
(`D_failure_pairs_model_coefficients.csv`, 197 rows) over-attributes effect to region and coverage.
Any interpretation of those coefficients is unsafe until the model is refitted with `cpg_oe`.**

### 3.4b The RNA-FM checkpoint was selected on a validation spike, and the validation set is the test set — **S1, demonstrated**

**NEWLY COMPUTED from all 20 rows of `results/coral_rna_fm/componentwise_splits_60_80/fold_256/metrics.csv`.**

- Epoch 4's validation MCC of **0.6170** sits **≈4.4 standard deviations above** the mean of the
  other nine epochs (0.4642 ± 0.0349). **Both neighbouring epochs are *below* that mean** (0.399,
  0.431), while training loss falls smoothly with no corresponding event.
- **`val.csv` is the test set.** The epoch was chosen by its value on the same set that is reported.
- `docs/CORAL_RNA_FM_TRAINING.md` quotes 0.8032 / 0.8198 / 0.6170 as "best validation" with **no
  indication that the curve is non-monotonic**.
- **Why it matters: `epoch-4.pt` is the basis of every RNA-FM eCLIP score and of the entire RNA-FM
  context experiment.** The epoch may have been selected on noise. DNABERT-2 (epoch 3) and
  RiNALMo-mega (epoch 4) have clean optima by comparison; DNABERT-2 then overfits hardest
  (validation loss × 1.70).
- **Recoverable?** Partly: the other nine epoch checkpoints would have to still exist to re-score
  with a different selection, and they do not. **Minimum honest reporting: state the selection rule,
  state that selection and reporting used the same split, and show the full curve.**

### 3.4c The parity run's AUROC 0.9578 is memorisation, and `parity.json` says nothing — **S2, demonstrated**

**NEWLY COMPUTED.** **82.3 % (1,726 / 2,098)** of componentwise fold 2161's validation positives were
in the released `coral-epoch-9` training set (which used redundant fold 1596 train+val, 25,202
positives). The stored `parity.json` carries no caveat. A reader encountering 0.9578 beside the
eCLIP 0.47–0.50 would draw exactly the wrong conclusion. *(The prior handover independently found
the analogous figure for fold 256: **1,869 / 1,872 = 99.8 %** of its validation positives also appear
in the released checkpoint's training positives.)*

### 3.4d The frozen protein tower is contaminated with respect to the training fold — **S2, demonstrated**

All three frozen-encoder CORAL variants share one frozen, LoRA-adapted ESM-2 protein tower taken
from the released checkpoint. That checkpoint had already seen **70.5 % (1,320 / 1,872)** of fold
256's validation pairs as positives, **70.1 %** of its validation proteins and **55.5 %** of its
validation RNAs. **The component-wise split is clean with respect to the fold but not with respect to
the protein encoder.** This is unreported anywhere in the project.

### 3.4e No training run in this project is actually seeded — **S2, known and unfixed**

Importing `multimolecule` resets torch's global seed, so the `seed: 42` recorded in every
`arguments.txt` has no effect. Combined with the single-seed design (§2), **no result in the CORAL
training thread can be reproduced bit-for-bit, and run-to-run variance is unquantified and
unquantifiable from what exists.**

### 3.4f This repository never trained a CORAL variant — **S3**

The RNA-FM artifacts stored under `results/coral_rna_fm/` and `checkpoints/coral_rna_fm/` are
**byte-identical copies of the collaborator's run**. `dnabert2_frozen.py` and `rinalmo_hf.py` are not
vendored, so the frozen DNABERT-2 and RiNALMo variants have **no trainable code in this repository
at all**. The only model this project trained end to end is the HydraRNA CORAL variant.

### 3.4g `predict_window_attention_profiles.py` is truncated and exits 0 doing nothing — **S4**

A reader following the documented inference route would get a successful exit and no output.
Separately, `tests/test_coral_proteins.py` is syntax-broken, so `pixi run check` — the gate
`CLAUDE.md` requires before every commit — **cannot pass**.

### 3.5 The eight main runs appear twice in the prior handover's consolidated table — **S4**
`P2 *` rows (from `failure_analysis/baseline`) and `coral_*_zero_shot_eclip` rows (from
`<root>/CORAL/results`) are the same experiments under two cell-line pooling conventions, with 98 vs
99 distinct `rbp` values. They differ in the 4th–5th decimal (e.g. 0.472185 vs 0.472206).
**Averaging across both double-counts.** This audit's `RESULTS_MASTER.csv` keeps both and labels the
`condition` so the duplication is visible rather than silent.

### 3.6 The P4 drop-rule experiment ids are named in the opposite direction to the documentation — **S4**
`drop_negatives_beyond_1kb` / `2kb`: the numbers are identical and the documentation's reading is the
correct one (the dropped share rises 0.606 → 0.813 as the threshold grows), but the identifiers
invert the sense. A trap for anyone reading the CSV without the prose.

### 3.7 Attention heads: `[1, 2]` in code vs `[0, 7]` in the docstring vs `"5, 10, 11"` in CORAL's README — **S3**
Three different RBD head sets are documented. Which one the published CORAL intends is unresolved.

### 3.8 `docs/DATA.md` does not reproduce on the eCLIP data — **S4**
It states "min 38 % intronic" and "19.7k–70.1k positives"; the data-preprocessing audit measured
47.4 % and 20,039–65,212. `docs/DATA.md` also still describes genome flanks at gene ends, whereas
the pipeline shifts windows inward. (The latter is in the project's own Open questions.)

### 3.9 The documented environment does not exist — **S3, confirmed by four independent audits**
`CLAUDE.md` and `README.md` instruct the reader to activate a conda env named
`rna-rbp-benchmark`. It does not exist on disk. Everything ran under pixi
(`.pixi/envs/default`) or under per-model conda envs (`coral-rna-fm`, `coral-hydra-rna`).
Additionally, `transformers`, `peft`, `multimolecule`, `scipy`, `PyYAML` and `fairseq` are declared
in **no** environment file; **no env lock file exists for the HydraRNA environment at all**.

### 3.10 Other smaller inconsistencies — **S4**
- `profiling.memory_gb` understates every logged `peak_gb` by ~2.3 %.
- HydraRNA token count: 6,307,956 (incl. special tokens) in the memmap vs 6,298,628 (nucleotides
  only) in `docs/HYDRARNA.md`.
- `docs/HYDRARNA.md` "Status" is stale.
- The exp-1 HydraRNA context inputs were built twice with no recorded reason.
- `scripts/probe_coral_hydra_rna.py` is a **GPU-memory** probe, not a linear probe — the name has
  misled at least one reader already. **Fixed 2026-12-16:** renamed to
  `scripts/measure_coral_hydra_rna_memory.py`.
- "Extension" inside `linear_probing/` means the extension from **15 → 63 RBPs**, *not* a context
  extension. There is **no context-length experiment in the probing study.**
- The linear-probing config says a balance-violating split *"stops the pipeline"*; it only prints a
  warning. Four splits were flagged and used (DKC1, CSTF2T, HNRNPA1, SRSF9 test). Cause and effect
  both negligible, but the documented behaviour is wrong.
- HANDOFF quotes 872,088 MuSIC test windows; 515,398 were actually scored. Unexplained.
- `performance_heterogeneity_analysis/README.md` directs the reader to `REPORT.md` and
  `tables/MASTER_TABLE_hypotheses.csv`; **neither exists**, nor does `tables/T12_partial_correlations.csv`.
  `logs/09_master.log` is **0 bytes** while every other log has content, and `code/09_master_table.py`
  writes exactly those three files (`:224`, `:384`). **Conclusion: script 09, the synthesis and
  ranking step, failed or was interrupted; steps 1–8 completed. Figures and 05b ran afterwards, so
  nobody noticed.**
- The `joint63_centre_20k` MuSIC run (best validation AUROC, 0.7700) finished 2026-12-15 16:30 and
  **has never been scored on the test split**.

---

## 4 · Missing methodological information (S3)

An outside reader cannot reconstruct the following from anything on disk.

| Missing | Consequence |
|---|---|
| **`rbpkit`'s build is not pinned** | The source *is* versioned, at `github.com/AI-for-RNA-Biology/rbpkit` (HEAD `e93aef9`, 25 commits, single author) — so an earlier draft of this audit was wrong to say it was in no repository. But all 299 reports record **`git_commit: null`**, the working copy that built the data (in collaborator A's tree) has **no `.git`**, and the workspace clone is **two commits behind** the clone that produced the probe numbers and lacks its three run scripts. The dataset every experiment depends on is **recoverable in principle and unidentifiable in practice** |
| **No parameter count is recorded for any encoder** | The counts in this audit are inferred from weight-file byte sizes |
| **No rationale is recorded anywhere for the no-composition-matching negative design** | The source directory is named `..._no_gc`; no entry says why. This is the project's central confound |
| **Transcript-level resolution does not exist anywhere in the benchmark** | Gene-structure columns (exon/intron/UTR coordinates) are dropped at pipeline step 2 and had to be re-derived from GENCODE for the failure analysis |
| **No validation-selected decision threshold** | All accuracy/F1/balanced-accuracy numbers use 0.5, which is why macro-F1 (0.41) looks worse than AUROC (0.48) |
| **The planning specification for the failure analysis** | The staged plan P1–P6 exists only as a HANDOFF summary |
| **`site_features/report.md`** | Promised by the code, absent on disk |
| **eCLIP peak calls** | Only crosslink GFFs are available, so "overlaps a peak" had to become "crosslink density" |
| **Motifs for 68 of 98 RBPs** | ATtRACT + CIS-BP-RNA cover only 30. The 57 `rrb-failure-features` task failures were exactly the RBPs with no MEME motif (`KeyError: 'motif_site_max'`, `features.py:432`; fixed at `:144`) |
| **DNABERT-2 token counts** | `tokenizers` is absent from the analysis environment |
| **CORAL's training-set composition** | The benchmark archive is not on disk. Species mix, biotype mix and length distribution of CORAL's training RNAs are therefore **not determinable** |
| **Which code produced three of the eight CORAL arms** | `frozen_dnabert2`, `frozen_rna_fm` and `frozen_rinalmo` predictions come from collaborator A's external, un-versioned code. Only `pretrained_dnabert2` has an in-repo reimplementation, and it was validated on **one RBP** (QKI, bit-identical) |
| **Any record of what `commit=98a52ad` in the job logs actually contained** | Every log from 2026-12-12 onward records that commit, but the code those runs used was **uncommitted**. The ~18,900 lines of `src/failure_analysis/`, all of `linear_probing/`, the context experiments and the HydraRNA work are untracked. **The commit hash in the logs does not identify the code** |
| **Durability of two input paths outside `<root>`** | Train/val probe windows live in collaborator B's tree, RiNALMo weights in collaborator A's. Hashes were checked; durability is not guaranteed |

---

## 5 · Audits that could not be completed

- **Two code audits were stopped by model safeguards** on 2026-12-15 (`[bio]`): the code audit of
  `src/coral_pipeline/` and the inventory of notebooks, figures and tables. *(This audit covers
  both: `src/coral_pipeline/` via areas B and C, and the figure inventory via
  `_notes/data/FIGURE_INVENTORY.txt`, 247 figures.)*
- **Four of this audit's own sub-investigations were interrupted by an API usage limit** and
  resumed; two (areas B and F) were still running when the deliverables were first assembled. Their
  findings are integrated where present and flagged where not.

---

## 6 · Questions only the author can answer

These are not recoverable from any artifact. They are the list a reviewer would ask for.

1. Why were the negatives not matched on composition? Was it a deliberate design choice, and if so
   against what argument?
2. Why was the 18.7 M-window L101 training dataset deleted?
3. Was CORAL's released checkpoint ever validated against its own published numbers in this project,
   anywhere, by anyone?
4. Which attention-head set was intended: `[1, 2]`, `[0, 7]`, or `5, 10, 11`?
5. Is the `joint63_centre_20k` MuSIC run intended to be scored on test before the paper?
6. What is the intended scope of the paper: the benchmark, the negative transfer result, or the
   composition finding? The three have different evidence bases and different strongest claims.

---

## 7 · Added by the final completeness pass (2026-12-15, late)

### 7.1 A claim that did not reproduce — do not cite it

A sub-audit reported that **`CSTF2` and `CSTF2T` record `group_column: null`**, which would mean two
RBPs were split without gene grouping and would be a real leakage channel. **This could not be
confirmed.** The field `group_column` appears in **none** of the 160 `clip_processed/*/*/rep1_report.json`
files checked; all of them record `split_by: gene`. Either the field lives in a report set not
inspected here (plausibly a collaborator's own `rbpkit` output rather than the shared `clip_processed`
tree), or the reading was mistaken. **Status: unverified. It is not a finding of this audit.**
Resolving it needs one `grep` across the collaborator output trees.

### 7.2 The HydraRNA backbone is undertrained — [C] verified, documented nowhere

Read from `Models/HydraRNA/weights/HydraRNA_model.pt`'s own pickle:

```
num_updates        = 48688
max_update         = 200000     → 24.3 % of the planned schedule
disable_validation = True
best               = None
```

The released weights stopped at roughly one quarter of their intended training, with validation
switched off and no best-checkpoint metric. **No project document mentions this**, and the "≈46.9 Gnt"
figure quoted throughout describes the *corpus*, not what the checkpoint consumed. It is a property
of the published weights, not of this project's use of them, but it bounds every HydraRNA result and
belongs in any Methods section that names the model.

### 7.3 Provenance of the MuSIC input windows

A `README.md` in collaborator B's tree (2026-12-09) records that the **L201 train and validation
window files** on which every MuSIC number rests were produced by running **this project's own
pipeline at commit `a4f5082`** and writing the output into the shared sequences directory. The
same README states that the `test.parquet` files and `reports/L201/test/` **were never modified**:
the pipeline ran with `preprocessing.overwrite: false`, which refuses to overwrite.

Recorded here because the provenance of the MuSIC inputs depends on it, and because the held-out
test files — which carry the comparability of MuSIC against CORAL — are confirmed untouched.
**No data-integrity problem is demonstrated.** The README also contains a remark about who had
and had not been informed at the time; that is a coordination matter between the people
involved, not a finding about the science, and it is deliberately not reproduced here.

### 7.4 Still unresolvable from disk

- CORAL's published benchmark archive (blocks the only true positive control).
- The scripts behind the four scratchpad-only result sets — recomputable, not recoverable.
- Logs for the ten 2026-12-10 diagnostics: `sacct` confirms they ran; no log file exists.
- Whether the 41 CORAL-training-positive RBPs behave differently from the other 57 — answerable from
  saved predictions, never asked.
