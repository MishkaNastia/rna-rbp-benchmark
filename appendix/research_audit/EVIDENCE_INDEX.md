# EVIDENCE_INDEX.md

**Mapping between every reported finding and its supporting files, scripts and experimental
artifacts.**

Audit date 2026-12-15. This file exists so that a reader with no filesystem access can see exactly
what each claim rests on, and so that a reader *with* access can verify any number in one step.

**Provenance classes used throughout:**

| Class | Meaning |
|---|---|
| **ARTIFACT** | A file on disk holds the number. |
| **RECOMPUTED** | The auditor recalculated it from raw predictions or tables; the script is preserved. |
| **PROSE-ONLY** | **No artifact exists.** The number survives only in a document. Treat as an unreproduced observation. |
| **EXTERNAL** | Produced by a collaborator, outside this repository. |
| **PUBLISHED** | An external paper's number, quoted for context. |

---

## 0 · Where everything lives

**Two roots, plus three collaborator trees.**

People are referred to by role, not by name or cluster account: **collaborator A** built the
dataset (`rbpkit`) and ran three of the eight CORAL arms, **collaborator B** ran MuSIC, the
ProtT5 embeddings and the probes' train/validation window sets, and **collaborator C** ran the
rbpkit probe suite. Each tree below is one person's working area on the lab filesystem; the
account names that spell them out are not reproduced here.

| Symbol | Path |
|---|---|
| `REPO` | `<lab>/<author>/rna-rbp-benchmark` — this repository |
| `ROOT` | `<lab>/projects/rna_benchmark` (= `$RNA_BENCHMARK_ROOT`) |
| `COLLAB_A` | collaborator A's working area |
| `COLLAB_B` | collaborator B's working area |
| `COLLAB_C` | collaborator C's working area |
| `SIBLING` | the author's working area beside `REPO` |

### `ROOT` — the data and results root

```
ROOT/
├── clip_processed/            86 GB  rbpkit output; eCLIP_HepG2, eCLIP_K562, iCLIP
│                                     897 parquet + 299 rep*_report.json
├── sequences/                        this project's windows
│   ├── L{101,201,401,801,1001}/<RBP>/test.parquet
│   └── reports/L*/test/summary.csv
├── Models/
│   ├── Coral/                        upstream clone, commit 2ad656c8 (IS a git repo)
│   │   ├── checkpoints/coral-epoch-9/adapter_model.safetensors   202 MB, sha256 95ca515b…082db
│   │   ├── data/datasets/            15 folds: redundant, pairwise_splits_60_80,
│   │   │                             componentwise_splits_60_80 (256, 294, 2161, 21624, 74750)
│   │   ├── data/rbd/                 RBD domain annotations
│   │   └── DNABERT-2-117M/           447 MB
│   └── HydraRNA/                     upstream clone, commit 2a3f5a26 (IS a git repo)
├── CORAL/                    179 GB
│   ├── protein_embedding/coral_finetuned_esm2_states.pt   151 MB, 111 entries, 58,661 tokens
│   └── results/                      ← all zero-shot CORAL eCLIP scores (see §2)
├── predictions/              41 GB
├── protein_embedding{,_esm2raw,_prott5}/
├── checkpoints/
├── results/                  6.6 GB
│   ├── coral_rna_fm/ coral_hydra_rna/          training metrics + context experiments
│   └── failure_analysis/{unify,baseline,similarity,features,site_features,pairs}
├── linear_probing/{sites,summary,summary_all63,motifs,extension,results}
└── annotation/                       GENCODE v44, GRCh38.p14, RepeatMasker
```

### `REPO` — the code

```
REPO/
├── src/
│   ├── data/              windows.py, sites.py, labels.py, pipeline.py, prepare.py, clip.py,
│   │                      discover.py, identifiers.py, metadata.py, schema.py, checks.py,
│   │                      validation.py, sequence_set.py
│   ├── verify/            the independent genome reconstruction
│   ├── proteins/          the registry
│   ├── coral_pipeline/    predict.py, rna_fm.py, train_rna_fm.py, hydra_rna.py,
│   │                      train_hydra_rna.py, rna_fm_context.py, hydra_rna_context_compare.py,
│   │                      rna_fm_context_compare.py, proteins.py
│   ├── failure_analysis/  unify.py, baseline.py, metrics.py, features.py, pairs.py, figures.py
│   └── probing/           ← was linear_probing/*.py until 2026-12-15 20:29
├── conf/                  paths/default.yaml, data/default.yaml, prepare.yaml, verify.yaml,
│                          coral_rna_fm.yaml, coral_hydra_rna.yaml, failure_analysis.yaml,
│                          fold/coral_componentwise_256.yaml, probing/*
├── scripts/               21 entry points + scripts/slurm/*.sbatch + scripts/probing/
├── docs/                  HANDOFF.md (4,042 lines), DATA.md, CORAL.md, CORAL_INFERENCE.md,
│                          CORAL_RNA_FM_TRAINING.md, FAILURE_ANALYSIS.md, HYDRARNA.md,
│                          HYDRARNA_CONTEXT_REPORT.md, INPUT_REGISTRY.md, PROBING.md
├── CORAL_failure.md       1,626 lines — the 2026-12-10 diagnostic (untracked)
├── logs/                  SLURM logs
└── research_audit/        ← this audit
```

### Collaborator trees

| Path | Contents | Versioned? |
|---|---|---|
| `COLLAB_A/code/rbpkit` | **the dataset builder** — defines positives, negatives, matching, splits | **Partly. Source is at `github.com/AI-for-RNA-Biology/rbpkit` (HEAD `e93aef9`, 25 commits); this working copy has no `.git` and all reports record `git_commit: null`** |
| `COLLAB_A/code/CS-433-RNA-LM/coral` | the external CORAL working copy that produced 3 of the 8 arms | **No** (not a git repo; local edits to `model.py`, `inference.py`, `data.py` + 7 extra scripts) |
| `COLLAB_B/` | MuSIC runs, ProtT5 embeddings, the L201 train/val window sets used by the probes | partly (one unmerged remote branch, `*/prott5-embedding`) |
| `COLLAB_C/rbpkit/datasets/` | the 212,887-row probe suite | **No** |
| `SIBLING/performance_heterogeneity_analysis/` | T1–T11 tables, 8 figures, 13 scripts | No |
| `SIBLING/PROJECT_SCIENTIFIC_HANDOVER.md`, `ALL_RESULTS.csv` | a prior audit (coverage ends 2026-12-13) and its 43,887-row table | No |

---

## 1 · Dataset findings

| Finding | Value | Class | Evidence |
|---|---|---|---|
| Benchmark size | 1,170,024 L201 windows, 585,012/585,012 | ARTIFACT | `ROOT/sequences/reports/L201/test/summary.csv`; `ROOT/results/failure_analysis/unify/metadata.json` |
| Sites scored by all 8 runs | 1,170,006 | RECOMPUTED | `_notes/data/recompute3.py`; `unify/predictions.parquet` |
| RBPs / experiments / genes | 98 / 140 / 15,278 | ARTIFACT | `unify/sites.parquet`; `_notes/data/I_experiment_metadata.csv` (140 rows) |
| Region mix (90.3 % intron) | — | ARTIFACT | `unify/sites.parquet`; `D_failure_unify_coverage.csv` |
| Source region mix (69.2 % intron) | — | RECOMPUTED | `I_experiment_metadata.csv` cols `src_pct_*` |
| Negatives: same gene, region, centre base, ≥ 512 nt | — | ARTIFACT | `COLLAB_A/code/rbpkit/kit.py:1413-1600`; `ROOT/clip_processed/*/*/rep1_report.json` |
| `match_composition: null`, dir named `..._no_gc` | — | ARTIFACT | `rep1_report.json`; `COLLAB_A/results/rbpkit_hg38_eclip_usable_rigorous_no_gc/` |
| Label created at | `src/data/labels.py:36` ← `src/data/pipeline.py:142` | ARTIFACT | code |
| Windowing, inward shift, no padding | `src/data/windows.py:73-106` | ARTIFACT | code |
| Shifted windows by label (L201: 870 pos / 3,904 neg) | — | ARTIFACT | `ROOT/sequences/reports/L*/test/summary.csv` |
| Window nesting verified | 2,000/2,000 | RECOMPUTED | auditor, `ROOT/sequences/L101` vs `L1001` |
| Only L201 independently verified | 996/996 checks | ARTIFACT | `src/verify/`; job 24529943; `docs/HANDOFF.md` 2026-12-04 |
| 44.1 % of positive quota dropped in matching | 4,628,092 of 10.5 M | RECOMPUTED | `_notes/A_data.md`; `rep1_report.json` `pipeline_counts` |
| 29.6 % / 30.0 % of sites in an unambiguous 2-site cell | — | ARTIFACT | `docs/HANDOFF.md` 2026-12-12 21:34; `pairs/` |
| Replicate Jaccard 0.0433 | — | RECOMPUTED | `I_experiment_metadata.csv` col `rep_jaccard` |
| `score_frac_gt1` 0.0822 | — | RECOMPUTED | `I_experiment_metadata.csv` |
| GC pos/neg 0.4619/0.4243, Δ +0.0377 | — | RECOMPUTED | `I_experiment_metadata.csv` cols `gc_pos_y`, `gc_neg_y` |
| GC alone AUROC 0.5822 | — | RECOMPUTED | `_notes/A_data.md`; `site_features/rbps/*.parquet` |
| Nearest-site distance AUROC 0.6018 | — | RECOMPUTED | `_notes/A_data.md` |
| `xl_in_window` label AUC 0.951 | — | ARTIFACT | `features/`; `_notes/D_failure.md` |
| Cross-cell-line leakage 447,984/697,666 (64.2 %) | — | RECOMPUTED | `_notes/A_data.md`; `unify/sites.parquet` |
| Homologue leakage ~29.1 % | `test_homolog_frac` 0.2895 | ARTIFACT | `rep1_report.json` `split_leakage`; `I_experiment_metadata.csv` |
| 77,639 identical sequences, opposite labels | 166,709 sites | ARTIFACT | `docs/HANDOFF.md` Open questions; `_notes/G2_open_questions_verbatim.md` |
| 18.7 M-window L101 train set, deleted | 18,740,250 | RECOMPUTED | auditor count from source; job 24227220 in `sacct_all.txt` |
| Protein registry 126 → 125 → 111 → 109 distinct | — | ARTIFACT + RECOMPUTED | `src/proteins/`; `_notes/F_proteins_infra.md` |
| ESM-2 cache: 111 entries, 58,661 tokens, no truncation | — | RECOMPUTED | `ROOT/CORAL/protein_embedding/coral_finetuned_esm2_states.pt` |
| LoRA adapts the protein tower: 368 of 598 tensors | — | RECOMPUTED | safetensors header of `coral-epoch-9/adapter_model.safetensors` |
| ProtT5 per-residue (L_P, 1024), 111 files, 229 MB | 4 min 11 s, job 24351654 | ARTIFACT | `ROOT/protein_embedding_prott5/`; collaborator B's unmerged `*/prott5-embedding` branch |

---

## 2 · Thread T1 — zero-shot CORAL

### Primary artifacts

| Artifact | Contents |
|---|---|
| `ROOT/results/failure_analysis/unify/sites.parquet` | 1,170,024 × 36 — the site table with all covariates |
| `ROOT/results/failure_analysis/unify/predictions.parquet` | **9,360,160 × 8 — every per-site score of all 8 runs. This is the single most important artifact in the project.** |
| `ROOT/results/failure_analysis/unify/windows.parquet`, `metadata.json` | coverage, integrity (`checks_failed: 1`) |
| `ROOT/CORAL/results/eclip_l{101,201,401,801,1001}_test_classification_metrics/metrics.csv` | released-CORAL metrics per length |
| `ROOT/CORAL/results/{frozen_dnabert2,frozen_rinalmo_mega}_coral_eclip_l1001_test_classification_metrics/` | frozen-arm metrics |
| `ROOT/CORAL/results/eclip_length_comparison/` | the length ladder |
| `ROOT/CORAL/results/eclip_l201_attention_localization/` | attention–crosslink localisation |
| `ROOT/CORAL/results/public_componentwise_fold2161_final_checkpoint_parity/parity.json` | the parity run (**no leakage caveat**) |
| `ROOT/results/coral_rna_fm/componentwise_splits_60_80/fold_256/metrics.csv` | 20 rows — the RNA-FM training curve |
| `.../arguments.txt` (per variant) | the exact training configuration |

### Findings

| Finding | Value | Class | Evidence |
|---|---|---|---|
| 8-run mean AUROC | 0.4722 / 0.4819 / 0.4793 / 0.4873 / 0.4962 / 0.4997 / 0.4777 / 0.4732 | ARTIFACT **and** RECOMPUTED (agree to 4 dp) | `baseline/metrics.csv`; `J_recomputed_mean_auroc_by_run.csv`; `recompute_auroc.py` |
| 6 of 8 significantly below chance | CI excludes 0.5 from below | RECOMPUTED | `J_recomputed_summary_with_ci.csv` |
| AUROC/AUPRC dissociation (DNABERT-2 arms) | AUPRC 0.5234 / 0.5134 above 0.5 | RECOMPUTED | `J_recomputed_summary_with_ci.csv` |
| 61/98 RBPs below chance at L1001 | — | ARTIFACT | `D_failure_baseline_per_rbp_auroc.csv` (99 rows) |
| 17 always-inverted RBPs; SUB1 always above | identities listed | RECOMPUTED | `J_recomputed_per_rbp_wide.csv` |
| τ 0.032–0.072, I² 0.958–0.988 | — | ARTIFACT | `D_failure_baseline_heterogeneity.csv` |
| Cross-cell-line Spearman 0.628–0.867 | 42 RBPs | ARTIFACT + RECOMPUTED | `I_T5_cell_line_paired.csv`; `J_recomputed_cell_line_replication.csv` |
| Frozen DNABERT-2 collapses to one class in 114/140 | — | ARTIFACT | `D_failure_baseline_summary.csv` (2,407 rows) |
| RNA-FM − DNABERT-2 = −0.0219, p = 0.0002 | — | ARTIFACT + RECOMPUTED | `D_failure_baseline_comparisons_auroc_experiments.csv`; `J_recomputed_paired_vs_frozen_dnabert2.csv` |
| RiNALMo − DNABERT-2 = −0.0265, p < 1e-4 | — | ARTIFACT + RECOMPUTED | same |
| L1001 − L101 = +0.0240, p < 1e-4, 65/98 | — | ARTIFACT + RECOMPUTED | `B_coral_length_relationship.csv`; `J_recomputed_length_trend.csv` |
| Worst RBPs are CORAL's training hubs | EWSR1 0.350, HNRNPU 0.366, TAF15 0.383, U2AF2 0.395 | ARTIFACT | `D_failure_similarity_rbp_groups.csv` (838 rows) |
| QKI port parity, bit-identical | max Δ = 0.0 over 21,756 rows | ARTIFACT | `docs/HANDOFF.md` 2026-12-11 18:00; `_notes/B_coral.md` §11.2 |
| Checkpoint identity | sha256 `95ca515b…082db` | ARTIFACT | `coral-epoch-9/adapter_model.safetensors` |
| Label polarity verified | QKI HepG2/K562, AUH HepG2 | ARTIFACT | `CORAL_failure.md` §6.3 |
| Negative-exclusion sensitivity ≤ +0.047 | 475,322 negatives dropped | ARTIFACT | `D_failure_baseline_sensitivity.csv` (421 rows) |
| Gene-overlap familiarity label AUC = 0.500 | 2.7–3.8 % of sites | ARTIFACT | `D_failure_similarity_gene_overlap*.csv` |
| Attention localisation, best head 0.517 | 12 heads, 0.4921–0.5169 | ARTIFACT | `eclip_l201_attention_localization/`; `B_coral_l201_attention_localization_metrics.csv` |
| **Parity 0.9578 is 82.3 % memorisation** | 1,726/2,098 | **RECOMPUTED** | auditor, matching `redundant/1596/{train,val}.csv` against `componentwise_splits_60_80/2161/val.csv` |
| **Fold-256 protein-tower contamination** | 70.5 % pairs, 70.1 % proteins, 55.5 % RNAs | **RECOMPUTED** | same source files |
| **RNA-FM epoch 4 is a 4.4-sd validation spike** | 0.6170 vs 0.4642 ± 0.0349 | **RECOMPUTED** | all 20 rows of `results/coral_rna_fm/.../metrics.csv`; `B_train_rna_fm_coral_fold256_metrics.csv` |
| Fold 256: train↔val RNA and protein overlap = 0 | 24,100 / 3,744 pairs | RECOMPUTED | `Models/Coral/data/datasets/componentwise_splits_60_80/256/` |
| No run is seeded | `multimolecule` import resets torch's seed | ARTIFACT | `docs/HANDOFF.md`; `_notes/B_coral.md` §11 |
| Trainable params 40,075,010 / 39,976,706 / 39,976,706 | | RECOMPUTED | model construction |
| CORAL architecture | `CoralConfig` `model.py:32`; `CrossModalityLayer:362`; `BertPooler:276-302` | ARTIFACT | `ROOT/Models/Coral/src/coral/model.py` |
| CORAL LoRA `r=16, α=8`, 44 target patterns, 48 saved modules | | ARTIFACT | `coral-epoch-9/adapter_config.json` (PEFT 0.14.0) |
| The eCLIP score is softmax P(interacting) | `predict.py:249` | ARTIFACT | `src/coral_pipeline/predict.py` |
| logsumexp pool is a no-op at eCLIP time (W = 1) | | RECOMPUTED | `src/coral_pipeline/rna_fm.py:91-132` + window length 1001 |

---

## 3 · Thread T3 — context experiments

| Finding | Value | Class | Evidence |
|---|---|---|---|
| RNA-FM `context − window` | **−0.00004**, CI ± 0.0012, p = 0.55 | ARTIFACT | `ROOT/results/coral_rna_fm/context/`; `B_rna_fm_context_summary.csv` (193 rows) |
| …but ρ = 0.68, margins −0.25, 13–15 % class flips | — | ARTIFACT | `B_rna_fm_context_correlations.csv` (5,881); `B_rna_fm_context_margin_changes.csv` (2,241) |
| HydraRNA full-gene `full − window` | +0.0079 [−0.0057, +0.0216], p = 0.27; reverses to −0.002 | ARTIFACT | `ROOT/results/coral_hydra_rna/context/`; `C_hydra_full_length_summary.csv` (415) |
| HydraRNA 10-kb ladder | 0.4515/0.4492/0.4473/0.4480; `10239 − window` −0.0036, p = 0.63 | ARTIFACT | `C_hydra_increasing_context_100k_summary.csv` (505) |
| CDS +0.0425 [+0.0219, +0.0630] at 1,001 nt | destroyed at 10 kb | ARTIFACT | `C_hydra_increasing_context_100k_strata_summary.csv` (289) |
| 10–20 kb genes −0.0235 [−0.0359, −0.0110], 79 RBPs | reproduced exactly | RECOMPUTED | `C_hydra_exp2_10239_minus_1001_by_genelength.csv` |
| τ = 0.0339, I² = 0.79; 53/140 files move > 0.05 | — | ARTIFACT | `C_hydra_increasing_context_100k_summary.csv` |
| Margins shift down at 10 kb (−0.212 / −0.167) | 8–12 % sign flips | **RECOMPUTED** | `margin_changes.csv` |
| Array 24940365 = 140/140 COMPLETED, 8.64 GPU-h | 1.53 Gnt encoded | ARTIFACT | `logs/`; `sacct_all.txt` |
| **The 8-RBP pilot (contradicted)** | 0.5094/0.5185/0.4893/0.4808/0.4848 | **PROSE-ONLY** | `CORAL_failure.md` §10.3 — **no table on disk** |

---

## 4 · Thread T4 — linear probing

**Primary artifacts:** `ROOT/linear_probing/{sites,summary,summary_all63,motifs,extension,results}/`.
`summary_all63/auroc_per_rbp.csv` is definitive.

| Finding | Value | Class | Evidence |
|---|---|---|---|
| 630 probes, all converged | 10 sets × 63 RBPs | ARTIFACT | `linear_probing/summary_all63/probes.csv`; `E_probe_per_rbp.csv` (631 rows) |
| Mean AUROC by feature set | RNA-FM target 0.7902 … 4-mer 0.7217 | ARTIFACT | `E_probe_auroc_mean.csv`; `E_probe_auroc_wide.csv` |
| `target − one-hot` +0.0351/+0.0314/+0.0275, Holm p ≤ 2e-12 | 62/62/57 of 63 | ARTIFACT | `E_probe_contrasts.csv` (33 rows); `E_probe_contrasts_per_rbp.csv` (2,017) |
| `mean − one-hot` Holm p = 1.000 | −0.001…+0.004 | ARTIFACT | `E_probe_contrasts.csv` |
| DNABERT-2 below one-hot, better in 17/63 (corrected 2026-12-16; "0/63" was the encoder-vs-encoder count) | −0.0129 / −0.0142 | ARTIFACT | same |
| 15 → 48 replication: 29/32 signs hold | — | ARTIFACT | `E_probe_contrasts_by_subset.csv` (65 rows) |
| Leakage control: 11,355 removed (2.20 %), Δ −0.0002…−0.0013 | 63/63 counts reproduce | ARTIFACT | `E_probe_leakage.csv`; `E_probe_leakage_removed_windows.csv` |
| Dataset 5,190,065 windows, exactly 50/50 | 119 dropped | ARTIFACT | `E_sites_report_all63.csv` (190); `E_sites_balance_all63.csv` (379) |
| Variance split RBP 82.35 % / set 12.93 % / resid 4.73 % | — | RECOMPUTED | reproduces `docs/PROBING.md` |
| GC-richer positives in 60/63, +0.045 mean | — | ARTIFACT | `linear_probing/motifs/enrichment.csv`; `E_motifs_rbps.csv` |
| GGGG enriched in 61/63; UAUA depleted in 63/63; GCAUG below GC-rich 4-mers | — | ARTIFACT | `E_motifs_shared_kmers.csv` (257); `E_motifs_top_kmers.csv` (316) |
| H1 ρ 0.62/0.73/0.71; partial 0.52/0.68/0.65 | — | **RECOMPUTED** | `motif_predictability.ipynb` has **zero saved outputs**; auditor reproduced all values exactly → `E_motif_rbps.csv` |
| H2 top-1-share ρ −0.56/−0.34 (wrong sign) | — | RECOMPUTED | same |
| Raw motif strength vs GC shift ρ 0.894 | one-hot 0.70 → 0.38 | RECOMPUTED | same |
| DNABERT-2 target token spans 5.74 nt (median 6, max 32) | — | **RECOMPUTED** | auditor; never analysed by the project |
| Cost 12.4 GPU-h + 7.37 CPU-h, 5,056 fits | 1,328 log files | ARTIFACT | `logs/`; `sacct_all.txt` |
| C grid, selection on val AUROC, test scored once | 5/630 picked C = 10³–10⁴ | ARTIFACT | `linear_probing/probe.py`; `E_probe_fits.csv` |

---

## 5 · Thread T5 — MuSIC (EXTERNAL)

| Finding | Value | Class | Evidence |
|---|---|---|---|
| `joint63_centre` test AUROC | **0.7631**, 515,398 windows, 63/63 RBPs | EXTERNAL ARTIFACT | `COLLAB_B/results/music_201_b/joint63_centre/heldout_scores.json`; `H_music_per_rbp.csv` (631 rows) |
| **Permuted-protein control** | **0.76358 vs 0.76307 real**; control better for 31/63 | **EXTERNAL ARTIFACT** | same `heldout_scores.json` (`identity_control` variant) |
| `joint63_finetune` gpool test | 0.6809 real vs 0.6645 permuted | EXTERNAL ARTIFACT | `COLLAB_B/results/music_joint/joint63_finetune/heldout_scores.json` |
| `joint63_centre_20k` | val 0.7707, **no test score** | EXTERNAL ARTIFACT | `COLLAB_B/results/music_201_b/joint63_centre_20k/` |
| Upstream recipe reproduced at 0.6615, one RBP < 0.5 | — | EXTERNAL | `G3_mean_auroc_by_experiment.csv` |
| MuSIC − CORAL +0.1878…+0.2267, Spearman −0.017…−0.089 | — | RECOMPUTED | `G3_per_rbp_auroc_wide.csv` |
| Architecture 13.5 M params, RiNALMo-giga + RNAfold + ProtT5 | seed 0 | EXTERNAL ARTIFACT | `COLLAB_B/` configs; the MuSIC working note |
| Split-leakage bug: AGGF1 831/910/130, 42/63 affected | fixed | EXTERNAL | the MuSIC working note |
| 872,088 vs 515,398 test windows | **unexplained** | — | `docs/HANDOFF.md` vs `heldout_scores.json` |

---

## 6 · Thread T6 — collaborator C's probe suite (EXTERNAL, discovered by this audit)

| Finding | Value | Class | Evidence |
|---|---|---|---|
| Full sweep | 212,887 rows, 137 RBPs, 4 studies, 5 encoders, 3 probes, 11 contexts, 33 layers | EXTERNAL ARTIFACT | `COLLAB_C/rbpkit/datasets/*/*/probes/*/metrics.csv` → the consolidated sweep CSV (not tracked, 54 MB) |
| **Context +0.0925 [+0.0817, +0.1032], 45/45 RBPs, p = 5.7e-14** | 0.6694 → 0.7619 | **RECOMPUTED** | the `J2_*_context_{per_rbp_valselected,summary,contrasts}.csv` trio in `_notes/data/` |
| Layer profile: 0.674 (L0) → 0.730 (L16–17), flat after | 33 layers | **RECOMPUTED** | auditor from the same sweep |
| **Sequence-only control matches/beats the LM** | TIA1 0.7877 vs 0.7817; TIAL1 0.8069 vs 0.8073 | **EXTERNAL ARTIFACT** | `COLLAB_C/.../probes/{logistic,mlp}/confounders/`; the probe-suite working note §8 |
| Annotation/position features alone near chance | 0.5515 / 0.5380 | EXTERNAL ARTIFACT | same |
| `allRegions150k` up to 0.9239 at ±15 nt | 17 RBPs, with ECE/NLL | EXTERNAL ARTIFACT | `G3_experiment_index.csv` group `legacy_rna_embedding_probes_allRegions150k` |
| `split_by: "gene"` in 88/88 reports | — | RECOMPUTED | `COLLAB_C/.../rep*_report.json` |
| TCGA LUAD: IGF2BP1 ρ = −0.274, q = 0.031 | orphan analysis | EXTERNAL ARTIFACT | `G3_experiment_index.csv` group `Coral_LUAD_analysis_table` |
| Competitor AUROCs: ZHMolGraph 0.92, IPMiner 0.88, NPI-GNN 0.84, SeqMG 0.69 | | PUBLISHED | `ROOT/Models/Coral/README.md` |

---

## 7 · Failure-analysis findings (T7)

| Finding | Value | Class | Evidence |
|---|---|---|---|
| 3,845,390 within-cell pairs; κ 0.16–0.49 | — | ARTIFACT | `pairs/`; `D_failure_pairs_experiments.csv` (141) |
| all-wrong 0.262 vs 0.143 expected; all-right 0.234 vs 0.116; q = 1.9e-17 | — | ARTIFACT | `D_failure_pairs_category_contrasts.csv` (199) |
| `rna_native_only` excess +0.002, q = 0.98 | — | ARTIFACT | same |
| Grouped CV 0.513 → 0.646 → 0.649 | deviance ≤ 0.049 | ARTIFACT | `D_failure_pairs_model_cv.csv` |
| `dust_diff` first split of every depth-3 tree | — | ARTIFACT | `D_failure_pairs_tree_leaves.csv` (25) |
| **`cpg_oe` omitted from `pairs.model.continuous`; refit makes it the largest term (OR 2.2/1.6/1.9)** | absorbs 5′UTR + coverage effects | **PROSE-ONLY (refit script deleted)** | `conf/failure_analysis.yaml`; `_notes/D_failure.md` §11 D5. **`D_failure_pairs_model_coefficients.csv` (197 rows) is the mis-specified model** |
| 5′UTR 0.62–0.68 vs intron 0.46–0.49 | — | ARTIFACT | `features/`; `D_failure_features_subsets_summary.csv` (41) |
| CORAL labels predictable from protein (LOO 0.615) not RNA (0.362) | max degree 1,759 | ARTIFACT | `D_failure_similarity_training_*.csv` |
| Protein prior +0.19…+0.33, ρ +0.69…+0.73; ΔAUROC −0.035…+0.027 | frozen DNABERT-2 −0.037 [−0.061, −0.014] | ARTIFACT | `D_failure_pairs_protein_level.csv` (121) |
| η²(RBP) 0.413 vs η²(gene) 0.065; ρ(logit, GC) 0.019 | — | ARTIFACT | `CORAL_failure.md` §8.5; `I_rbp_level_table.csv` |
| Protein-swap: diagonal 0.519 vs off-diagonal 0.529, correct best 1/8 | | **PROSE-ONLY** | `CORAL_failure.md` §10.3 (E4b) |
| Protein length vs AUROC null, all \|ρ\| ≤ 0.19 | n = 98 | **RECOMPUTED** | auditor; computed nowhere in the project |
| Statistics: Poisson bootstrap 1,000 reps, seed 20261212, shared weight matrix | | ARTIFACT | `src/failure_analysis/metrics.py` |
| 57 failed array tasks = the 57 RBPs with no MEME motif | `features.py:432`; fixed `:144` | ARTIFACT | `logs/rrb-failure-features-*`; `sacct_all.txt` |
| `unify/metadata.json` `checks_failed: 1` | 14 missing sites | ARTIFACT | `unify/metadata.json`; `D_failure_unify_checks.csv` (103) |

---

## 8 · PROSE-ONLY results — the complete list

**These have no artifact. Every one is flagged in `MISSING_INFORMATION.md` §1.**

| Result | Numbers | Only source |
|---|---|---|
| **Supervised sequence baselines** | GC 0.5900, mono 0.6479, 4-mer 0.6803, 3-mer 0.6820, **positional one-hot 0.7089 (98/98)**, centre base 0.5001, HNRNPM 0.866 | `CORAL_failure.md` §1.5; attributed at `:1618-1620` to job `rrb-coral-diag2` (24767153, confirmed in `sacct_all.txt`, **no log anywhere**) |
| **Composition-balanced re-evaluation** | 0.472–0.500 → **0.494–0.520**; inverted RBPs 17 → 12 → 2; RiNALMo +0.038, RNA-FM +0.028; best 0.520 [0.516, 0.525]; cross-cell-line Spearman 0.63–0.87 → 0.12–0.66 | `docs/HANDOFF.md` 2026-12-13 14:41 (method recorded in full) |
| **Out-of-sample composition model** | **0.669 / 0.714** over 98 RBPs; **0.695 / 0.736** on MuSIC's 63 vs MuSIC's 0.681; Spearman 0.77 (p = 1e-13); higher in 62/63 | same entry |
| RBP homology vs score (BLAST all-vs-all) | family cohesion tests | `docs/HANDOFF.md` 2026-12-13 11:45 (B) — the project itself records the files *"were scratch only and are gone"* (2026-12-15 16:21) |
| Per-RBP ranking / training prior | ρ +0.69…+0.73 | `docs/HANDOFF.md` 2026-12-13 11:45 (A) |
| RBP covariate table | ρ 0.83 (4-mer spread), 0.58 (GC shift), 0.88 between; HNRNPC 0.833 no GC shift; QKI 54/63 | `docs/HANDOFF.md` 2026-12-14 16:27 |
| Day-one hand verification | 996/996; 67,126 windows 0 mismatches | `docs/HANDOFF.md` 2026-12-03/04 |
| P5 `cpg_oe` refit | OR 2.2/1.6/1.9 | `_notes/D_failure.md` §11 D5 |
| GC-as-score 0.618 HepG2 / 0.556 K562 | 60/63 and 68/77 above 0.5 | `docs/HANDOFF.md` Open questions — **and confirmed absent from `ALL_RESULTS.csv`** |
| 8-RBP context pilot | 0.5094/0.5185/0.4893/0.4808/0.4848 | `CORAL_failure.md` §10.3 — **contradicted by the full run** |
| BLAST masked-vs-unmasked pilot | 13 vs **287,083** alignments (job `rrb-unmasked-pilot-24970743`) | `docs/HANDOFF.md` Open questions |

---

## 9 · Narrative and audit sources

| Source | Size | What it is |
|---|---|---|
| `REPO/docs/HANDOFF.md` | 4,042 lines / 782 KB, 282 entries, newest-first | **The project's real scientific record.** Records every question, decision, change, job and issue from 2026-11-30 18:19 to 2026-12-15 20:06, with the user's own words and the options not taken |
| `REPO/CORAL_failure.md` | 1,626 lines, untracked | The 2026-12-10 diagnostic, with its own evidence grades |
| `REPO/docs/FAILURE_ANALYSIS.md` | 814 lines | The P1–P5 pipeline |
| `REPO/docs/HYDRARNA_CONTEXT_REPORT.md` | 466 lines | The context experiments (every headline number reproduced exactly by this audit) |
| `SIBLING/PROJECT_SCIENTIFIC_HANDOVER.md` | ~1,320 lines, 133 KB, dated 2026-12-13 | A **prior audit** of this project. **Coverage ends 2026-12-13**, so it excludes the probing study, the motif analysis, the extension probe, P5 and part of the composition work. **Its measurements are valid; its gap list is stale and must not be repeated** |
| `SIBLING/ALL_RESULTS.csv` | 42 MB, 43,887 rows, 26 columns | The prior audit's consolidated table. **202 rows are `record_origin = "auditor: transcribed from report"` with no result file on disk** — covering the entire E4 battery, all eight supervised baselines, the L201 audit table and the dataset-audit statistics |
| `REPO/outputs/release_audit/audit_notes.md` | 116 lines, written 2026-12-15 20:06 | A concurrent peer session's 8-agent code audit (2 stopped by safeguards) |
| `SIBLING/performance_heterogeneity_analysis/` | 13 scripts, T1–T11, 8 figures | **Incomplete — script 09 failed** (`logs/09_master.log` is 0 bytes; `REPORT.md`, `MASTER_TABLE_hypotheses.csv`, `T12_partial_correlations.csv` all absent) |

---

## 10 · This audit's own outputs

### Deliverables (`REPO/research_audit/`)

| File | Contents |
|---|---|
| `FULL_RESEARCH_REPORT.md` | the complete self-contained report |
| `EXPERIMENT_INVENTORY.md` | 53 experiments, full structure each, with a completeness reconciliation |
| `RESULTS_MASTER.csv` | 827 rows — one per (experiment, condition, metric), 8 threads, with `provenance` and `comparability_note` |
| `PER_RBP_RESULTS.csv` | 15,514 rows × 21 cols — per-RBP results across 6 threads |
| `PER_RBP_RESULTS_collab_c_full_sweep.csv` | 212,887 rows — collaborator C's probe suite in full. **Not tracked** (54 MB) |
| `METHODOLOGY.md` | datasets, preprocessing, models, training, evaluation |
| `SCIENTIFIC_FINDINGS.md` | synthesis + the 13-row defensible-conclusions table |
| `EVIDENCE_INDEX.md` | this file |
| `MISSING_INFORMATION.md` | gaps, discrepancies, unexecuted experiments |

### Working notes (`REPO/research_audit/_notes/`, ~10,500 lines + 121 CSVs)

| File | Lines | Area |
|---|---|---|
| `A_data.md` | 1,408 | datasets and preprocessing |
| `B_coral.md` | 1,236 | CORAL variants, training curves, parity, leakage |
| `C_hydrarna.md` | 1,128 | HydraRNA and the context experiments |
| `D_failure.md` | 1,550 | the failure-analysis pipeline, §0–§14 |
| `E_probing.md` | 1,329 | linear probing |
| `F_proteins_infra.md` | ~600 | proteins, MuSIC inputs, environments, reproducibility |
| `G1_handoff_digest.md` | 3,543 | all 282 HANDOFF entries, forward chronological |
| `G1b_chronology_synthesis.md` | ~330 | phase timeline, question evolution, scratchpad losses |
| `G2_open_questions_verbatim.md` | 90 | the project's own Open questions, verbatim |
| `G3_prior_handover.md` | 1,322 | the prior audit, verified against `ALL_RESULTS.csv` |
| the three `H_sub_*.md` notes | ~1,100 | vendored clones, MuSIC, the probe suite |
| `I_heterogeneity_analysis.md` | 440 | the sibling heterogeneity analysis |
| `J_independent_recomputation.md` | 275 | the auditor's recomputation |

### Reproducible scripts (`_notes/data/`)

`recompute_auroc.py`, `recompute2.py`, `recompute3.py` (the benchmark recomputation),
`build_per_rbp.py`, `build_master.py` (the two consolidated CSVs). All run with
`REPO/.pixi/envs/default/bin/python`.

### How to verify the central claim in one command

```bash
cd <repository root>
.pixi/envs/default/bin/python -I appendix/research_audit/_notes/data/recompute_auroc.py
# expect: 0.4722 0.4819 0.4793 0.4873 0.4962 0.4997 0.4777 0.4732
```

---

## 11 · Compute record

**RECOMPUTED** from `sacct` for the author's account, 2026-11-30 → 2026-12-15 →
`_notes/data/sacct_all.txt` (2,689 lines).

**Totals: 2,688 jobs, 85.5 wall-hours, 275.9 CPU core-hours, 36.2 GPU-hours.**

| Job family | Tasks | Notes |
|---|---|---|
| `rrb-lp-ext-probe` | 480 | all COMPLETED |
| `rrb-failure-features` | 434 | **+57 FAILED** (`KeyError: 'motif_site_max'`), fixed and rerun |
| `rrb-failure-baseline` | 294 | |
| `rrb-failure-similarity-sites` | 294 | +2 FAILED |
| `rrb-unify-predictions` | 196 | |
| `rrb-failure-site-features-rbps` | 196 | |
| `rrb-lp-probe` | 150 | |
| `rrb-hydra-rna-context` | 143 | +2 FAILED, +2 CANCELLED |
| `rrb-coral-rna-fm-context` | 139 | +2 CANCELLED |
| `rrb-failure-similarity-search` | 100 | |
| `rrb-failure-pairs` | 98 | |

**One-off jobs whose logs are absent from `logs/`** — all 2026-12-10, 20 s to 9 min:
`rrb-coral-diag` (24767018), `diag2` (**24767153 — the supervised baselines**), `gpudiag` (24767257),
`diag3` (24767407), `coral-genome` (24767656), `coral-gff` (24767692 FAILED / 24767703 COMPLETED),
`coral-perrbp` (24767741), `coral-negaudit` (24768080). Also `rrb-hydra-nan-debug`, `rrb-p2-timing`,
`rrb-unmasked-pilot` (24970743), `rrb-coral-rna-fm-context-bf16`, `coral-predict-1596val`,
`coral-eclip-metrics`.

---

## 12 · Figures and tables

**247 figures** on disk (PNG/PDF/SVG, excluding `.pixi` and vendored-model assets), inventoried in
`_notes/data/FIGURE_INVENTORY.txt`:

| Location | Count |
|---|---|
| `failure_analysis/features` | 72 |
| `linear_probing/motifs/positional` | 63 |
| `failure_analysis/baseline` | 36 |
| `performance_heterogeneity_analysis/figures` | 16 (8 × PNG + PDF) |
| `failure_analysis/pairs` | 12 |
| `failure_analysis/similarity` | 10 |
| `coral_hydra_rna/context` | 8 |
| `coral_rna_fm/context` | 8 |
| `linear_probing/summary` + `summary_all63` | 10 |
| `linear_probing/motifs` | 2 |
| `CORAL/results/eclip_l201_attention_localization` | 2 |

**Tables:** T1–T11 (+ T4b, T8b, T8c) in `performance_heterogeneity_analysis/tables/`;
**T12 is absent** (script 09 failed). `CORAL_failure.md` §8.7 records its own figures as
**"Not produced."**

---

## 13 · Evidence for the final completeness pass (2026-12-15, late)

| Finding | Class | Artifact / command |
|---|---|---|
| `rbpkit` is versioned upstream (HEAD `e93aef9`, 25 commits, single author) | ARTIFACT | `git -C <author's rbpkit clone> log --oneline -1`; `git remote -v` → `github.com/AI-for-RNA-Biology/rbpkit` |
| The building working copy has no `.git` | ARTIFACT | `ls -d COLLAB_A/code/rbpkit/.git` → absent |
| All reports record `git_commit: null` | ARTIFACT | `clip_processed/*/*/rep1_report.json` → `run.git_commit = None`, `run.rbpkit_version = '0.1.0'` |
| HydraRNA backbone 48,688 / 200,000 updates, validation disabled | **RECOMPUTED** | `Models/HydraRNA/weights/HydraRNA_model.pt` — pickle opcode scan: `num_updates → 48688`, `max_update → 200000`, `disable_validation → True`, `best → None` |
| Homologue leakage 851/2,828 test genes; 4,384/12,736 links cross | ARTIFACT | `clip_processed/eCLIP_K562/RBFOX2/rep1_report.json` → `split_leakage` block |
| `split_by: homology` exists and was never used | ARTIFACT | the author's `rbpkit` clone, `src/rbpkit/kit.py:872-875`, `:2091-2092`; all reports record `split_by: gene` |
| Negatives drawn only within genes carrying a positive | ARTIFACT | `rbpkit/src/rbpkit/kit.py` — "a within-gene binding task" |
| 161 GB of attention profiles at five lengths, 98 RBPs each; only L201 analysed | ARTIFACT | `CORAL/results/eclip_l{101,201,401,801,1001}_test_attention_profiles/` (28/30/31/35/37 GB) vs the single analysis in `eclip_l201_attention_localization/` |
| ESM-2 t33 650M embeddings are a dead input | ARTIFACT | `protein_embedding_esm2raw/esm2_t33_650M/run.json` (2026-11-28, 111 proteins, 1280-d); referenced by `conf/paths/default.yaml` but by no experiment |
| `luad_analysis` / `RBD_analysis` are upstream content | ARTIFACT | `git -C Models/Coral log --oneline -1 -- analyses/` → tracked at `2ad656c` |
| MuSIC input windows produced by a collaborator; test files untouched | ARTIFACT | `COLLAB_B/sequences_window_sets/README.md:19-27` |
| `group_column: null` for CSTF2/CSTF2T | **UNVERIFIED — not a finding** | field absent from all 160 `clip_processed/*/*/rep1_report.json` checked |

**Area-H working notes** (collaborator and external trees): `_notes/H_external_repos.md` (72 KB
master) plus one `H_sub_*.md` per tree, and in `_notes/data/`: the probe-suite CSV (212,887
rows), `H_legacy_allRegions150k_probes.csv` (2,071), `H_music_per_rbp.csv` (630),
`H_coral_{folds,rbd,project_rbp_overlap}.csv` and collaborator A's two CORAL tables
(frozen-encoder training curves, eCLIP aggregate by run).

> `_notes/` is **not tracked**. Its file names were changed to role labels on 2026-12-16, but
> the notes' own text still quotes cluster accounts and absolute paths: read it before that tree
> is ever published.
