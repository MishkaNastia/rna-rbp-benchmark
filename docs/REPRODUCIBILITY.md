# Reproducibility

What each experiment is, how it was run, what it wrote, and what is missing for an exact
rerun. `<root>` is `$RNA_BENCHMARK_ROOT` (see `conf/paths/default.yaml`); `<scratch>` is
`$RNA_BENCHMARK_SCRATCH`, which the cluster deletes after 30 days.

## Three levels of reproduction

| level | what you need | what you get |
|---|---|---|
| 1. The four figures | this repository and the pixi environment — **nothing else** | `python scripts/make_figures.py figures.stage=plot` redraws all five PNGs (the four figures and `fig2_linear_probing_vs_onehot.png`) from the tracked CSVs beside them |
| 1b. The CSVs behind them | level 1, plus the saved outputs under `<root>/results` and `<root>/linear_probing` | `figures.stage=collect` rebuilds `figures/*.csv` from the saved results |
| 2. Evaluation from trained checkpoints | level 1b, plus the model environments (`envs/`), the pretrained weights (`scripts/download_pretrained_weights.sh`) and our checkpoint (`scripts/download_trained_weights.sh`) | the reported metrics, recomputed from the checkpoints |
| 3. Everything from scratch | level 2, plus the eCLIP input tables, which this repository does **not** distribute and which were produced by the private `rbpkit` (see the README) | the whole pipeline, subject to the gaps listed below |

Level 1 is the only level that needs nothing but this repository: no storage root, no cluster,
no GPU, no downloads. Level 3 cannot be completed by an external reader today: the input tables
are not public.

## What is verified, and what is only documented

A reader should know which of these paths has actually been run end to end here, and which is
written from the record of an earlier run.

| path | status |
|---|---|
| `figures.stage=plot` — CSVs → the four PNGs | **run, repeatedly.** This is how the committed PNGs were made |
| `figures.stage=collect` — saved results → the CSVs | **run**, and its nine CSVs are the ones committed |
| `figures.stage=check` — every CSV against its source table | **run** (2026-12-16): 38,588 values compared, 0 mismatches |
| `pixi run check` (ruff + pytest) | **run after the restructuring** (2026-12-16 16:50): ruff clean, 671 passed, 4 skipped, 53 deselected. The first run after the moves failed 28 tests; see "After the 2026-12-16 restructuring" |
| `prepare_sequences` / `verify_sequences` | run many times; L201 was independently re-derived (996/996 checks) |
| the CORAL, RNA-FM and HydraRNA training and inference jobs | run on the cluster when the results were produced; **not re-run since the restructuring**, and three of the four arms are a collaborator's |
| the probing pipeline, steps 1–5 | run; step 5 was re-run on 2026-12-16 over the five retained feature sets |
| `scripts/upload_trained_weights.sh` | **never run with `--upload`.** Its dry run is the only path exercised |
| `scripts/download_trained_weights.sh` | **never completed**: the Hugging Face repository does not exist yet, so the script stops by design |

### After the 2026-12-16 restructuring

The restructuring moved packages (`src/heterogeneity` → `appendix/heterogeneity`,
`appendix/report.py` → `src/probing/report.py`), added `src/figures/` and rewrote import lines.
The machine then hit its process limit (`fork: Resource temporarily unavailable`), so the checks
below were deferred. They were run once it recovered, at 16:50 on 2026-12-16, and four problems
the moves had introduced were found and fixed:

| check | result |
|---|---|
| `pixi run check` | 28 failures at first — one stale import in `tests/probing/test_report.py` that broke collection of the whole suite, one in `appendix/motifs/tests/` (the module became a package), and 16 in `appendix/heterogeneity/tests/` (the task config needs `config_dir=CONF_DIR`). After the fixes: ruff clean, 671 passed |
| `--cfg job --resolve` on each entry point | 17 of 18 resolved; `appendix/heterogeneity/scripts/heterogeneity.py` could not find the shared `fold/` group until `hydra.searchpath: [file://conf]` was added to its config, as `failure_analysis.yaml` already had |
| `grep -rn "appendix" src conf scripts tests figures` | no import of appendix code anywhere in the pipeline. The hits are comments, one docstring example, and the storage folder literally named `linear_probing/appendix/` |
| `python scripts/make_figures.py` end to end | both stages ran; the nine CSVs have the same row counts and the same values as before, and the four PNGs re-render. Figure 4 was re-rendered after its cosmetic edit and inspected |

That list is now closed. The last item, a **scripted, number-by-number** comparison of the four
figure CSVs against the tables they were collected from, became a stage of the figures task:

```bash
python scripts/make_figures.py figures.stage=check    # needs RNA_BENCHMARK_ROOT
```

It reads each tracked CSV and each source table again, joins them on their keys and compares
every cell (relative tolerance 1e-12, two missing values count as equal). Run on 2026-12-16:
**38,588 values compared, 0 mismatches** — 664 for figure 1, 5,263 for figure 2, 23,223 for
figure 3, 9,438 for figure 4. It also checks that every published row found a source row, so a
dropped or duplicated row is caught as well as a changed number. The stage was itself tested by
perturbing one value in two of the CSVs by 1e-9 and 0.5: both were reported and the run failed.

## The experiments

Columns: what the stage answers, its config, the command, and what it writes. Every command is
run from the repository root. `pixi run -- <cmd>` uses the project (CPU) environment; a stage
marked with an environment name needs that conda environment from `envs/`.

### A. The benchmark dataset

| | |
|---|---|
| **A1 prepare** | Cut fixed-length windows around every eCLIP crosslink site and its matched negatives. |
| config | `conf/prepare.yaml`, `conf/data/default.yaml`, `conf/paths/default.yaml` |
| command | `python scripts/prepare_sequences.py data.length=201` (also 101, 401, 801, 1001); cluster: `sbatch scripts/slurm/prepare_sequences.sbatch data.length=201` |
| inputs | `paths.clip_dir` — the per-RBP tables written by `rbpkit` (not distributed) |
| output | `<root>/sequences/L<length>/<split>/`, reports in `<root>/sequences/reports/L<length>/` |
| scale | 98 RBPs × 5 lengths, 1,170,024 sites at L201 |
| **A2 verify** | Re-derive a prepared set from the genome with independent code, as a check. |
| config | `conf/verify.yaml` |
| command | `python scripts/verify_sequences.py data.length=201`; cluster: `sbatch scripts/slurm/verify_sequences.sbatch` |
| note | `src/verify/` is a deliberate second implementation of `src/data/` and shares no code with it. Run for L201 only. |
| **A3 proteins** | Build the RBP protein registry and sequences. |
| config | `conf/proteins.yaml` (`manifest_dir` has no default; pass it) |
| command | `python scripts/prepare_proteins.py proteins.manifest_dir=<dir>` |
| output | `<root>/protein_embedding_esm2raw/`, registry under `metadata/rbp_registry/` |
| docs | `docs/INPUT_REGISTRY.md` |

### B. The released CORAL model on eCLIP

| | |
|---|---|
| **B1** | Does the published CORAL model (DNABERT-2 + LoRA, `coral-epoch-9`) separate crosslink sites from matched negatives? |
| config | `conf/coral.yaml` |
| command (per RBP) | `python scripts/predict_coral.py predict.rbp=QKI`; cluster: `sbatch scripts/slurm/predict_coral.sbatch QKI` |
| environment | `coral` |
| weights | CORAL commit `2ad656c8` + its released `coral-epoch-9` adapter; see `docs/WEIGHTS.md` |
| output | `<root>/predictions/.../<RBP>/part-*.parquet` with `interaction_probability`, `prediction` and the two attention profiles |
| result | macro-RBP AUROC 0.4821, pooled 0.4874, macro-F1 0.4118 over the 1,170,024 L201 test windows — at or below chance |
| report | `appendix/failure_analysis/docs/CORAL_FAILURE.md` |
| caveat | The scored files on disk were produced by a collaborator. Our port reproduces their QKI scores to within 5e-9 in probability (`pytest -m coral tests/test_coral_predict.py`), so section 5 of `docs/CORAL.md` can regenerate them. |

### C. Frozen-encoder CORAL heads on CORAL's own data

| | |
|---|---|
| **C1 RNA-FM** | Does CORAL's interaction head work on a frozen RNA-FM encoder? |
| config | `conf/coral_rna_fm.yaml`, `conf/fold/coral_componentwise_256.yaml` |
| command | `PYTHONPATH=. python scripts/train_coral_rna_fm.py`; evaluate: `PYTHONPATH=. python scripts/evaluate_coral_rna_fm.py`; cluster: `sbatch scripts/slurm/train_coral_rna_fm.sbatch` |
| environment | `coral-rna-fm` |
| data | CORAL fold `componentwise_splits_60_80` / 256: 24,100 train and 3,744 validation pairs |
| trained parts | RNA and protein projections, 2 cross-attention layers, pooler, classifier; encoders frozen |
| protocol | 10 epochs, batch 1 pair, lr 1e-5, 5 % linear warm-up, AdamW, BCE on the pooled logit margin, RNA tiled into 1,001-nt windows (stride 500) and pooled with a normalized log-sum-exp |
| result | best validation accuracy 0.8032, F1 0.8198, MCC 0.6170 (epoch 4) |
| caveat | Those numbers and that checkpoint are a collaborator's run, not ours; our port is checked against it but our own training of this arm was never run. The frozen DNABERT-2 and RiNALMo-mega arms are theirs as well and their code is not in this repository. |
| **C2 HydraRNA** | The same head on a frozen HydraRNA encoder, which reads a whole RNA in one pass, so there are no windows and no pooling. |
| config | `conf/coral_hydra_rna.yaml` (same `conf/fold/` group as C1, so the protocols cannot drift; `tests/test_coral_hydra_rna.py` asserts every shared setting) |
| command | `sbatch scripts/slurm/train_coral_hydra_rna.sbatch` (h100); states cache: `sbatch scripts/slurm/cache_hydra_rna_states.sbatch` |
| environment | `coral-hydra-rna` (Python 3.9) for the encoder cache, `coral-rna-fm` for training |
| protocol | identical to C1 (10 epochs, batch 1, lr 1e-5, warm-up 0.05, seed 42) |
| result | best epoch 3: validation accuracy 0.7543, F1 0.7758, MCC 0.5182; later epochs overfit |
| checkpoint | `epoch-3.pt`, sha256 `d68663a3…`; `scripts/download_trained_weights.sh` |
| docs | `docs/HYDRARNA.md` |

### D. How much context does the encoder need?

| | |
|---|---|
| **D1 RNA-FM context** | Does scoring a 201-nt site inside a 1,001-nt encoding change the prediction? |
| config | `conf/coral_rna_fm_context.yaml` |
| command | `PYTHONPATH=. python scripts/predict_coral_rna_fm_context.py`, then `python scripts/compare_coral_rna_fm_context.py` |
| result | mean change −0.00004 (95 % CI −0.0061 to +0.0061): no effect |
| caveat | Not reported in the paper; the run used a code snapshot that is not in the repository. |
| **D2/D3 HydraRNA context** | The same question for the full-length HydraRNA variant, over five window lengths. |
| config | `conf/coral_hydra_rna_context.yaml` |
| command | `sbatch scripts/slurm/hydra_rna_context.sbatch full_length` (Experiment 1), then the array form for Experiment 2; comparison: `python scripts/compare_coral_hydra_rna_context.py` |
| report | `docs/HYDRARNA_CONTEXT_REPORT.md` |
| caveat | The per-site table of Experiment 2 lives on `<scratch>` and is deleted 30 days after the run. |

### E. Why does the released model fail? (failure-mode analysis)

Five stages, each an array job over the 98 RBPs followed by a combine job. All stages share
`appendix/failure_analysis/conf/failure_analysis.yaml` and the pixi environment; each writes `report.md` next to its
tables under `<root>/results/failure_analysis/`.

| stage | question | commands |
|---|---|---|
| P1 unify | Join every CORAL run's scores to the prepared sites. | `sbatch appendix/failure_analysis/slurm/unify_predictions.sbatch` then `sbatch --dependency=afterok:<id> appendix/failure_analysis/slurm/unify_predictions_combine.sbatch` |
| P2 baseline | Per-RBP metrics, concordance between runs, gene-bootstrap intervals. | `sbatch appendix/failure_analysis/slurm/failure_baseline.sbatch` then `..._combine.sbatch` |
| P3 similarity | Do train–evaluation sequence and protein similarity explain the errors? | `..._similarity_prepare`, `..._similarity_search` (array over chunks), `..._similarity_sites` (array 0-97), `..._similarity_combine` |
| P4 site features | Length, context, composition, motif and crosslink features by error class. | `..._site_features_prepare`, `..._site_features_rbps` (array 0-97), `failure_features.sbatch` + `..._combine` |
| P5 pairs | The encoders on matched positive/negative pairs: agreement, categories, pair models. | `failure_pairs.sbatch` (array) then `failure_pairs_combine.sbatch` |

**Provenance lock.** `appendix/failure_analysis/__init__.py` hashes the bytes of `baseline.py`,
`metrics.py` and `unify.py` at import and stamps the hash into every per-RBP result; `features.py`
and `pairs.py` additionally hash themselves. A combine step refuses results whose stamp does not
match the code it is running. This is why those five files are **not** simplified: editing them
would invalidate the per-RBP results on disk and force the whole array to be rerun. Everything
else in `appendix/failure_analysis/` is free of the stamp and has been cleaned.

**The move to the appendix (2026-12-16).** Moving the package from `src/failure_analysis/` to
`appendix/failure_analysis/` changed its own name in the import lines of the stamped files, not
their logic. P2's hash maps the package's new name and README path back to the old ones before
hashing (`_NAMES_HASHED_AS` in `appendix/failure_analysis/__init__.py`), so it still equals the
stamp on disk (`a5d38a05...`, checked) and notebook 05's provenance check passes. `features.py`
and `pairs.py` hash their own file directly, so their per-RBP stamps no longer match: the results
on disk stay valid and the combined reports are unaffected, but rerunning the features or pairs
combine step needs its per-RBP array rerun first (1-2 min and under 1 min per task).

### F. Linear probing of frozen encoders

| | |
|---|---|
| question | Do frozen final-layer embeddings separate crosslink sites from matched negatives in a linear probe, compared with a positional one-hot baseline? |
| config | `conf/probing/*.yaml`, including `report.yaml` for the evaluation (read with PyYAML, not Hydra, because the HydraRNA environment is Python 3.9) |
| commands | see `docs/PROBING.md`; the motif follow-up is in `appendix/README.md` |
| scale | 63 HepG2 RBPs × 5 feature sets = 315 probes, all converged (the four mean-pooled sets and the 4-mer baseline were dropped on 2026-12-16; their 315 probe folders are kept under `<root>/linear_probing/_dropped/`) |
| result | RNA-FM site vector 0.790 mean test AUROC, one-hot 0.755, DNABERT-2 0.742 (full table in `docs/PROBING.md` and `figures/fig2_linear_probing_summary.csv`) |
| output | probes: `<root>/linear_probing/{results,extension/results}/`; their evaluation: `<root>/linear_probing/appendix/summary_all63/report.md` and its tables and figures |
| caveat | The fitted probes are not saved, only their predictions, metrics and the C sweep; a probe is reproduced by refitting from the saved embeddings (minutes on CPU). The embeddings themselves (~122 GB) are on `<scratch>`. |

### G. The figures

| | |
|---|---|
| question | Do the four figures of the paper follow from the saved results, on a CPU, without the cluster? |
| config | `conf/figures.yaml` |
| commands | `python scripts/make_figures.py` (both stages); `figures.stage=plot` for the CSV → PNG step alone; `figures.only=[n]` for one figure |
| inputs | `figures/data/coral_validation/` (vendored, figure 1); `<root>/linear_probing/appendix/summary_all63/` (figure 2); `<root>/results/failure_analysis/baseline/` (figure 3); `<root>/results/coral_*/eclip_context*/summary.csv` (figure 4) |
| output | `figures/fig{1,2,3,4}_*.png` and the CSVs beside them, all tracked |
| caveat | Figure 3's inputs were written by the P2 stage, which now lives in `appendix/failure_analysis/`. `src/figures/` imports nothing from the appendix; it reads those saved tables as files, because they hold the published numbers and recomputing them would risk changing them. The `plot` stage does not touch them at all. |

## Known gaps

These prevent an exact rerun and are stated rather than filled in. Methodological issues found
during the audit are in `docs/KNOWN_ISSUES.md`.

**Inputs**
- The `rbpkit` revision that produced `paths.clip_dir` is not recorded anywhere, and `rbpkit`
  is a private repository.
- The ENCODE eCLIP accession list for the input GFFs is not recorded; the genome
  (GRCh38.p14) and annotation (GENCODE v44) are named but have no download URL in the configs.
- The UniProt release used for the protein registry is not recorded.
- `paths.protein_data_dir` is referenced by the configs but does not exist on disk.
- The train and validation windows that the probing step reads were produced by another
  collaborator at commit `a4f5082` and sit outside `<root>`. Their location named a person, so on
  2026-12-16 it was removed from `conf/probing/config.yaml`: `paths.window_sets` now defaults to
  `{root}/sequences_window_sets`, which does not exist. A rerun of probing steps 1-4 therefore
  fails until that setting is pointed at a copy of the two splits, or they are regenerated with
  `scripts/prepare_sequences.py` (`docs/PROBING.md`). Step 5 and figure 2 are unaffected: they
  read the saved probe outputs.

**Weights**
- DNABERT-2 has no pinned revision: it is used from the CORAL clone, whose own copy is
  unversioned.
- The ESM-2 snapshot is pinned by hash in the cache path only.
- The RiNALMo-mega weights were read from a collaborator's Hugging Face cache; the pinned
  revision is recorded but the local copy is not ours to publish.
- `coral-epoch-9` is described upstream as a published download; the Zenodo concept DOI is in
  `docs/WEIGHTS.md`, but the exact file URL is not recorded in the configs.

**Code**
- The script that produced the attention-localization AUROCs quoted in `appendix/failure_analysis/docs/CORAL_FAILURE.md`
  is a collaborator's and has no successor here (`docs/CORAL.md` section 11).
- The frozen DNABERT-2 and RiNALMo-mega training arms of C1 exist only as their saved
  `arguments.txt`; neither code nor config is in this repository.
- The ten-stage specification that the failure analysis implements is not in the repository.
- The E6 follow-up analyses were run ad hoc and their code was not kept.

**Reported numbers with no saved artefact**
- Sixteen numbers quoted in `appendix/failure_analysis/docs/CORAL_FAILURE.md` have no file behind them. That report states
  (its lines 10-15) that the measurements in question ran in short cluster jobs which "printed to
  stdout and wrote nothing to disk"; the commands are in its Appendix A. They are: the sequence
  baselines (positional one-hot 0.7089, 3-mer 0.682, 4-mer 0.6803, mononucleotide 0.6479, GC 0.59,
  centre nucleotide 0.5001), the composition models (0.669, 0.714, 0.736), the GC-as-score
  diagnostics (HepG2 0.618, K562 0.556), the protein-swap matrix (diagonal 0.519, off-diagonal
  0.529) and three balanced re-evaluations (0.494, 0.497, 0.52). Reproducing them means re-running
  those jobs; no notebook can regenerate them.
- The variance decomposition of the probe AUROCs (how much of the spread is between RBPs and
  how much between feature sets) has no current artefact. The last saved table
  (`appendix/results/03_probing_results/variance_decomposition.csv`) is the **ten**-feature-set
  one of the original run, 82 % RBP / 13 % feature set. It has not been recomputed over the five
  kept sets, the figure-2 CSVs do not contain it, and the notebook that computes it
  (`appendix/notebooks/03_probing_results.ipynb`) is archived and untracked. `docs/PROBING.md`
  now says so rather than quoting a number for this release.
- The fold-256 training–validation overlap is reported twice and inconsistently in
  `appendix/research_audit/` — 70.5 % under C06–C08, 99.8 % under C13. The release uses
  **70.5 %**, recomputed here under the `(RNA_id, Protein_id)` positive-pair criterion that C13
  itself states, which also reproduces C13's fold-2161 figure (1,726/2,098) exactly. C13 is a
  prose-only computation with no surviving script, so which looser criterion produced 99.8 %
  could not be established. Counts and criterion:
  `figures/data/coral_validation/fold_overlap.json` and `figures/README.md`.
- The analyses tagged `[R]` in `appendix/failure_analysis/docs/CORAL_FAILURE.md` read files under `<root>/CORAL/results/`
  that a collaborator produced with code that is not in this repository (see `docs/CORAL.md`
  section 11). A notebook can read them; nothing here can rebuild them.

**Seeds and selection**
- In C1 and C2 the fold has no held-out test set: the validation split is used both to select
  the epoch and to report the metric. The reported numbers are therefore validation-selected
  results from one fold.
- `multimolecule` resets the global torch seed at import, so `train.seed` does not control the
  C1 initialisation. See `docs/KNOWN_ISSUES.md`.
