# Reproducibility

What each experiment is, how it was run, what it wrote, and what is missing for an exact
rerun. `<root>` is `$RNA_BENCHMARK_ROOT` (see `conf/paths/default.yaml`); `<scratch>` is
`$RNA_BENCHMARK_SCRATCH`, which the cluster deletes after 30 days.

## Three levels of reproduction

| level | what you need | what you get |
|---|---|---|
| 1. Figures and tables from saved results | this repository, the pixi environment, the saved outputs under `<root>/results` and `<root>/linear_probing` | every reported figure and table, from the analysis notebooks |
| 2. Evaluation from trained checkpoints | level 1, plus the model environments (`envs/`), the pretrained weights (`scripts/download_pretrained_weights.sh`) and our checkpoints (`scripts/download_trained_weights.sh`) | the reported metrics, recomputed from the checkpoints |
| 3. Everything from scratch | level 2, plus the eCLIP input tables, which this repository does **not** distribute and which were produced by the private `rbpkit` (see the README) | the whole pipeline, subject to the gaps listed below |

Level 1 is the only level that needs nothing but this repository and the result files.
Level 3 cannot be completed by an external reader today: the input tables are not public.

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
| report | `docs/CORAL_FAILURE.md` |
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
`conf/failure_analysis.yaml` and the pixi environment; each writes `report.md` next to its
tables under `<root>/results/failure_analysis/`.

| stage | question | commands |
|---|---|---|
| P1 unify | Join every CORAL run's scores to the prepared sites. | `sbatch scripts/slurm/unify_predictions.sbatch` then `sbatch --dependency=afterok:<id> scripts/slurm/unify_predictions_combine.sbatch` |
| P2 baseline | Per-RBP metrics, concordance between runs, gene-bootstrap intervals. | `sbatch scripts/slurm/failure_baseline.sbatch` then `..._combine.sbatch` |
| P3 similarity | Do train–evaluation sequence and protein similarity explain the errors? | `..._similarity_prepare`, `..._similarity_search` (array over chunks), `..._similarity_sites` (array 0-97), `..._similarity_combine` |
| P4 site features | Length, context, composition, motif and crosslink features by error class. | `..._site_features_prepare`, `..._site_features_rbps` (array 0-97), `failure_features.sbatch` + `..._combine` |
| P5 pairs | The encoders on matched positive/negative pairs: agreement, categories, pair models. | `failure_pairs.sbatch` (array) then `failure_pairs_combine.sbatch` |

**Provenance lock.** `src/failure_analysis/__init__.py` hashes the bytes of `baseline.py`,
`metrics.py` and `unify.py` at import and stamps the hash into every per-RBP result; `features.py`
and `pairs.py` additionally hash themselves. A combine step refuses results whose stamp does not
match the code it is running. This is why those five files are **not** simplified: editing them
would invalidate the per-RBP results on disk and force the whole array to be rerun. Everything
else in `src/failure_analysis/` is free of the stamp and has been cleaned.

### F. Linear probing of frozen encoders

| | |
|---|---|
| question | Do frozen final-layer embeddings separate crosslink sites from matched negatives in a linear probe, compared with a positional one-hot and a 4-mer baseline? |
| config | `conf/probing/*.yaml` (read with PyYAML, not Hydra, because the HydraRNA environment is Python 3.9) |
| commands | see `docs/PROBING.md` |
| scale | 63 HepG2 RBPs × 10 feature sets = 630 probes, all converged |
| result | RNA-FM site vector 0.790 mean test AUROC, one-hot 0.755, 4-mer 0.722 (full table in `docs/PROBING.md`) |
| output | `<root>/linear_probing/summary_all63/report.md` and its tables and figures |
| caveat | The fitted probes are not saved, only their predictions, metrics and the C sweep; a probe is reproduced by refitting from the saved embeddings (minutes on CPU). The embeddings themselves (~122 GB) are on `<scratch>`. |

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
  collaborator at commit `a4f5082` and sit outside `<root>`.

**Weights**
- DNABERT-2 has no pinned revision: it is used from the CORAL clone, whose own copy is
  unversioned.
- The ESM-2 snapshot is pinned by hash in the cache path only.
- The RiNALMo-mega weights were read from a collaborator's Hugging Face cache; the pinned
  revision is recorded but the local copy is not ours to publish.
- `coral-epoch-9` is described upstream as a published download; the Zenodo concept DOI is in
  `docs/WEIGHTS.md`, but the exact file URL is not recorded in the configs.

**Code**
- The script that produced the attention-localization AUROCs quoted in `docs/CORAL_FAILURE.md`
  is a collaborator's and has no successor here (`docs/CORAL.md` section 11).
- The frozen DNABERT-2 and RiNALMo-mega training arms of C1 exist only as their saved
  `arguments.txt`; neither code nor config is in this repository.
- The ten-stage specification that the failure analysis implements is not in the repository.
- The E6 follow-up analyses were run ad hoc and their code was not kept.

**Reported numbers with no saved artefact**
- Sixteen numbers quoted in `docs/CORAL_FAILURE.md` have no file behind them. That report states
  (its lines 10-15) that the measurements in question ran in short cluster jobs which "printed to
  stdout and wrote nothing to disk"; the commands are in its Appendix A. They are: the sequence
  baselines (positional one-hot 0.7089, 3-mer 0.682, 4-mer 0.6803, mononucleotide 0.6479, GC 0.59,
  centre nucleotide 0.5001), the composition models (0.669, 0.714, 0.736), the GC-as-score
  diagnostics (HepG2 0.618, K562 0.556), the protein-swap matrix (diagonal 0.519, off-diagonal
  0.529) and three balanced re-evaluations (0.494, 0.497, 0.52). Reproducing them means re-running
  those jobs; no notebook can regenerate them.
- Two numbers in `docs/PROBING.md` were scratch checks: the variance decomposition of the 630
  AUROCs (RBP about 82 %, feature set about 13 %) and the mean GC shift of positives over matched
  negatives (+0.045, up to +0.105). Both are recomputed by the analysis notebooks from
  `auroc_per_rbp.csv` and `motifs/enrichment.csv`, so they now have a source.
- The analyses tagged `[R]` in `docs/CORAL_FAILURE.md` read files under `<root>/CORAL/results/`
  that a collaborator produced with code that is not in this repository (see `docs/CORAL.md`
  section 11). A notebook can read them; nothing here can rebuild them.

**Seeds and selection**
- In C1 and C2 the fold has no held-out test set: the validation split is used both to select
  the epoch and to report the metric. The reported numbers are therefore validation-selected
  results from one fold.
- `multimolecule` resets the global torch seed at import, so `train.seed` does not control the
  C1 initialisation. See `docs/KNOWN_ISSUES.md`.
