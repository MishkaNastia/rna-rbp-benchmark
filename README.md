# rna-rbp-benchmark

**Do RNA language models know where an RNA-binding protein binds?**

Given a fixed-length RNA window, is the nucleotide at its centre an eCLIP crosslink site of a
given RBP, or a matched negative drawn from the same gene, the same genomic region and the same
centre nucleotide? Because positives and negatives are matched that closely, a model cannot win
by learning which genes or which regions are bound — it has to read the local sequence.

The project asks that question of a published RNA–protein interaction model (CORAL), of its
head retrained on four frozen RNA/DNA encoders, and of the encoders' embeddings directly.

## The four experiments

| # | Question | Answer | Figure |
|---|---|---|---|
| 1 | Does replacing CORAL's DNA encoder with an RNA encoder give a better model **on CORAL's own task**? | Marginally, and the ranking is RNA-FM > DNABERT-2 > RiNALMo-mega > HydraRNA (validation MCC 0.617 / 0.582 / 0.536 / 0.518) | [`figures/fig1_coral_validation.png`](figures/fig1_coral_validation.png) |
| 2 | Is crosslink status **linearly readable** from frozen embeddings? | Yes, but barely and only locally: RNA-FM 0.790 AUROC against a positional one-hot baseline at 0.755 | [`figures/fig2_linear_probing.png`](figures/fig2_linear_probing.png) |
| 3 | Does CORAL **transfer** to crosslink-site resolution, and does a wider window help? | No. Every arm is at or below chance (0.472–0.500). Length helps monotonically, but only towards chance | [`figures/fig3_zero_shot_length.png`](figures/fig3_zero_shot_length.png) |
| 4 | Does the encoder benefit from **more RNA context** at the same readout? | No: a precise null for RNA-FM (−0.00004), and null for HydraRNA up to a whole pre-mRNA | [`figures/fig4_sequence_context.png`](figures/fig4_sequence_context.png) |

The numbers behind every figure, every metric we have, are the CSVs beside them;
[`figures/README.md`](figures/README.md) is the caption, the provenance and the caveats of each.

Everything else the project did — the failure analysis, the heterogeneity study, the motif and
GC work, protein swapping, 4-mer baselines, the mean-pooled probes, the research audit — is kept
in [`appendix/`](appendix/README.md), out of the pipeline.

## Pipeline

```
  ENCODE eCLIP crosslink GFFs  (hg19 -> hg38 CrossMap liftOver)
                │
                │  rbpkit 0.1.0  ── PRIVATE, not distributed here (see "Dataset")
                ▼
  per-RBP site tables: positives + matched negatives, gene-level 80/10/10 split
                │
                │  scripts/prepare_sequences.py      src/data/
                ▼
  fixed-length windows, L in {101, 201, 401, 801, 1001}
                │                └── scripts/verify_sequences.py: independent re-derivation
     ┌──────────┼───────────────────────┬────────────────────────┐
     ▼          ▼                       ▼                        ▼
 experiment 3   experiment 1        experiment 2           experiment 4
 released       frozen-encoder      linear probes          context arms
 CORAL          CORAL heads         (4 encoders +          (201 nt readout inside
 inference      (fold 256)          one-hot)                up to a whole pre-mRNA)
     │          │                       │                        │
     └──────────┴───────────┬───────────┴────────────────────────┘
                            ▼
              scripts/make_figures.py  ->  figures/*.csv  ->  figures/*.png
```

## Repository structure

```
figures/        the four figures, their CSVs, and figure 1's vendored inputs (tracked)
results/        the statistical analysis of the experiments and the audit's claim tables (tracked)
conf/           Hydra configs, one per task, plus the shared groups paths/, data/, fold/
src/            the package: no Hydra, no hard-coded paths
  data/           rbpkit input -> fixed-length windows
  verify/         an independent re-derivation of a written set, sharing no code with data/
  proteins/       the RBP protein registry
  coral_pipeline/ CORAL loading, tokenization, inference, the RNA-FM / HydraRNA variants
  probing/        linear probing of frozen encoders, including its evaluation (report.py)
  figures/        collect: saved results -> CSVs;  plot: CSVs -> PNGs
  analysis/       dataset tables, the shared figure style, the statistics and the audit
    audit/          the research audit: which released table every claimed number comes from
scripts/        thin entry points, one per task; scripts/slurm/ holds one sbatch per job
external/       code installed into an external checkout, not imported from src/
  coral_overlay/  the frozen-encoder overlay for a pinned CORAL clone (a collaborator's)
appendix/       everything outside the four experiments (appendix/README.md)
tests/          pytest, CPU only, synthetic data, no checkpoints
envs/           conda environment files for the three model environments
docs/           the details: data, weights, CORAL, probing, reproducibility, known issues,
                and RESEARCH_AUDIT.md, the audit of the released results
metadata/       the committed RBP protein registry
```

Nothing large is tracked: no weights, checkpoints, embeddings, datasets, predictions, logs or
run outputs. They live under one storage root.

## Installation

The CPU work — data preparation, the probes, every evaluation, the figures and the tests — runs
in one pixi environment:

```bash
git clone <this repository> && cd rna-rbp-benchmark
pixi install
pixi shell                       # or prefix each command with: pixi run --
```

The model steps need their own conda environments, because the three RNA encoders require
mutually incompatible PyTorch and transformers versions:

```bash
conda env create -f envs/coral.yml            # released CORAL (torch 2.6, peft)
conda env create -f envs/coral-rna-fm.yml     # RNA-FM / RiNALMo (multimolecule)
conda env create -f envs/coral-hydra-rna.yml  # HydraRNA (Python 3.9, mamba-ssm, flash-attn)
```

Point the storage root at your own copy; everything else is derived from it:

```bash
export RNA_BENCHMARK_ROOT=/path/to/rna_benchmark
export RNA_BENCHMARK_SCRATCH=/path/to/scratch     # large intermediates
export RNA_BENCHMARK_EXTERNAL=/path/to/genomics   # genome, annotation, motifs
```

Check any command's resolved configuration without running it:

```bash
pixi run -- python scripts/prepare_sequences.py data.length=201 --cfg job --resolve
```

## Three ways to reproduce this

| level | what you need | what you get |
|---|---|---|
| **1 · the figures** | this repository + pixi | all four figures, in seconds, on a CPU |
| **2 · the evaluations** | + the model environments, the weights, the storage root | the saved predictions re-scored, the probes refitted |
| **3 · everything** | + the rbpkit input tables (**not public**) | the window sets rebuilt from the raw eCLIP data |

### Level 1 — the figures, from the tracked CSVs

```bash
pixi install
pixi run -- python scripts/make_figures.py figures.stage=plot
```

No cluster, no `RNA_BENCHMARK_ROOT`, no GPU, no downloads. It rewrites the five PNGs in
`figures/` (the four figures and figure 2's one-hot companion) from the CSVs beside them. `figures.only=[2]` does one figure.

To rebuild the CSVs themselves from the saved results (needs the storage root):

```bash
pixi run -- python scripts/make_figures.py figures.stage=collect
```

And to verify them — every number in every tracked CSV against the table it was collected from,
writing nothing (also needs the storage root):

```bash
pixi run -- python scripts/make_figures.py figures.stage=check
```

## Dataset

**The input data are not distributed with this repository, and neither is the code that made
them.** The per-RBP site tables were produced by `rbpkit`, a private repository
(`AI-for-RNA-Biology/rbpkit`) written by a collaborator. This repository starts from its output.

| | |
|---|---|
| version | rbpkit 0.1.0, run 2026-11-28; the runs recorded `git_commit: null` |
| genome | GRCh38.p14 |
| annotation | GENCODE v44 (`chr_patch_hapl_scaff`), region BEDs built from the same file |
| raw inputs | ENCODE eCLIP crosslink-count GFFs, **hg19→hg38 CrossMap lift-overs** |
| scale | eCLIP: 63 HepG2 and 77 K562 RBPs (42 shared, 98 distinct), replicates 1 and 2 |

**Positives** are annotated crosslink positions, capped at 75,000 per RBP replicate.
**Negatives** are one per positive, from the same gene and region, more than 512 nt from any
crosslink of that RBP, matched on gene × region × position-bin × centre nucleotide — but
**not** on GC content. **Splits** are by gene, 80/10/10, seed 42. Every parameter, column and
dtype is in [docs/DATA.md](docs/DATA.md).

Expected input layout:

```
$RNA_BENCHMARK_ROOT/clip_processed/
└── eCLIP_HepG2/                      # or eCLIP_K562, iCLIP
    └── AUH/
        ├── rep1_train.parquet        # 15 columns, two rows per gene
        ├── rep1_val.parquet
        ├── rep1_test.parquet
        └── rep1_report.json          # parameters, provenance, counts, QC
```

Build and verify a window set (level 3):

```bash
pixi run -- python scripts/prepare_sequences.py data.length=201
pixi run -- python scripts/verify_sequences.py data.length=201   # independent re-derivation
sbatch scripts/slurm/prepare_sequences.sbatch data.length=201 data.split=test
```

`prepare` writes `sequences/L201/<RBP>/test.parquet` (1,170,024 windows for the test split) plus
a report folder; `verify` re-derives every row from the raw tables with code that shares nothing
with the pipeline and checks each window against the genome FASTA.

## Model weights

```bash
bash scripts/download_pretrained_weights.sh      # RNA-FM, RiNALMo-mega, ESM-2, pinned revisions
bash scripts/download_trained_weights.sh --list  # what we trained
bash scripts/download_trained_weights.sh         # the checkpoint the results use
```

CORAL and HydraRNA need a browser; the first script prints the exact addresses and target
folders. Every source, revision, sha256 and the expected layout are in
[docs/WEIGHTS.md](docs/WEIGHTS.md), which also lists what is **not** ours to publish and what a
reader outside this group therefore cannot obtain.

## Reproducing each experiment

Every command is run from the repository root. `sbatch` lines are UBELIX SLURM jobs; the plain
`python` lines run anywhere with the right environment.

### Experiment 1 · CORAL validation and encoder replacement

Trains CORAL's cross-attention head on a frozen encoder, on CORAL's own fold 256, and reports
accuracy, F1 and MCC on that fold's validation split.

| | |
|---|---|
| inputs | CORAL's benchmark splits, the ESM-2 LoRA protein-state cache, the frozen encoder's weights |
| config | `conf/coral_rna_fm.yaml`, `conf/coral_hydra_rna.yaml`, `conf/fold/coral_componentwise_256.yaml` |
| hardware | one H100 (HydraRNA: 1 h 48 min) or one rtx4090 (RNA-FM) |
| outputs | `<root>/results/coral_*/componentwise_splits_60_80/fold_256/metrics.csv`, checkpoints under `<root>/checkpoints/` |

```bash
# the protein-state cache, once (GPU, coral environment)
sbatch scripts/slurm/cache_hydra_rna_states.sbatch

# train (from scratch)
sbatch scripts/slurm/train_coral_rna_fm.sbatch
sbatch scripts/slurm/train_coral_hydra_rna.sbatch

# or evaluate an existing checkpoint
pixi run -- python scripts/evaluate_coral_hydra_rna.py
pixi run -- python scripts/evaluate_coral_rna_fm.py

# the figure
pixi run -- python scripts/make_figures.py figures.only=[1]
```

The frozen **DNABERT-2** and **RiNALMo-mega** heads are a collaborator's runs: their code is
vendored in `external/coral_overlay/` (it is installed into a pinned CORAL checkout, not
imported from `src/`) and their jobs are in `external/coral_overlay/rna_fm_overlay/jobs/`. Their
weights are not redistributed; their saved metrics are in `figures/data/coral_validation/`.

**Read figure 1 with its caveats**: the two panels are different folds, the epoch is chosen on
the split it is reported on, and the released checkpoint's training set reuses 82.3 % of fold
2161's validation positives. [`figures/README.md`](figures/README.md) states all of them.

### Experiment 2 · Linear probing, 63 HepG2 RBPs

One L2 logistic regression per RBP on frozen final-layer embeddings of the target nucleotide,
against a positional one-hot baseline.

| | |
|---|---|
| inputs | the 201-nt window sets, the four encoders' weights |
| config | `conf/probing/{config,selection,embed,extension,probe,report}.yaml` |
| hardware | ≈12 GPU-h (rtx4090) to embed, ≈7 CPU-h to fit 315 probes |
| outputs | `<root>/linear_probing/` — per probe `metrics.json`, `sweep.csv`, `predictions.parquet`; the summary in `appendix/summary_all63/` |

```bash
pixi run -- python scripts/probing/select_rbps.py          # 1. choose the RBPs
pixi run -- python scripts/probing/select_sites.py         # 2. the site table (15 RBPs)
pixi run -- python scripts/probing/build_extension_sites.py  #    the other 48
sbatch scripts/slurm/probing/embed.sbatch                  # 3. embed  (GPU, one job per encoder)
sbatch scripts/slurm/probing/probe.sbatch                  # 4. fit    (CPU array, one per RBP)
sbatch scripts/slurm/probing/report.sbatch --all63         # 5. evaluate
pixi run -- python scripts/make_figures.py figures.only=[2]
```

Step 5 (`src/probing/report.py`) is what produces the per-RBP table, the aggregates, the
intervals and the paired contrasts that figure 2 plots. The feature sets are fixed in
`conf/probing/probe.yaml` to the four target-nucleotide embeddings and one-hot; the mean-pooled
and 4-mer sets of earlier versions were dropped (their saved probes are under
`<root>/linear_probing/_dropped/`).

### Experiment 3 · Zero-shot CORAL on eCLIP, and window length

Scores the released CORAL, and the three frozen-encoder heads, on the eCLIP test windows.

| | |
|---|---|
| inputs | the window sets at all five lengths, the released CORAL checkpoint, the protein-state cache |
| config | `conf/coral.yaml` |
| hardware | GPU array, one RBP per task; 179 GB of saved scores in total |
| outputs | `<root>/CORAL/results/eclip_l*_test_classification_metrics/`, and the harmonised per-run tables the figure reads |

```bash
# windows at every length (level 3 only)
for L in 101 201 401 801 1001; do
  sbatch scripts/slurm/prepare_sequences.sbatch data.length=$L data.split=test
done

# released CORAL, one job per RBP
sbatch scripts/slurm/predict_coral.sbatch <RBP>

pixi run -- python scripts/make_figures.py figures.only=[3]
```

The eight runs were harmonised onto one site set and scored by the P2 stage of the failure
analysis, which now lives in the appendix. Figure 3's `collect` stage reads those saved tables —
it imports no appendix code, and `figures.stage=plot` does not need them at all. To re-run that
aggregation: `python appendix/failure_analysis/scripts/failure_analysis.py stage=baseline`.

### Experiment 4 · Extended sequence context

Encodes a longer input and reads the same 201-nt slice out of it.

| | |
|---|---|
| inputs | the window sets, the gene sequences, the frozen RNA-FM and HydraRNA heads |
| config | `conf/coral_rna_fm_context.yaml`, `conf/coral_hydra_rna_context.yaml` |
| hardware | GPU array; the HydraRNA 10 kb arm is 8.6 GPU-h over 140 tasks |
| outputs | `<root>/results/coral_{rna_fm,hydra_rna}/eclip_context*/summary.csv`, `differences.csv`, `strata.csv` |

```bash
# RNA-FM: 201 nt control against a 201-nt slice of a 1,001-nt encoding
sbatch scripts/slurm/predict_coral_rna_fm_context.sbatch
sbatch scripts/slurm/compare_coral_rna_fm_context.sbatch

# HydraRNA: 1,001 / 4,095 / 10,239 nt and whole pre-mRNA
sbatch scripts/slurm/hydra_rna_context.sbatch full_length
sbatch scripts/slurm/hydra_rna_context.sbatch increasing_context_100k

pixi run -- python scripts/make_figures.py figures.only=[4]
```

The two HydraRNA experiments use **different site subsets** (13,398 sites in genes of
1,001–10,240 nt; 99,960 sites in genes longer than that) and each comparison is paired inside
its own subset. Rows of figure 4 are therefore not comparable with one another — the figure and
its README say so.

## Results

| question | headline |
|---|---|
| Released CORAL on matched eCLIP windows | macro-RBP AUROC **0.482** at 201 nt (0.472–0.496 across five lengths) — at or below chance |
| CORAL head on frozen encoders, CORAL's own fold | validation MCC **0.617** (RNA-FM), 0.582 (DNABERT-2), 0.536 (RiNALMo-mega), 0.518 (HydraRNA) |
| The same four encoders, zero-shot on eCLIP | the ranking **inverts**: DNABERT-2 0.4997, RNA-FM 0.4777, RiNALMo-mega 0.4732 |
| Window length | +0.0240 AUROC from 101 to 1,001 nt (p < 1e-4, better in 65 of 98 RBPs), macro-F1 moves the other way |
| More context at the same readout | RNA-FM −0.00004 [−0.0061, +0.0061]; HydraRNA null to a whole pre-mRNA |
| Linear probes | RNA-FM **0.790**, RiNALMo-mega 0.786, HydraRNA 0.783, one-hot 0.755, DNABERT-2 0.742 |
| What the probes use | the site vector beats one-hot by +0.028 to +0.035 in 57–62 of 63 RBPs; the window mean does not |

Every number is read from a saved output file. `figures/*.csv` holds them with their intervals.

### The research audit of these results

[docs/RESEARCH_AUDIT.md](docs/RESEARCH_AUDIT.md) audits the four experiments through the tables
this repository actually ships — the CSVs in `figures/` and the tables in `results/`, and
nothing else. Each number in it carries an id, e.g. `[E2-gain-rna_fm]`, which is one row of
`results/audit/audit_claims.csv` naming the file, the rows, the column and the reduction it came
from; `results/audit/audit_sources.csv` lists the 18 source tables with their checksums.

Reproduce it from a clone, on a CPU, with no storage root and no GPU:

```bash
pixi run -- python scripts/audit.py                     # derive every claim, then check it
pixi run -- python scripts/audit.py audit.stage=claims  # the two tables under results/audit/
pixi run -- python scripts/audit.py audit.stage=check   # re-derive and compare; audit_checks.csv
```

`audit.stage=check` fails if a claim no longer matches its source table, if the document stops
citing a claim or quotes a different value, or if it cites an id that
`src/analysis/audit/declared.py` does not declare — so the document, the claim table and the
released CSVs cannot drift apart silently.

The audit's own sources are rebuilt one level up: the statistics tables with
`python scripts/statistics.py` and the figure CSVs with
`python scripts/make_figures.py figures.stage=collect`, both of which need the storage root.

## Limitations

Stated here rather than glossed over; the full list is in
[docs/REPRODUCIBILITY.md](docs/REPRODUCIBILITY.md) and the known defects in
[docs/KNOWN_ISSUES.md](docs/KNOWN_ISSUES.md).

**Of the science**

- **Two comparisons have no held-out test set.** The CORAL-fold runs use the validation split
  both to select the epoch and to report the metric.
- **The released checkpoint has seen its evaluation folds.** 82.3 % of fold 2161's validation
  positives, and 70.5 % of fold 256's, appear as positive training pairs of the checkpoint that
  scores them. Any absolute number from those folds reflects reuse of pairs, not generalisation.
- **No positive control on CORAL's published benchmark.** The archive needed to reproduce
  CORAL's own reported numbers is not on disk, so "CORAL scores 0.48 on eCLIP" cannot be fully
  separated from "our inference stack scores 0.48 on everything". Two checks make an
  implementation error unlikely: a bit-identical reproduction of a colleague's independent
  implementation on QKI, and a cognate PDB pair scoring 0.965.
- **n = 1 everywhere.** One fold, one seed, no replicate, for all four frozen-encoder runs.
- **Known biases, disclosed not fixed.** GC content was not matched between positives and
  negatives (and positives are GC-richer in 60 of 63 RBPs); paralogs cross the gene-level splits
  (~29 % of test genes have a homologue in train); shifted windows are commoner among negatives;
  some identical windows carry opposite labels.
- **DNABERT-2's probe deficit is confounded** with its BPE tokenisation (its "target token"
  spans 5.74 nt on average against exactly 1 nt for the RNA models).

**Of the reproduction**

- **The input data cannot be regenerated by an outside reader**: rbpkit is private, its
  production configs are not in its public repository, and the run recorded no commit.
- **The ENCODE provenance is incomplete**: no release, no download date, no checksums.
- **Some results are a collaborator's**: the released-CORAL eCLIP scores, the frozen DNABERT-2
  and RiNALMo-mega heads and the RNA-FM `epoch-4.pt`. Their metrics are in `figures/*.csv`;
  their weights are not redistributed here.
- **Only the 201-nt set was independently verified.** The other four lengths rely on
  in-pipeline checks.
- **Level 1 and level 1b are the only paths run end to end here.** `figures.stage=plot` made
  the committed PNGs and `figures.stage=collect` made the committed CSVs. Levels 2 and 3 are
  written from the record of the runs that produced the results, not re-executed since the
  2026-12-16 restructuring. `docs/REPRODUCIBILITY.md` lists, path by path, what was run and what
  was not.
- **Probing steps 1-4 need one setting before they will run.** The train and validation windows
  came from a collaborator's own directory, which is no longer named in the config;
  `conf/probing/config.yaml` `paths.window_sets` must be pointed at a copy of them, or they must
  be regenerated (`docs/PROBING.md`). Steps 1-4 are not needed to redraw figure 2.

## References and acknowledgements

- **CORAL** — [github.com/MarioCatalano99/Coral](https://github.com/MarioCatalano99/Coral),
  commit `2ad656c8`, Apache-2.0; weights and splits on Zenodo (`10.5281/zenodo.19729892`,
  `10.5281/zenodo.19730809`).
- **HydraRNA** — [github.com/GuipengLi/HydraRNA](https://github.com/GuipengLi/HydraRNA),
  commit `2a3f5a2`, MIT.
- **RNA-FM**, **RiNALMo-mega** — `multimolecule/rnafm`, `multimolecule/rinalmo-mega`, at the
  revisions pinned in [docs/WEIGHTS.md](docs/WEIGHTS.md).
- **DNABERT-2** — `zhihan1996/DNABERT-2-117M`, used through the CORAL checkout.
- **ESM-2** — `facebook/esm2_t30_150M_UR50D`.
- **GENCODE v44**, **GRCh38.p14**, UCSC `rmsk`, ATtRACT and CIS-BP motifs, UniProtKB.
- **ENCODE eCLIP** — the underlying crosslink data.
- **rbpkit** — `AI-for-RNA-Biology/rbpkit` (private), which produced every input table.

The input tables, the protein-state caches, the released-CORAL eCLIP scores, the frozen
DNABERT-2 and RiNALMo-mega heads, the RNA-FM checkpoint and the probing train/validation windows
are the work of collaborators in this group and are not redistributed here. No licence is
attached to this repository yet.
