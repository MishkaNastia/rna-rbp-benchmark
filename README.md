# rna-rbp-benchmark

Do RNA language models know where an RNA-binding protein binds?

This repository benchmarks pretrained RNA and DNA sequence models on a single, deliberately
hard question: given a fixed-length RNA window, is the nucleotide at its centre an eCLIP
crosslink site of a given RBP, or a matched negative drawn from the same gene, the same genomic
region and the same centre nucleotide? Because positives and negatives are matched that
closely, a model cannot win by learning which genes or which regions are bound — it has to read
the local sequence.

The benchmark evaluates a published RNA-protein interaction model (CORAL) on this task, trains
its interaction head on frozen encoders, probes the encoders' embeddings linearly, and then
investigates in detail *why* performance comes out the way it does.

## Research questions

1. **Does a published RNA-protein interaction model transfer to crosslink-site resolution?**
   CORAL's released model is applied to 1,170,024 matched eCLIP windows from 98 RBPs.
   Answer: no — macro-RBP AUROC 0.482, at or below chance.
2. **Is the interaction head or the RNA encoder the limit?** CORAL's cross-attention head is
   retrained on frozen RNA-FM and on frozen full-length HydraRNA encoders, on CORAL's own
   RNA-protein dataset.
3. **Does the encoder need more RNA context?** The same site is scored inside windows from 101
   to 1,001 nt, and inside a full-length encoding, to see whether context changes the call.
4. **Is the information there at all, in a linearly readable form?** One L2 logistic regression
   per RBP on frozen final-layer embeddings of DNABERT-2, RNA-FM, RiNALMo-mega and HydraRNA,
   against a positional one-hot and a 4-mer frequency baseline.
5. **Why does discrimination differ so much between RBPs?** A five-stage failure analysis and a
   statistical investigation of RNA length, genomic region, repeat content, protein family and
   similarity to the models' training data.

## Pipeline overview

```
  ENCODE eCLIP crosslink GFFs  (hg19 -> hg38 CrossMap liftOver)
                │
                │  rbpkit 0.1.0  ── PRIVATE, not distributed here (see "Dataset preparation")
                ▼
  per-RBP site tables: positives + matched negatives, gene-level 80/10/10 split
                │
                │  this repository, src/data  ── scripts/prepare_sequences.py
                ▼
  fixed-length windows, L in {101, 201, 401, 801, 1001}, 19 columns
                │                               └── src/verify: independent re-derivation
                │
     ┌──────────┼───────────────────────┬────────────────────────┐
     ▼          ▼                       ▼                        ▼
 CORAL      frozen-encoder CORAL   linear probes          context experiments
 inference  heads (RNA-FM,         (4 encoders +          (window length,
 (released) HydraRNA)              2 baselines)           full-length encoding)
     │          │                       │                        │
     └──────────┴───────────┬───────────┴────────────────────────┘
                            ▼
              failure analysis (5 stages) + heterogeneity analysis
                            ▼
                 analysis notebooks -> figures and tables
```

## Repository structure

```
conf/           Hydra configs, one per task (prepare, verify, proteins, coral*, failure_analysis)
                plus shared groups paths/, data/, fold/ and the non-Hydra probing/ configs
src/            the package; no Hydra, no hard-coded paths
  data/           rbpkit input -> fixed-length windows
  verify/         an independent re-derivation of a written set, sharing no code with data/
  proteins/       the RBP protein registry
  coral_pipeline/ CORAL loading, tokenization, inference, and the RNA-FM / HydraRNA variants
  probing/        linear probing of frozen encoders
  failure_analysis/  the five-stage analysis of why the released model fails
  heterogeneity/  why discrimination differs between RBPs
  analysis/       dataset description tables
scripts/        thin entry points, one per task; scripts/slurm/ holds one sbatch per job
notebooks/      the numbered analysis notebooks (tracked; they load saved outputs only)
tests/          pytest, CPU only, synthetic data, no checkpoints
envs/           conda environment files for the three model environments
docs/           everything in detail
metadata/       the committed RBP protein registry
```

Nothing large is tracked: no weights, checkpoints, embeddings, datasets or run outputs. They
live under one storage root and come from the download scripts below.

## Installation

The CPU work (data preparation, the probes, every analysis, the notebooks and the tests) runs in
one pixi environment:

```bash
git clone <this repository>
cd rna-rbp-benchmark
pixi install
pixi shell            # or prefix each command with: pixi run --
```

The model steps need their own conda environments, because the three RNA encoders require
mutually incompatible PyTorch and transformers versions:

```bash
conda env create -f envs/coral.yml           # released CORAL (torch 2.6, peft)
conda env create -f envs/coral-rna-fm.yml    # RNA-FM / RiNALMo (multimolecule)
conda env create -f envs/coral-hydra-rna.yml # HydraRNA (Python 3.9, mamba-ssm, flash-attn)
```

Point the storage root at your own copy (everything else is derived from it):

```bash
export RNA_BENCHMARK_ROOT=/path/to/rna_benchmark
export RNA_BENCHMARK_SCRATCH=/path/to/scratch     # large intermediates
export RNA_BENCHMARK_EXTERNAL=/path/to/genomics   # genome, annotation, motifs
```

Check any command's resolved configuration without running it:

```bash
pixi run -- python scripts/prepare_sequences.py data.length=201 --cfg job --resolve
```

## Dataset preparation and rbpkit

**The input data are not distributed with this repository, and neither is the code that made
them.** The per-RBP site tables were produced by `rbpkit`, a private repository
(`AI-for-RNA-Biology/rbpkit`) written by a collaborator. This repository starts from rbpkit's
output.

### What rbpkit did

Only rbpkit's step 1, `prepare`, was used. Per RBP and replicate it reads the crosslink GFFs,
annotates every site to a gene and a genomic region, extracts the gene sequence in transcript
orientation, caps and down-samples the positives, samples and matches the negatives, draws the
gene-level split, and writes one Parquet file per split plus a QC report.

| | |
|---|---|
| version | rbpkit 0.1.0, run 2026-11-28 |
| commit | the runs recorded `git_commit: null` (the copy that ran was not a git checkout). Its `src/` is **byte-identical** to public commit `e93aef9b087de534f46739480b4eae177e50834f`; that identity was established by diffing two on-disk trees, not recorded by the run. |
| genome | GRCh38.p14 (`GRCh38.p14.genome.fa`) |
| annotation | `gencode.v44.chr_patch_hapl_scaff.annotation.gtf`, and region BEDs built from that same file (CDS 965,218 / 5'UTR 188,154 / 3'UTR 225,921 / intron 1,512,055 intervals) |
| raw inputs | ENCODE eCLIP crosslink-count GFFs, `<RBP>_<rep>_<ENCSR>_<ENCFF>_<ENCFF>.unique.single_end.xl.sum.gff`. **These hg38 coordinates are CrossMap lift-overs of hg19 files** (chain `hg19ToHg38.over.chain`), not native alignments. |
| scale | eCLIP: 63 HepG2 and 77 K562 RBPs (42 shared, 98 distinct), replicates 1 and 2; iCLIP: 20 RBPs, produced but never used here |

**Positives.** Every annotated crosslink position, capped at `max_pos // 2` = 75,000 per RBP
replicate; each gene keeps a share proportional to its count and the region mix within a gene is
preserved. No read-count filter (`min_score: null`); most sites have a count of 1.

**Negatives.** One per kept positive (exactly 1:1), drawn uniformly over the nucleotides of the
same region inside genes that have at least one positive, and rejected unless the position
re-classifies to that region, is more than 512 nt from *any* crosslink site of that RBP in *any*
replicate before filtering, and fits the per-cell caps. A matching cell is
**gene × region × position-bin (10 bins) × centre nucleotide**. GC content is deliberately *not*
matched. With `backfill: false` a cell that cannot be filled drops its own surplus positives
rather than accept a weaker negative — which is why the data end up 93-95 % intronic.

**Split.** By gene, 80/10/10, seed 42, decided once for both replicates of an RBP, so no gene
crosses splits. Paralogs *do* cross: about 29 % of test genes have a homologue in train. rbpkit
can split by homology; it was not asked to.

**Region labels.** From the BEDs, with priority CDS > 5'UTR > 3'UTR > intron; a position in none
of them is dropped. Negatives are sampled only inside genes that have a positive, so this is a
*within-gene* binding task — unbound genes never appear.

The full parameter set, every column with its dtype, the two-rows-per-gene layout and a synthetic
example are in **[docs/DATA.md](docs/DATA.md)**.

### The command that was run

Verified from the collaborator's job script; one RBP per SLURM array task:

```bash
# in the rbpkit checkout
pixi run --locked python -m rbpkit.prepare \
  --config-dir configs/prepare \
  --config-name hg38_eCLIP_HepG2_usable_rigorous \
  "rbp_filter=[<RBP>]"
```

The production configs (`hg38_eCLIP_{HepG2,K562}_usable_rigorous.yaml`) are **not** in the public
rbpkit repository; their contents are reproduced parameter by parameter in
[docs/DATA.md](docs/DATA.md). The `sbatch` submission line itself was never logged, and the iCLIP
run's config and command are gone, although its outputs and parameters survive.

### Expected input layout

```
$RNA_BENCHMARK_ROOT/clip_processed/
└── eCLIP_HepG2/                      # or eCLIP_K562, iCLIP
    └── AUH/
        ├── rep1_train.parquet        # 15 columns, two rows per gene (positives, negatives)
        ├── rep1_val.parquet
        ├── rep1_test.parquet
        ├── rep1_report.json          # parameters, provenance, counts, QC
        └── gtfs/                     # IGV tracks; nothing here reads them
```

### Building the windows

```bash
pixi run -- python scripts/prepare_sequences.py data.length=201
pixi run -- python scripts/verify_sequences.py data.length=201   # independent re-derivation
# on the cluster, one job per length and split:
sbatch scripts/slurm/prepare_sequences.sbatch data.length=201 data.split=test
```

## Model weights

Nothing is tracked in Git or Git LFS. Pretrained weights come from their official sources; our
own trained checkpoints come from the Hugging Face Hub.

```bash
bash scripts/download_pretrained_weights.sh      # RNA-FM, RiNALMo-mega, ESM-2, at pinned revisions
bash scripts/download_trained_weights.sh --list  # what we trained
bash scripts/download_trained_weights.sh         # the checkpoint the results use
```

CORAL and HydraRNA are cloned and downloaded manually; the first script prints the exact steps.
Every source, revision, sha256 and the expected directory layout are in
**[docs/WEIGHTS.md](docs/WEIGHTS.md)**, which also says what is *not* ours to publish.

## Running the experiments

Each experiment's research question, configuration, command, environment, outputs and reported
numbers are in **[docs/REPRODUCIBILITY.md](docs/REPRODUCIBILITY.md)**. The short form:

| experiment | command | detail |
|---|---|---|
| Prepare the windows | `python scripts/prepare_sequences.py data.length=201` | [docs/DATA.md](docs/DATA.md) |
| Verify a prepared set | `python scripts/verify_sequences.py data.length=201` | [docs/DATA.md](docs/DATA.md) |
| Protein registry | `python scripts/prepare_proteins.py proteins.manifest_dir=<dir>` | [docs/INPUT_REGISTRY.md](docs/INPUT_REGISTRY.md) |
| Released CORAL on eCLIP | `sbatch scripts/slurm/predict_coral.sbatch <RBP>` | [docs/CORAL.md](docs/CORAL.md) |
| Frozen RNA-FM CORAL head | `sbatch scripts/slurm/train_coral_rna_fm.sbatch` | [docs/CORAL.md](docs/CORAL.md) §7 |
| Frozen HydraRNA CORAL head | `sbatch scripts/slurm/train_coral_hydra_rna.sbatch` | [docs/HYDRARNA.md](docs/HYDRARNA.md) |
| Context experiments | `sbatch scripts/slurm/hydra_rna_context.sbatch full_length` | [docs/HYDRARNA_CONTEXT_REPORT.md](docs/HYDRARNA_CONTEXT_REPORT.md) |
| Failure analysis (5 stages) | `sbatch scripts/slurm/unify_predictions.sbatch`, then P2-P5 | [docs/FAILURE_ANALYSIS.md](docs/FAILURE_ANALYSIS.md) |
| Linear probing | `python scripts/probing/select_sites.py`, then the embed/probe/report jobs | [docs/PROBING.md](docs/PROBING.md) |
| Heterogeneity analysis | `python scripts/heterogeneity/...` | [docs/HETEROGENEITY.md](docs/HETEROGENEITY.md) |

Jobs are submitted from the repository root and pass Hydra overrides straight through. Array
jobs run one RBP per task.

## Results

| question | headline |
|---|---|
| Released CORAL on matched eCLIP windows | macro-RBP AUROC **0.482** (pooled 0.487, macro-F1 0.412) over 1,170,024 windows — at or below chance |
| CORAL head on a frozen RNA-FM encoder, CORAL's own data | validation accuracy 0.803, F1 0.820, MCC 0.617 (one fold, validation-selected) |
| CORAL head on a frozen full-length HydraRNA encoder | validation accuracy 0.754, F1 0.776, MCC 0.518; overfits after epoch 3 |
| More RNA context | no effect: mean AUROC change −0.00004 (95 % CI −0.006 to +0.006) for RNA-FM; likewise for HydraRNA across five window lengths |
| Linear probes, 63 RBPs × 10 feature sets | RNA-FM site vector **0.790**, RiNALMo-mega 0.786, HydraRNA 0.783, positional one-hot 0.755, DNABERT-2 0.742, 4-mer 0.722 |
| What the probes use | the site vector beats one-hot by 0.028-0.035 in 57-62 of 63 RBPs; the window mean does not. Positives are GC-richer than their matched negatives in 60 of 63 RBPs, and GC was not matched |
| Spread between RBPs | RBP identity explains about 82 % of the variance of the 630 probe AUROCs; the feature set about 13 % |

Every number above is read from a saved output file; the notebooks regenerate them.

## Reproducing the analyses and figures

Three levels, described in full in [docs/REPRODUCIBILITY.md](docs/REPRODUCIBILITY.md):

1. **Figures and tables from saved results** — this repository, the pixi environment and the
   result files. This is what the notebooks do.
2. **Evaluation from trained checkpoints** — add the model environments and the downloaded
   weights.
3. **Everything from scratch** — needs the eCLIP input tables, which are not public.

### Quickstart (level 1)

```bash
pixi install && pixi shell
export RNA_BENCHMARK_ROOT=/path/to/rna_benchmark
jupyter lab notebooks/
```

Each notebook loads saved outputs, imports from `src/`, defines no pipeline code, and runs top
to bottom in a fresh kernel.

| notebook | research question | loads |
|---|---|---|
| `01_dataset.ipynb` | What is in the benchmark, and are the windows correct? | the rbpkit inputs, `sequences/L201/`, its report folder, the reference genome |
| `02_pipeline_demo.ipynb` | How is a window built, and does the pipeline hold together? | the integration subset; the demo sequence set goes to a temporary folder |
| `03_probing_results.ipynb` | Can a linear probe read crosslink status from frozen embeddings? | `linear_probing/summary_all63/` |
| `04_motifs_and_predictability.ipynb` | Do sequence motifs explain which RBPs are easy? | `linear_probing/motifs/` + the probe AUROCs |
| `05_coral_failure_and_context.ipynb` | Why is the released model non-discriminative, and does context help? | `results/failure_analysis/`, the context-experiment summaries |
| `06_heterogeneity.ipynb` | Why does discrimination differ between RBPs? | `results/heterogeneity/` |

## Reproducibility limitations

Stated here rather than glossed over; the full list is in
[docs/REPRODUCIBILITY.md](docs/REPRODUCIBILITY.md) and the known defects are in
[docs/KNOWN_ISSUES.md](docs/KNOWN_ISSUES.md).

- **The input data cannot be regenerated by an outside reader.** rbpkit is private, its
  production configs are not in its public repository, and the run recorded no commit.
- **The ENCODE provenance is incomplete**: no release, no download date, no checksums. The
  accessions in the file names are the only link back to the portal.
- **The eCLIP coordinates are hg19→hg38 lift-overs**; the CrossMap version and the unmapped
  counts were not recorded.
- **Some results are a collaborator's**, not ours: the released-CORAL eCLIP scores, the frozen
  DNABERT-2 and RiNALMo-mega heads, and the RNA-FM `epoch-4.pt`. Our ports reproduce their
  scores where we could check (QKI to within 5e-9 in probability), but their files and the
  attention-localization analysis are not redistributed here.
- **Sixteen numbers quoted in [docs/CORAL_FAILURE.md](docs/CORAL_FAILURE.md) have no saved
  artefact** — those measurements printed to stdout. Reproducing them means re-running the jobs.
- **Two model comparisons have no held-out test set**: the CORAL-fold runs use the validation
  split both to select the epoch and to report the metric.
- **Known biases that are disclosed, not fixed**: GC content was not matched between positives
  and negatives; paralogs cross the gene-level splits; shifted windows are far more frequent
  among negatives; some identical windows carry opposite labels.

## References and acknowledgements

- **CORAL** — [github.com/MarioCatalano99/Coral](https://github.com/MarioCatalano99/Coral),
  commit `2ad656c8`, Apache-2.0. Released weights and component-wise splits on Zenodo
  (`10.5281/zenodo.19729892`, `10.5281/zenodo.19730809`).
- **HydraRNA** — [github.com/GuipengLi/HydraRNA](https://github.com/GuipengLi/HydraRNA),
  commit `2a3f5a2`, MIT.
- **RNA-FM** and **RiNALMo-mega** — `multimolecule/rnafm`, `multimolecule/rinalmo-mega` on the
  Hugging Face Hub, at the revisions pinned in [docs/WEIGHTS.md](docs/WEIGHTS.md).
- **DNABERT-2** — `zhihan1996/DNABERT-2-117M`, used through the CORAL checkout.
- **ESM-2** — `facebook/esm2_t30_150M_UR50D`.
- **GENCODE v44** and **GRCh38.p14**; repeat annotation from the UCSC `rmsk` track; RBP motifs
  from ATtRACT and CIS-BP; protein sequences from UniProtKB.
- **ENCODE eCLIP** — the underlying crosslink data.
- **rbpkit** — `AI-for-RNA-Biology/rbpkit` (private), which produced every input table.

The input tables, the protein-state caches, the released-CORAL eCLIP scores, the frozen
DNABERT-2 and RiNALMo-mega heads, the RNA-FM checkpoint, and the probing train/validation
windows are the work of collaborators in this group and are not redistributed here. No licence
is attached to this repository yet.
