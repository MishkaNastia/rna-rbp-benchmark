# Data availability and preprocessing

This page covers where the inputs come from, how the per-RBP site sets were built, and which
parts a reader without lab access can reproduce.

## What is public and what is not

| Component | Access | Where |
|---|---|---|
| Saved numerical results behind every figure and table | public, in this repository | [`figures/*.csv`](../figures), checksums in [`conf/figures.sha256`](../conf/figures.sha256) |
| CORAL pair-level folds (component-wise 60/80) | public | Zenodo record 24466337, fetched by `scripts/download_weights.py --model coral_splits` |
| Pretrained encoders and trained heads | public (see [CHECKPOINTS.md](CHECKPOINTS.md)) | `scripts/download_weights.py` |
| Raw ENCODE eCLIP data | public upstream (ENCODE portal) | Van Nostrand et al. 2016, 2020 |
| Processed eCLIP crosslink GFFs, sample manifests | **lab-internal** | supplied by the Luisier Lab |
| GRCh38.p14 genome FASTA, GENCODE v44 annotation | public upstream | GENCODE release 44 |
| `rbpkit` (dataset builder) | **private repository** | `github.com/AI-for-RNA-Biology/rbpkit` |
| Prepared per-RBP site sets (`clip_processed/`, `sequences/`) | **lab-internal** | lab store, on request |
| Per-site predictions (CORAL eCLIP scores, probe and MuSIC predictions) | lab store (on request) | `$RNA_BENCHMARK_ROOT/{CORAL/results,linear_probing/results,predictions/music}` |

**Requesting access.** Authorised evaluators can ask the Luisier Lab (University of Bern) for
read access to the processed eCLIP GFFs, the manifests, the `rbpkit` repository and the prepared
site sets. Access to the lab's cluster storage is separate from GitHub access. Never commit these
inputs to this repository.

## Sources and versions

- **eCLIP**: processed ENCODE eCLIP crosslink-count GFFs for **98 RBPs** in HepG2 and K562
  (140 RBP × cell-line units). Only replicate 1 defines positives. Controls are excluded near
  crosslinks from **both** replicates.
- **Genome**: GRCh38.p14 (`GRCh38.p14.genome.fa` plus `.fai`).
- **Annotation**: GENCODE v44. Each candidate is assigned to CDS, 5′ UTR, 3′ UTR or intron.
- **Proteins**: 111 RBP sequences resolved by [`scripts/prepare_proteins.py`](../scripts/prepare_proteins.py)
  (canonical human UniProtKB entries; the 1,024-residue ESM-2 limit leaves 111). The ESM-2 input FASTA has SHA-256
  `fbdb049622f5fd20ef953c4d89cd1a9b9b14edd495f2c1f0ef63793ec0e76b5f`.

Set `RNA_BENCHMARK_EXTERNAL` to the folder that holds the genome, annotation and GFFs.
[`conf/paths/default.yaml`](../conf/paths/default.yaml) lists the expected sub-paths.

## rbpkit: the dataset builder

`rbpkit` maps the crosslinks to strand-oriented gene sequences, draws matched controls and splits
by gene. Everything downstream (the CORAL windows, the probe sites and the MuSIC windows) reads
its output.

- **Upstream:** `github.com/AI-for-RNA-Biology/rbpkit` (private; request access through the lab).
- **Version used:** **not recorded directly.** Every dataset report has `run.git_commit = null`
  and `run.rbpkit_version = "0.1.0"`, because the working copy that built the data had no `.git`.
  It can nevertheless be bracketed: all 299 dataset reports were written on 28-29 November 2026,
  the last upstream commit before that date is `e93aef9b087de534f46739480b4eae177e50834f`
  (27 November 2026), and the only later commits (`e520a92`, `914572e`, 4 December 2026) touch
  `README.md` and three shell wrappers, not the `rbpkit` package itself. The dataset-building code
  is therefore identical to `e93aef9b` and to current upstream `HEAD`. This is inference from
  timestamps and diffs, not a recorded build commit.
- **Configuration:** the two files in [`conf/rbpkit/`](../conf/rbpkit) set the following:
  - `splits: [80, 10, 10]`, `split_by: gene`, `seed: 42`
  - `neg_exclusion_nt: 512`
  - `max_pos: 150000`, `positive_selection: random`
  - matching on centre base, gene, gene region and relative region position
    (`match_region_position: 10`)
  - `backfill: false`, `replicate_sites: separate`

  Every report records the same configuration.
- **Command** (run from an rbpkit clone with its own locked environment, after copying both
  YAML files to `configs/prepare/`):

  ```bash
  for config in configs/prepare/hg38_eCLIP_*_usable_rigorous.yaml; do
    for rbp in $(sed -n 's/^rbp_filter: \[\(.*\)\]$/\1/p' "$config" | tr ',' ' '); do
      pixi run --locked python -m rbpkit.prepare --config-dir configs/prepare \
        --config-name "$(basename "$config" .yaml)" "rbp_filter=[$rbp]"
    done
  done
  ```

- **Expected output:**
  `$RNA_BENCHMARK_ROOT/clip_processed/eCLIP_<cell_line>/<RBP>/rep1_{train,val,test}.parquet`
  plus `rep1_report.json`. This repository reads only that layout.

**Use the lab's prepared sets rather than rebuilding them.** Because the build commit is unknown,
a rebuild may not reproduce the same sites. To reproduce the reported numbers, start from the
lab's `clip_processed/` copy. It holds the seed-42 splits the experiments used. Do not
regenerate the splits.

## Site construction (what rbpkit does)

- **Positive:** a nucleotide with at least one replicate-1 crosslink, capped at 150,000 per RBP
  and cell line (random selection).
- **Control:** a nucleotide at least 512 nt from any crosslink of the same RBP and cell line
  (either replicate). Controls are drawn by capacity within (gene, region, relative region
  position, centre nucleotide) groups. A positive with no available control is dropped, so the
  classes are 1:1 by construction. Controls are assay-derived; they are not confirmed
  non-binding sites.
- **Split:** genes are assigned 80/10/10 to train/val/test with seed 42, independently for each
  RBP and cell line. Homology-aware splitting (`split_by: homology`) exists but was not used.
  The reports record cross-split homologues (for example K562 RBFOX2: 851 of 2,828 test genes).

## Windows (this repository)

[`scripts/prepare_sequences.py`](../scripts/prepare_sequences.py) cuts a window of odd length
`L = 2W + 1` around each site from the gene sequence. At gene ends the window shifts and the
true site offset is kept. [`scripts/verify_sequences.py`](../scripts/verify_sequences.py)
re-derives every window independently.

| Experiment | Windows | Split, cell lines | RBPs | Sites |
|---|---|---|---|---|
| CORAL eCLIP transfer | 101, 201, 401, 801, 1,001 nt | test, HepG2 + K562 | 98 | 1,170,006 common to all eight runs |
| Context, RNA-FM | 201-nt readout inside a 1,001-nt input | test, HepG2 + K562 | 98 | 1,170,006 |
| Context, HydraRNA short genes | 201 nt, 1,001 nt, full gene (1,001–10,240 nt genes) | test | 98 | 13,398 |
| Context, HydraRNA long genes | 201, 1,001, 4,095, 10,239 nt (genes > 10,240 nt) | test | 98 | 99,957 scored of 99,960 sampled |
| Linear probes | 201 nt | train/val/test, HepG2 | 63 | 515,370 test |
| MuSIC | 201 nt | train/val/test, HepG2 | 63 | 515,398 held-out (test) |

The probe and MuSIC test panels come from the same 63 HepG2 test splits, but the counts differ
by 28 windows. The cause has not been traced; each pipeline applies its own small exclusions.

## Commands in this repository

```bash
export RNA_BENCHMARK_ROOT=/path/to/rna_benchmark          # holds clip_processed/
export RNA_BENCHMARK_EXTERNAL=/path/to/reference          # genome, annotation, GFFs
for length in 101 201 401 801 1001; do
  pixi run python scripts/prepare_sequences.py data.split=test data.length="$length"
  pixi run python scripts/verify_sequences.py data.split=test data.length="$length"
done
for split in train val; do
  pixi run python scripts/prepare_sequences.py data.split="$split" data.length=201
done
pixi run python scripts/prepare_proteins.py 'proteins.steps=[validate]' proteins.registry_dir=metadata/rbp_registry
```

The team prepared the windows with revision `a4f5082` of the writer. The writer in this
repository is the later `5de6ea7`. For exact input identity, request the lab's prepared
`sequences/` folder and its reports rather than rewriting them.
