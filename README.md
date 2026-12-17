# RNA–RBP binding-site benchmark

Can pretrained RNA and protein language models, and the RNA–protein interaction models built on
them, tell **where** on an RNA a protein binds? This repository benchmarks them on local
RNA-binding protein (RBP) binding-site prediction: given an RNA window, an RBP and a candidate
nucleotide, predict whether the RBP crosslinks there in vivo. The benchmark uses ENCODE eCLIP
data for 98 RBPs in two human cell lines, HepG2 and K562.

The repository holds the code, configurations and saved results of every experiment. The full
experimental results and their discussion are in the accompanying report. This page gives the
question, the approach, the principal findings and a guide to the repository.

## Motivation

RBPs control splicing, localisation, stability and translation of RNA, and the effect of
binding depends on where in the transcript it happens. Most deep RNA–protein models are trained
to predict whether a whole RNA and a protein interact. Pretrained RNA language models are often
proposed as general-purpose features for such tasks. Neither has been tested systematically on
the finer question of which nucleotides an RBP actually binds.

The task is made deliberately hard to solve with shortcuts. Each crosslinked nucleotide is
paired with a control from the same gene, the same transcript region (CDS, UTR or intron), a
similar relative position and the same centre nucleotide. Genes are split 80/10/10 into
training, validation and test sets, so no test gene is seen during training. A model must
therefore use the local sequence around the site, not gene identity or region composition.

## Approach

The experiments fall into four groups.

- **Transfer of a pair-level model.** CORAL (Catalano et al., 2026) predicts whole RNA–protein
  interactions from DNABERT-2 and ESM-2 joined by cross-attention. We apply the released
  checkpoint zero-shot to eCLIP windows of 101 to 1,001 nt. We then retrain its interaction head
  on frozen DNABERT-2, RNA-FM, RiNALMo-mega and HydraRNA encoders, to ask whether an
  RNA-specific encoder helps.
- **Sequence context.** We give the encoder more sequence than the scored window: 1,001 nt for
  RNA-FM, and up to the whole gene or about 10,000 nt for HydraRNA. Each longer context is
  compared with a 201-nt window on the same sites.
- **Linear probing.** For each of the 63 HepG2 RBPs we fit an L2 logistic regression on the
  frozen embedding of the target nucleotide from each of the four RNA language models. A
  positional one-hot encoding of the same 201-nt window is the baseline.
- **Joint supervised model.** We adapt MuSIC (He et al., 2026), originally one model per RBP,
  into a single model trained over all 63 HepG2 RBPs. The RBP enters only through its protein
  embedding. We compare two readouts, global pooling and the centre nucleotide, and test whether
  the model uses the protein by permuting protein embeddings across RBPs.

Every comparison is made per RBP. We use paired tests across RBPs, bootstrap and t-based 95%
confidence intervals, and Holm correction for multiple comparisons. Headline numbers are the
mean over RBPs of the per-RBP test AUROC.

## Contributions

- A site-level benchmark on matched eCLIP controls with gene-disjoint splits. It covers 98 RBPs
  and 1,170,006 test sites for the transfer experiments, and 63 HepG2 RBPs for the supervised
  ones.
- A zero-shot evaluation of a pair-level interaction model at site level, across window lengths,
  RNA encoders and context lengths.
- A comparison of four RNA language models against a one-hot baseline by linear probing on the
  same sites.
- A joint multi-RBP adaptation of MuSIC with a centre-nucleotide readout and a protein
  permutation control.
- Saved results, checksums, released model weights and a single CPU-only command that rebuilds
  every statistic and figure from the saved results.

## Principal findings

1. **A pair-level model does not transfer to binding sites.** The released CORAL separates
   interacting from non-interacting pairs on its own benchmark (AUROC 0.958). On eCLIP sites
   its mean AUROC is 0.472–0.496 for every window from 101 to 1,001 nt, at or below chance.
   Retrained heads on frozen DNABERT-2, RNA-FM or RiNALMo-mega do no better (0.473–0.500).
2. **More context does not rescue it.** Encoding 1,001 nt and scoring the central 201 nt
   changes RNA-FM's AUROC by 0.000 (95% CI −0.006 to 0.006). Extending HydraRNA's context to
   4,095 or 10,239 nt changes it by −0.004 (not significant). In the shorter-gene cohort,
   1,001-nt context does raise HydraRNA by 0.027 (Holm p < 0.001), but the scores remain at
   chance.
3. **Site information is linearly accessible in RNA language models.** Target-nucleotide probes
   on RNA-FM, RiNALMo-mega and HydraRNA reach mean AUROC 0.783–0.790, which is 0.027–0.035
   above the one-hot baseline (0.755). RNA-FM beats one-hot for 62 of the 63 RBPs. DNABERT-2,
   pretrained on DNA, falls below one-hot (−0.013).
4. **The gain is modest beside the variation across RBPs.** Across all probes, RBP identity
   explains 84% of the AUROC variance and the choice of representation 13%. The gain over
   one-hot is largest for the RBPs that one-hot handles worst (Spearman ρ = −0.55).
5. **A joint supervised model does not beat the best linear probe, and ignores the protein.**
   MuSIC with the centre readout reaches 0.767 (centre-20k), 0.012 above one-hot but 0.023
   below the RNA-FM probe. Its global-pooling readout reaches only 0.681. Permuting protein
   embeddings across RBPs leaves the mean AUROC unchanged (difference 0.000), so the shared
   model behaves like an RBP-agnostic site detector.

| Approach | Trained on eCLIP | RBPs | Mean AUROC |
|---|---|---|---|
| Released CORAL, windows of 101–1,001 nt | no (zero-shot) | 98 | 0.472–0.496 |
| CORAL head on frozen DNABERT-2 / RNA-FM / RiNALMo-mega, 1,001 nt | no | 98 | 0.500 / 0.478 / 0.473 |
| Linear probe, positional one-hot | yes | 63 | 0.755 |
| Linear probe, DNABERT-2 | yes | 63 | 0.742 |
| Linear probe, HydraRNA / RiNALMo-mega / RNA-FM | yes | 63 | 0.783 / 0.786 / 0.790 |
| MuSIC, gpool-5k / centre-5k / centre-20k | yes | 63 | 0.681 / 0.763 / 0.767 |

Numbers are means over RBPs of per-RBP test AUROC. All values are recomputed from
[`figures/`](figures) by `analysis/reproduce.py`. The statistics behind each finding are in
[`figures/06_statistics_paired.csv`](figures/06_statistics_paired.csv).

| Released and retrained CORAL on eCLIP sites | Linear probes on 63 HepG2 RBPs |
|---|---|
| ![CORAL AUROC by scored window length](figures/03_transfer_auroc.png) | ![Probe AUROC by representation](figures/02_probing_auroc.png) |
| Mean AUROC over 98 RBPs with 95% CI. The dashed line is chance. | Per-RBP test AUROC. Circles show the mean with 95% CI. |

## Quick start

The analysis can be reproduced from the saved results on any machine with Python 3.13, without
a GPU, model weights, network access or private data:

```bash
git clone https://github.com/MishkaNastia/rna-rbp-benchmark.git
cd rna-rbp-benchmark
python3.13 -m venv .venv && source .venv/bin/activate
python -m pip install -r requirements-figures.txt
python analysis/reproduce.py
```

This checks the saved result CSVs against their checksums, recomputes the summaries and every
statistical test, and redraws all figures in `figures/`. It takes under a minute.

## Installation

There are three environment tiers.

- **Analysis only:** the virtual environment above (`requirements-figures.txt`).
- **Data preparation, analysis and tests** (Linux, [pixi](https://pixi.sh)): `pixi install
  --frozen`, then `pixi run python -m pytest -q`.
- **Training and inference** (Linux, NVIDIA GPU, Slurm): one conda environment per model stack
  in [`envs/`](envs), and `pixi install -e gpu` for embedding.

All data, weight and output locations are set in
[`conf/paths/default.yaml`](conf/paths/default.yaml) and can be overridden with the environment
variables `RNA_BENCHMARK_ROOT`, `RNA_BENCHMARK_EXTERNAL` and `RNA_BENCHMARK_SCRATCH`. The
environment table and the Slurm notes are in [docs/REPRODUCTION.md](docs/REPRODUCTION.md).

## Data

The binding sites come from processed ENCODE eCLIP crosslink data (Van Nostrand et al., 2016,
2020) for 98 RBPs: 63 in HepG2 and 77 in K562, 140 RBP × cell-line experiments in total. The
genome is GRCh38.p14 with GENCODE v44 annotation, and protein sequences are canonical UniProt
entries.

The per-RBP site tables (positives, matched controls and gene splits) were built by the Luisier
Lab's private `rbpkit` tool from processed crosslink files supplied by the lab. Both are
available to authorised researchers and course evaluators on request from the Luisier Lab,
University of Bern. Use the lab's prepared site tables rather than rebuilding them: the rbpkit
commit that built them was not recorded.

This repository turns the site tables into fixed-length windows centred on each candidate
nucleotide, re-derives every window from the genome as a check, and resolves the RBP protein
sequences:

```bash
pixi run python scripts/prepare_sequences.py data.split=test data.length=201
pixi run python scripts/verify_sequences.py data.split=test data.length=201
```

[docs/DATA.md](docs/DATA.md) gives the sources and versions, the rbpkit configuration and
command, the site construction, the window panels of each experiment and the full set of
preparation commands.

## Model checkpoints

Every model is listed in one manifest, [`conf/checkpoints.json`](conf/checkpoints.json), with
its source, pinned revision, SHA-256 and licence. Weights are never stored in Git. The models
trained in this project are assets of the GitHub release
[`weights-v1`](https://github.com/MishkaNastia/rna-rbp-benchmark/releases/tag/weights-v1), and
the pretrained encoders are fetched from their upstream sources. One script downloads every
file to `$RNA_BENCHMARK_ROOT` and verifies its checksum:

```bash
python scripts/download_weights.py --list                 # what exists, per experiment
python scripts/download_weights.py --trained-only         # the seven models trained here
python scripts/download_weights.py --experiment probing   # coral | eclip | context | probing | music
python scripts/download_weights.py                        # everything
```

| Models | Availability |
|---|---|
| Four CORAL heads on frozen encoders, three MuSIC models (trained here) | public, release `weights-v1` |
| Released CORAL checkpoint and pair-level folds | public, Zenodo |
| Pretrained encoders: DNABERT-2, RNA-FM, RiNALMo-mega, RiNALMo-giga, HydraRNA, ESM-2, ProtT5 | public, pinned upstream |
| Linear probes | not saved; refitting is deterministic |

[docs/CHECKPOINTS.md](docs/CHECKPOINTS.md) describes each checkpoint's training data,
selection, size and licence. It also gives the local paths, a manual download route and the
checkpoints each experiment needs.

### Linear probes

The probes are lightweight L2 logistic regressions on frozen nucleotide representations, one per
RBP and representation. Neither the fitted classifiers nor the feature scalers were serialised,
so there is nothing to download: all 315 probes are refitted from the configurations in
[`conf/probing/`](conf/probing) together with the matching site tables and embeddings, which are
lab-internal. The positional one-hot baseline needs no pretrained embeddings. Their saved
per-site predictions and metrics carry the reported results, so the statistics and figures can be
reproduced without refitting a probe or recomputing an embedding, as far as those outputs are
available. [docs/PROBING.md](docs/PROBING.md) gives the refitting instructions.

## What can be reproduced publicly

| Level | Reproduces | Needs | Access |
|---|---|---|---|
| 1. Analysis | all statistics and figures from the saved result CSVs | this repository, CPU | public |
| 2. Result CSVs | the saved CSVs from per-site predictions and training logs | lab results store | lab |
| 3. Inference | predictions from the trained models | prepared site tables, weights, GPU | weights public; site tables from the lab |
| 4. Training | CORAL heads, probes and MuSIC models | prepared site tables, GPU cluster | lab |
| 5. Dataset | the eCLIP site tables | processed eCLIP files and rbpkit | lab |

Anyone can run level 1. All code and all model weights are public, but levels 3 and 4 also need
the prepared eCLIP site tables, which are lab-internal. [docs/REPRODUCTION.md](docs/REPRODUCTION.md)
lists the command that rebuilds each result CSV and the compute cost of every step.

## Navigating the repository

| Pipeline | Implementation | Configuration | Documentation |
|---|---|---|---|
| Data preparation | [`src/data/`](src/data), [`src/verify/`](src/verify), [`src/proteins/`](src/proteins), `scripts/prepare_*.py` | [`conf/data/`](conf/data), [`conf/rbpkit/`](conf/rbpkit) | [DATA.md](docs/DATA.md) |
| CORAL transfer and retraining | [`src/coral_pipeline/`](src/coral_pipeline), [`external/coral_overlay/`](external/coral_overlay), `scripts/predict_*.py`, `scripts/train_*.py` | [`conf/coral_runs/`](conf/coral_runs) | [CORAL.md](docs/CORAL.md) |
| Sequence context | [`src/coral_pipeline/`](src/coral_pipeline), `scripts/*_context.py` | [`conf/coral_rna_fm_context.yaml`](conf/coral_rna_fm_context.yaml), [`conf/coral_hydra_rna_context.yaml`](conf/coral_hydra_rna_context.yaml) | [CORAL.md](docs/CORAL.md#3-sequence-context) |
| Linear probing | [`src/probing/`](src/probing), [`scripts/probing/`](scripts/probing) | [`conf/probing/`](conf/probing) | [PROBING.md](docs/PROBING.md) |
| MuSIC | [`src/music/`](src/music), [`src/embedding/`](src/embedding), [`external/music/`](external/music), [`scripts/music/`](scripts/music) | [`conf/music/`](conf/music), [`conf/embedding/`](conf/embedding) | [MUSIC.md](docs/MUSIC.md) |
| Model weights | [`scripts/download_weights.py`](scripts/download_weights.py) | [`conf/checkpoints.json`](conf/checkpoints.json) | [CHECKPOINTS.md](docs/CHECKPOINTS.md) |
| Statistics and figures | [`analysis/`](analysis) | [`conf/figures.sha256`](conf/figures.sha256) | [REPRODUCTION.md](docs/REPRODUCTION.md) |

```text
rna-rbp-benchmark/
├── analysis/      CPU-only analysis of the saved results; reproduce.py is the entry point
├── figures/       saved result CSVs and all figures
├── src/           library code for data, CORAL, probing, MuSIC and embeddings
├── scripts/       command-line entry points; scripts/slurm/ holds the GPU cluster jobs
├── conf/          Hydra configurations, checkpoint manifest, result checksums
├── external/      CORAL overlay and vendored MuSIC code, with their upstream licences
├── envs/          conda environments for the GPU stacks
├── metadata/      resolved RBP protein identifiers
├── appendix/      supplementary analyses
├── docs/          detailed documentation for each pipeline
└── tests/         pytest suite
```

## References

- **CORAL:** Catalano et al., *bioRxiv* 2026; github.com/MarioCatalano99/Coral (Apache-2.0).
- **MuSIC:** He et al., *Nature Communications* 2026; github.com/GALE1228/MuSIC_pretrain (MIT).
- **DNABERT-2:** Zhou et al., ICLR 2024.
- **RNA-FM:** Chen et al., 2022.
- **RiNALMo:** Penić et al., *Nature Communications* 2025. The multimolecule ports of RNA-FM and
  RiNALMo-mega are AGPL-3.0.
- **HydraRNA:** Li et al., *Genome Biology* 2025.
- **ESM-2:** Lin et al., *Science* 2023.
- **ProtT5:** Elnaggar et al., *IEEE TPAMI* 2022.
- **ViennaRNA:** Lorenz et al., 2011.
- **ENCODE eCLIP:** Van Nostrand et al., 2016, 2020.
- **rbpkit:** Luisier Lab, University of Bern.

This repository has no licence yet. Code under `external/` keeps its upstream licence.
