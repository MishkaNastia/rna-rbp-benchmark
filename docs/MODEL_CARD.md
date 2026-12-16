---
license: mit
tags:
  - biology
  - rna
  - rna-protein-interaction
---

# CORAL interaction head on a frozen HydraRNA encoder

The cross-attention head of [CORAL](https://github.com/MarioCatalano99/Coral) retrained on top
of a **frozen** [HydraRNA](https://github.com/GuipengLi/HydraRNA) RNA encoder, on CORAL's own
RNA–protein interaction data. It is the only checkpoint of the `rna-rbp-benchmark` project that
is ours to publish; the other three frozen-encoder heads in that study were trained by a
collaborator and are not distributed.

Not a general-purpose model. It exists to answer one question: does replacing CORAL's
LoRA-adapted DNA encoder with a full-length RNA encoder change what the interaction head can
do?

## What was trained

| | |
|---|---|
| RNA encoder | HydraRNA, commit `2a3f5a2`, **frozen**; states cached as float16 |
| Protein tower | ESM-2 `facebook/esm2_t30_150M_UR50D` with CORAL's LoRA adapter, **frozen**, read from a state cache |
| Trained parts | a `Linear(1024→768)` projection, two cross-modality layers, the pooler and the classifier — 40,271,618 parameters |
| Data | `componentwise_splits_60_80` fold 256 of CORAL's benchmark: 24,100 train / 3,744 validation pairs, RNA- and protein-disjoint between the two |
| Objective | pairwise BCE on the pooled margin |
| Optimisation | lr 1e-5, 10 epochs, 5 % warm-up, parent batch size 1, bfloat16 |
| Hardware | one NVIDIA H100, 1 h 48 min |
| Selected epoch | **3**, the highest validation MCC |

## Validation metrics (fold 256)

| epoch | accuracy | F1 (positive class) | MCC |
|---|---:|---:|---:|
| **3 (published)** | **0.7543** | **0.7758** | **0.5182** |
| 10 (last) | 0.6565 | 0.5767 | 0.3380 |

## Limitations, stated plainly

- **Not a held-out estimate.** The epoch was chosen on the same `val.csv` that these numbers
  are reported on. CORAL's benchmark has no test split for this fold.
- **One run.** One fold, one seed, no replicate, and the run is not reproducibly seeded
  (importing `multimolecule` resets torch's seed).
- **The protein tower is not independent of the data.** It comes from CORAL's released adapter,
  which was fitted on a different fold whose positive pairs overlap this fold's validation
  positives: 1,320 of 1,872 (70.5 %) of them appear as positive training pairs there.
- **The frozen backbone is partly trained.** HydraRNA's released weights record
  `num_updates = 48688` of `max_update = 200000`, with validation disabled, so "HydraRNA is the
  weakest of the four encoders on this task" is confounded with its backbone being the least
  trained.
- **It does not transfer to crosslink-site prediction.** On matched eCLIP windows the whole
  family of CORAL variants scores at or below chance; see the repository's figures 3 and 4.

## Files

| file | what |
|---|---|
| `epoch-3.pt` | the published checkpoint, 161,126,551 B, sha256 `d68663a392361add51a3862d0bbde4b530f64666a3a9c7149f701df3585d3ca2` |
| `epoch-1.pt` … `epoch-10.pt`, `resume.pt` | every saved epoch, for the training curve (uploaded only with `--all`) |

## Use

```bash
export RNA_BENCHMARK_ROOT=/path/to/rna_benchmark
bash scripts/download_trained_weights.sh      # fetches epoch-3.pt and checks its sha256
```

The code that loads and scores it is in the `rna-rbp-benchmark` repository
(`src/coral_pipeline/`, `conf/coral_hydra_rna.yaml`, `docs/HYDRARNA.md`). It needs the
`coral-hydra-rna` conda environment (Python 3.9, mamba-ssm, flash-attn).

## Citation and licence

CORAL (Apache-2.0) and HydraRNA (MIT) keep their own licences and citations; this checkpoint
contains trained weights for the head only, on top of a frozen copy of HydraRNA. Training data:
CORAL's published RNA–protein interaction benchmark (Zenodo `10.5281/zenodo.19730809`).
