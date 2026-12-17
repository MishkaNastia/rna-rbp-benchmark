# Checkpoint inventory

The single machine-readable manifest is [`conf/checkpoints.json`](../conf/checkpoints.json).
[`scripts/download_weights.py`](../scripts/download_weights.py) reads it. This page explains
each entry. Every SHA-256 below was computed on the file in the lab store, and every trained
file was matched to its run by the training record stored alongside it (`arguments.txt`,
`metrics.csv`, training log), not by its filename.

## Trained by us (7 files, 0.80 GB in total)

| Name | Architecture | Experiment | Base models | Training data | Selection | Size | SHA-256 (prefix) | Hosted |
|---|---|---|---|---|---|---|---|---|
| `coral_dnabert2` | CORAL head: RNA projection → 768, 2 bidirectional cross-attention layers, pooler, classifier (≈40 M parameters; trainable part only) | pair-level validation, eCLIP transfer | DNABERT-2-117M (frozen) + released CORAL's LoRA ESM-2 150M protein states (frozen) | CORAL component-wise 60/80 fold 256: 24,100 train / 3,744 val pairs | max val MCC: epoch 3 of 10 (0.582) | 160 MB | `88858447…` | GitHub release `weights-v1` |
| `coral_rna_fm` | same head | as above, plus RNA-FM context | RNA-FM (multimolecule/rnafm) | same | epoch 4 (0.617) | 160 MB | `b0c65ca6…` | GitHub release `weights-v1` |
| `coral_rinalmo_mega` | same head | as above | RiNALMo-mega (multimolecule/rinalmo-mega) | same | epoch 4 (0.536) | 160 MB | `ad0e5538…` | GitHub release `weights-v1` |
| `coral_hydra_rna` | same head | pair-level validation, HydraRNA context | HydraRNA (commit 2a3f5a2, `HydraRNA_model.pt`) | same | epoch 3 (0.518) | 161 MB | `d68663a3…` | GitHub release `weights-v1` |
| `music_gpool_5k` | MuSIC CNN + cross-attention, upstream global-pooling readout | MuSIC | RiNALMo-giga + RNAfold (inputs) and ProtT5-XL (inputs) | 63 HepG2 RBPs, 5,000 windows/class/RBP: 630,000 train / 157,500 val | max val AUROC: phase-2 epoch 9 (0.6858) | 54 MB | `c918859f…` | lab store; not yet publicly hosted |
| `music_centre_5k` | same, centre readout | MuSIC | same | same | epoch 11 of 16 run (0.7570) | 54 MB | `c16f8ed8…` | not yet publicly hosted |
| `music_centre_20k` | same, centre readout | MuSIC | same | 20,000 windows/class/RBP cap: 2,511,080 train / 157,500 val | epoch 14 of 15 (0.7707) | 54 MB | `eded356d…` | not yet publicly hosted |

Notes:

- **CORAL heads** are dictionaries `{'trainable_state_dict', 'arguments'}`. The encoder weights
  are not included, and loading them needs the base encoders listed. All four were trained with
  AdamW at lr 1e-5, linear decay with 5% warm-up, 10 epochs, seed 42, 1,001-nt windows with
  stride 500, and the log-mean-exp pair margin. The training arguments are archived in
  [`conf/coral_runs/`](../conf/coral_runs). Their per-epoch
  metrics are in [`figures/01_validation_epochs.csv`](../figures/01_validation_epochs.csv).
- **Publishing the MuSIC heads.** The four CORAL heads are served from the GitHub release
  `weights-v1` of this repository; the three MuSIC heads are the only assets not yet there, and
  `scripts/download_weights.py --experiment music` fails for them with a message saying so and
  quoting the expected SHA-256. Two routes are open and neither has been taken yet: add the three
  files to the `weights-v1` release, which needs no new account and makes every checkpoint come
  from one place; or publish them in a Hugging Face model repository, which gives the weights a
  citable home of their own. Either way the `source` entries in
  [`conf/checkpoints.json`](../conf/checkpoints.json) replace the placeholder, and the digests
  must not change: they are what the downloader verifies, and they are the ones in the table
  above. Redistribution has still to be authorised by the lab, because the heads were trained on
  unpublished eCLIP-derived data.

  | Release asset | Source file on the lab store |
  |---|---|
  | `music_gpool_5k-epoch-9.pth` | `checkpoints/music/gpool_5k/model_best.pth` |
  | `music_centre_5k-epoch-11.pth` | `checkpoints/music/centre_5k/model_best.pth` |
  | `music_centre_20k-epoch-14.pth` | `checkpoints/music/centre_20k/model_best.pth` |

  Until then the heads are available from the authors on request, and everything else MuSIC needs
  (RiNALMo-giga, ProtT5-XL) is public and downloads already.
- **MuSIC files** are plain `state_dict`s. `gpool` and `centre` have identical parameter names
  and shapes, so a checkpoint loads strictly into either readout. **Always pass `--readout`.**
  [`tests/music/test_model.py`](../tests/music/test_model.py) loads all three strictly.
  Their training histories are in [`figures/05_music_training.csv`](../figures/05_music_training.csv).
- `music_gpool_5k` was initialised from a phase-1 checkpoint (`music_gpool_5k_pretrain`,
  upstream warm-up schedule, best epoch 26). That phase-1 file is not needed for any reported
  number and is not distributed.

## Pretrained models (not re-hosted, pinned upstream)

| Name | Used by | Source | Pinned revision | Licence | Required for |
|---|---|---|---|---|---|
| `coral_repo` | CORAL code | github.com/MarioCatalano99/Coral | `2ad656c8` | Apache-2.0 | Levels 2–3, CORAL |
| `coral_released` | released CORAL (LoRA DNABERT-2 + ESM-2 adapter, epoch 9) | Zenodo 24465806 | record files, member SHA-256 | Apache-2.0 | eCLIP transfer, window sweep |
| `coral_splits` | CORAL pair folds | Zenodo 24466337 | member SHA-256 | Zenodo record terms | CORAL retraining / validation |
| `dnabert2` | DNABERT-2-117M | HF zhihan1996/DNABERT-2-117M | `7bce263b` | Apache-2.0 | CORAL, probes |
| `rna_fm` | RNA-FM | HF multimolecule/rnafm | `7d6e73ad` | AGPL-3.0 (port) | CORAL, context, probes |
| `rinalmo_mega` | RiNALMo-mega (≈150 M, 640-d) | HF multimolecule/rinalmo-mega | `5e3a682e` | AGPL-3.0 (port) | CORAL, probes |
| `esm2` | ESM-2 150M (protein tower of the released CORAL) | HF facebook/esm2_t30_150M_UR50D | `a695f604` | MIT | CORAL protein states |
| `hydra_rna_repo` | HydraRNA code | github.com/GuipengLi/HydraRNA | `2a3f5a26` | MIT | context, probes |
| `hydra_rna` | HydraRNA weights | authors' Google Drive | SHA-256 `2e04d1…` | MIT (code) | context, probes |
| `rinalmo_giga` | RiNALMo-giga (≈650 M, 1,280-d) | authors' Google Drive | SHA-256 `cd93c3…` | Apache-2.0 | MuSIC RNA embeddings |
| `prott5` | ProtT5-XL-UniRef50 | HF Rostlab/prot_t5_xl_uniref50 | `973be27c` | AFL-3.0 (card) | MuSIC protein embeddings |

**RiNALMo-mega and RiNALMo-giga are different models.** CORAL and the probes use
*RiNALMo-mega* (about 150 M parameters, 640-d embeddings, the multimolecule port). MuSIC uses
*RiNALMo-giga* (about 650 M parameters, 1,280-d embeddings, the authors' original weights), as in
published MuSIC. Results from the two are not interchangeable.

The full revisions and checksums are in the manifest.

## Not saved

- **Linear probes.** The 315 logistic-regression probes (63 RBPs × 5 representations) were not
  serialised. Their per-site test predictions, metrics and regularisation sweeps are kept in the
  lab store (`linear_probing/results/<RBP>/<features>/`). Refitting is deterministic (lbfgs) but
  requires the frozen embeddings.
- **Projection layers and LoRA adapters** have no separate files. The CORAL projections are part
  of the head checkpoints above. The only LoRA adapter is the released CORAL one, which is
  fetched from Zenodo.

## Downloading

```bash
export RNA_BENCHMARK_ROOT="$HOME/rna_benchmark"
python scripts/download_weights.py --list                 # what exists, per experiment
python scripts/download_weights.py --trained-only         # our heads only
python scripts/download_weights.py --experiment probing   # one experiment's assets
python scripts/download_weights.py --model rinalmo_giga   # one asset
python scripts/download_weights.py                        # everything
```

Files already present with the right checksum are skipped. A mismatch, an unreachable source or
an entry still marked `PENDING` is reported by name at the end, and the script exits non-zero.
Zenodo has refused automated downloads (HTTP 403). If that happens, save the two archives by
hand and pass `--archives /path/to/folder`. Hugging Face and Drive sources need
`pip install huggingface_hub gdown`.
