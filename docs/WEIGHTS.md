# Model weights

No weights are kept in this repository, in Git or in Git LFS. Pretrained encoders are fetched
from their official sources; the checkpoints trained here are published separately.

```bash
bash scripts/download_pretrained_weights.sh     # the encoders, from their official sources
bash scripts/download_trained_weights.sh        # the checkpoints trained in this project
```

Both scripts read `RNA_BENCHMARK_ROOT` (default `/storage/research/dbmr_luisierlab/projects/rna_benchmark`)
and write under it. Each takes a model name so that only what is needed is downloaded.

## Pretrained encoders (not ours)

Each keeps its own licence and citation. The revision column is the exact version the reported
runs used; where none was recorded, that is said so.

| Model | Source | Revision used | Fetched by |
|---|---|---|---|
| RNA-FM | Hugging Face `multimolecule/rnafm` | `7d6e73ad3b48e042b378f9a788a56ccb4d573a27` | the script |
| RiNALMo-mega | Hugging Face `multimolecule/rinalmo-mega` | `5e3a682eb856148fe81f12a25301962c9ffaf0ed` | the script |
| ESM-2 (150M) | Hugging Face `facebook/esm2_t30_150M_UR50D` | snapshot `a695f6045e2e32885fa60af20c13cb35398ce30c` | the script |
| DNABERT-2 (117M) | `zhihan1996/DNABERT-2-117M`, bundled inside the CORAL clone | not recorded | with the CORAL clone |
| CORAL code | GitHub `MarioCatalano99/Coral`, Apache-2.0 | commit `2ad656c8` | by hand |
| CORAL weights `coral-epoch-9` | Zenodo, concept DOI `10.5281/zenodo.19729892` | version 3 | by hand |
| CORAL benchmark splits | Zenodo, concept DOI `10.5281/zenodo.19730809` | the version with MD5 `d1761be…` (record `10.5281/zenodo.24466337`) | by hand |
| HydraRNA code | GitHub `GuipengLi/HydraRNA`, MIT | commit `2a3f5a2` | by hand |
| HydraRNA weights | the authors' Google Drive folder, named in the clone's `weights/download_url.txt` | sha256 `2e04d134840df546a0eb5396b6a0ff8fd52b3d4b7daf8713f1ac641e0dbf87ff` (our copy) | by hand |

CORAL and HydraRNA need a browser, so `download_pretrained_weights.sh` prints their addresses
and the folders to put them in rather than fetching them.

## Checkpoints trained here

| Checkpoint | What it is | Size | sha256 |
|---|---|---|---|
| `coral_hydra_rna/componentwise_splits_60_80/fold_256/epoch-3.pt` | the HydraRNA-CORAL head the reported results use (best validation epoch) | 161,126,551 B | `d68663a392361add51a3862d0bbde4b530f64666a3a9c7149f701df3585d3ca2` |
| the same folder's `epoch-1.pt` … `epoch-10.pt`, `resume.pt` | every saved epoch and the resume state, for the training curve | 2.0 GB together | — |

`download_trained_weights.sh` fetches `epoch-3.pt` by default and the whole set with `--all`.

Two things are **not** ours to publish:

- `checkpoints/coral_rna_fm/componentwise_splits_60_80/fold_256/epoch-4.pt`, the frozen RNA-FM
  CORAL head, was trained by a collaborator (it is the reference our port was checked against).
  It is on this machine but is not published here. Its best fold-256 validation metrics were
  accuracy 0.8032, F1 0.8198, MCC 0.6170 — validation-selected results from one fold, not a
  multi-fold or test claim. sha256: `epoch-4.pt`
  `b0c65ca6767781bf6be0ada7b78c5167985bfc1d205b5e4cabeac151e5111d97`, its `metrics.csv`
  `b7e6e76572cdd5048993ecc65825af21a0cf14d4b1c63f10be8974dd36637d23`, its `arguments.txt`
  `60c0dfe8f145014c321eb46089cf8a745479db533ebe86a1b0b1855de2dcebfb`.
- The frozen DNABERT-2 and RiNALMo-mega heads, and the released-CORAL eCLIP scores, are also
  that colleague's runs.

The linear probes are **not** saved as models: the probing step writes each probe's predictions,
metrics and the C sweep (`metrics.json`, `predictions.parquet`, `sweep.csv`), but never the
fitted coefficients. There is therefore no probe checkpoint to publish, and a probe is
reproduced by refitting it, which takes minutes on CPU from the saved embeddings.

## Expected layout

```
$RNA_BENCHMARK_ROOT/
├── Models/
│   ├── Coral/                     the CORAL clone (not pip installed; added to sys.path)
│   │   ├── checkpoints/coral-epoch-9/
│   │   ├── DNABERT-2-117M/
│   │   └── data/{datasets,rbd}/
│   └── HydraRNA/{weights,dict}/
├── protein_embedding/
│   └── huggingface_cache/hub/     RNA-FM, RiNALMo-mega, ESM-2 snapshots
└── checkpoints/
    └── coral_hydra_rna/componentwise_splits_60_80/fold_256/   epoch-*.pt, resume.pt
```

The paths come from `conf/paths/default.yaml` (`models.*`, `hf_cache_dir`, `checkpoint_dir`)
and, for the probing encoders, from `conf/probing/{config,embed}.yaml`.

## Publishing

**Nothing has been uploaded.** The upload is prepared and waits for a decision:

| piece | state |
|---|---|
| the upload itself | `scripts/upload_trained_weights.sh` — a dry run by default; it uploads only with `--upload` and only after the prompt is answered `yes` |
| the model card | `docs/MODEL_CARD.md` — what the head is, how it was trained, its validation numbers and its five stated limitations |
| the checksum gate | the script refuses to publish `epoch-3.pt` unless its sha256 matches the value above |
| the download path | `scripts/download_trained_weights.sh` already points at `luisierlab/rna-rbp-benchmark-coral-hydra-rna` and verifies the same checksum |

```bash
bash scripts/upload_trained_weights.sh             # says exactly what would be sent, sends nothing
huggingface-cli login                              # a token with write access
bash scripts/upload_trained_weights.sh --upload    # then confirm at the prompt
bash scripts/download_trained_weights.sh --list    # verify the round trip afterwards
```

If a different repository name is used, pass it as `HF_REPO` to both scripts and change the
default at the top of each.

Deciding whether the colleague's checkpoints may be published is a separate question, and needs
their agreement.

## What a reader outside this group cannot get

The download scripts cover the pretrained encoders and our own checkpoint. These are **not**
obtainable from them, and every step that needs one is marked in
[REPRODUCIBILITY.md](REPRODUCIBILITY.md):

| missing | consequence |
|---|---|
| the collaborator's frozen DNABERT-2, RNA-FM and RiNALMo-mega heads | their arms of figures 1 and 3 cannot be recomputed from the model; their saved metrics are in `figures/*.csv` |
| the released-CORAL eCLIP scores (`<root>/CORAL/results/`, 179 GB) | figure 3's five-length ladder cannot be rescored; its metrics are in `figures/*.csv` |
| the rbpkit input tables | no window set can be rebuilt from the raw eCLIP data |
| the ESM-2 LoRA protein-state cache | no CORAL variant can be scored at all |
| DNABERT-2's exact revision | not recorded; it comes inside the CORAL clone |
