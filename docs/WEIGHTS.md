# Weights and provenance

Four trained heads are versioned with Git LFS. Run `git lfs pull` and
`shasum -a 256 -c archive/checkpoints.sha256` from the repository root.
The offline figures do not load checkpoints. For the native pipeline,
put the four folders from `checkpoints/` under `$RNA_BENCHMARK_ROOT/checkpoints/`
or set `BENCHMARK_WEIGHTS` to the absolute path of the checkout's checkpoints.
Overlay jobs use `CHECKPOINT_ROOT`. Keep the native CORAL clone separate
from the one modified by the overlay installer.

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
    └── coral_hydra_rna/componentwise_splits_60_80/fold_256/   epoch-3.pt
```

The paths come from `conf/paths/default.yaml` (`models.*`, `hf_cache_dir`, `checkpoint_dir`)
and, for the probing encoders, from `conf/probing/{config,embed}.yaml`.
