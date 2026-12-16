# MuSIC, trained jointly over the 63 HepG2 RBPs

MuSIC (He et al.) predicts whether an RNA window is bound by a given RBP from a RiNALMo
sequence embedding, an RNAfold structure annotation and a ProtT5 protein embedding, combined
by cross-attention. **No weights are published**, so every number here comes from training it
ourselves on `clip_processed`'s own gene-grouped splits, which is also what makes the results
comparable with Michael's per-RBP probes and with CORAL.

Upstream trains one model per RBP. This is a single model over all 63 HepG2 RBPs at once,
with the RBP's identity supplied only through its ProtT5 embedding — which is what lets the
project ask whether representing RBP identity explicitly helps at all.

## Layout

```
music/            the MuSIC tree: upstream code (MIT, see music/LICENSE) plus joint/
jobs/             SLURM scripts, one per task
*.py              data preparation, embedding, staging and benchmarking
```

## Running these outside this lab's storage

The scripts and SLURM jobs here keep absolute paths as **defaults**, overridable by two
environment variables, so nothing has to be edited to run them elsewhere:

| Variable | Default | What it points at |
|---|---|---|
| `MUSIC_WORK` | `/storage/research/dbmr_luisierlab/temp/vhohenesche` | code, envs, run outputs, RBP lists |
| `MUSIC_DATA` | `/storage/scratch/dbmr_luisierlab/vhohenesche/music_data/within_species` | the per-RBP HDF5 RNA-embedding tree (`music_data_20k/...` for the 20 k run) |
| `MUSIC_CODE` | `$SLURM_SUBMIT_DIR/scripts/vhohenesche/music` | the code the jobs run — **this repository**, so a clone is self-contained |

```bash
MUSIC_WORK=/my/work MUSIC_DATA=/my/data sbatch scripts/vhohenesche/music/jobs/score_heldout.sbatch <w> <o>
```

Until 2026-12-16 the jobs ran the untracked twin in `temp/vhohenesche/code/`, so a clone
of this repository could not execute them at all. They now `cd` into this repo's own
`music/` tree, which was verified to be the same code: every difference against the tree
that produced the published numbers is a ruff auto-fix with no behavioural effect
(`int(len(y))` → `len(y)`, `state['model'] if 'model' in state else state` →
`state.get('model', state)`, string annotations unquoted, `import torch.nn as nn` →
`from torch import nn`), confirmed by comparing the parsed syntax trees.

One trap came with that move: `--readout` did not exist when the four `*_joint` /
`overfit_check` jobs were written, and its default in this tree is `centre`. Those four
now pass `--readout gpool` explicitly, because `load_state_dict` fails on a checkpoint
trained with the other graph. `score_heldout.py` also takes `--expect-auroc`, which makes
a scoring run assert its own result against a known figure.

Three scripts take their own variables for the same reason: `RNA_BENCHMARK_ROOT` and
`MICHAEL_DIR` (`make_rbp_splits.py`), `MUSIC_RESULTS` (`plot_music_train_val.py`) and
`LAB_ROOT` (`embed_prott5_music.py`). `RNA_BENCHMARK_ROOT` is the same variable
`conf/paths/default.yaml` uses, so it carries the same meaning across the repo.

This stage does **not** use Hydra, unlike `src/` — see `docs/HANDOFF.md` ("Open
questions") for why that deviation was kept. The protein-embedding stage *does* have a
conforming Hydra version: use `src/embedding/prott5.py` + `scripts/slurm/embed_prott5.sbatch`,
not the `embed_prott5_music.*` pair here, which is kept only as the record of the run that
produced the embeddings.

`music/` is **vendored third-party code with our additions**, not something written here:

| Path | Origin |
|---|---|
| `music/model_code/`, `train_code/`, `data_gerenate/`, `pretrained_model/` | upstream `GALE1228/MuSIC_pretrain`, unmodified except `model_code/model.py` |
| `music/joint/` | ours: multi-RBP dataset, protein embedding stack, checkpointing, train/eval loops |
| `music/train_joint.py`, `score_heldout.py`, `overfit_check.py` | ours |

## The one change to upstream's model

`model_code/model.py` takes a `readout` argument. Everything else about the architecture is
upstream's, and both settings have the same 13.50 M parameters — the change is structural,
not a matter of capacity.

- **`gpool`** — upstream's. `AdaptiveAvgPool1d(1)` averages the window's 201 positions into
  one vector, which then becomes the *query* of the cross-attention, so the attention matrix
  is `[B, 1, Lp]`: it can choose which protein residues matter, never which nucleotides.
- **`centre`** — keeps the 201 positions, so the attention matrix is `[B, 201, Lp]` and the
  prediction is read at index `L//2`.

`centre` exists because `gpool` is misaligned with how the data is labelled. The label is not
a property of the window: `end_col - start_col == 1` for all 50,424 annotated sites, and
`sequences/L201` uses `window=100, length=201`, so the window is `pos ± 100` and the label is
the status of its **centre nucleotide**. After averaging, a motif at the centre and the same
motif at position 10 give the same number — and the negatives are drawn from the same gene and
region type as the positives, so their motif composition is similar by construction. The mean
preserves exactly the signal the negatives were built to match.

Pass `--readout gpool` to reproduce upstream's architecture; it is the control, not dead code.

## Results so far

Held-out split (`heldout.fa`), 515,398 windows over 63 RBPs, scored once. Full tables in
`results/`.

| | readout | avg AUROC over RBPs | avg AUPRC | balanced acc. | F1 macro |
|---|---|---|---|---|---|
| `music_joint/joint63_finetune` | gpool | 0.6809 | 0.6753 | 0.6304 | 0.6190 |
| `music_201_b/joint63_centre` | centre | **0.7631** | 0.7409 | 0.6839 | 0.6773 |

Matched pair on validation, identical in everything but the readout (jobs 25027127/25027128):
**0.7570** for `centre` against **0.6678** for `gpool`.

**The identity control is the project's actual answer.** Permuting the protein embeddings
between RBPs — each protein keeps its index but receives another's residues — costs 0.0165
AUROC under `gpool` and **−0.0005** under `centre`. So the apparent benefit of representing
RBP identity disappears once the RNA pathway can use position: it was compensating for a
weakened RNA representation, not contributing protein information. Run it with
`--identity-control`.

## Running

Submit from the repo root. The scripts still carry absolute paths into
`temp/vhohenesche/` for the feature caches, which live on scratch and are far too large for
git (627 GB for the 5,000-cap cache, 1.29 TB for the 20,000 one).

```bash
# one model, 63 RBPs, node-local staging of the feature cache
sbatch --export=ALL,READOUT=centre scripts/vhohenesche/music/jobs/train_201b_staged.sbatch

# score a checkpoint once on the held-out split, with the identity control and a
# threshold sweep, in a single pass over the cache
sbatch scripts/vhohenesche/music/jobs/score_201b.sbatch <weights.pth> <out.json> \
       --readout centre --identity-control --calibrate
```

Weights (`*.pth`, 52–155 MB) and prediction dumps (`*.npz`) are deliberately not committed;
only the metric tables are.
