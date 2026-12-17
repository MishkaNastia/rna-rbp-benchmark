# This is NOT stock MuSIC — read this before `README.md`

`README.md` in this folder is **upstream's own**, written by the MuSIC authors.
It describes the published model. This tree is that model **with changes**, plus
files we added. Anyone comparing against "MuSIC from the paper" needs to know
which of the two they are running.

Put here by collaborator B, 2026-12-16. Upstream is
`GALE1228/MuSIC_pretrain`, MIT — see `LICENSE`, which is theirs and unchanged.

> **Corrected 2026-12-16.** An earlier version of this file claimed exactly one
> upstream file was modified. That was wrong: it compared against our vendored
> working copy rather than against the download, and missed the change to
> `data_gerenate/annotation_tools.py` and a padding-mask argument in
> `model_code/model.py`. Both diffs below are now taken against the upstream
> source as downloaded.

## Two upstream files are modified

Established by comparing every source file in this folder against the upstream
download (GALE1228/MuSIC_pretrain, commit 69eaf9a7). Everything else is
untouched: `main.py`, `utils.py`, `RBP_embedding.py`, `train_code/`,
`RNAtools/`, `command_line/`, the rest of `data_gerenate/` and the rest of
`model_code/`.

| file | patch | what |
|---|---|---|
| `model_code/model.py` | `lab_changes/model.py.patch`, 145 lines | the readout, a padding mask, and one speed change |
| `data_gerenate/annotation_tools.py` | `lab_changes/annotation_tools.py.patch`, 22 lines | a path bug fix |

Both patches have been verified to replay: applied to the upstream download,
each reproduces the file in this folder byte for byte.

### `model_code/model.py` — three changes, one of which matters

**1. The readout (the one that changes results).** Upstream's RNA encoder ends
in `AdaptiveAvgPool1d(1)`, which averages the window's 201 positions into a
single vector **before** the cross-attention. The attention then runs with one
query over the protein's residues: it can choose which residues matter, never
which nucleotides, because only one position is left, and a mean is not
invertible so no later layer recovers it.

That is a poor fit for the labelling scheme. The label is not a property of the
window as a whole, it is the status of the window's **centre nucleotide**. After
averaging, a motif at the centre and the same motif at position 10 are
indistinguishable — and the negatives are drawn from the same gene and region
type as the positives, so their motif composition is similar by construction,
which is precisely the only thing a mean preserves.

`CNN.__init__` therefore takes a `readout` argument:

| value | behaviour |
|---|---|
| `gpool` | upstream's, unchanged. **Reproduces the published architecture exactly.** |
| `centre` | all 201 positions kept, every nucleotide queries the protein, prediction read from the centre position |

Worth +0.08 held-out AUROC (0.6809 → 0.7631 at equal data).

**2. A key padding mask.** `Interaction.forward` takes
`p_key_padding_mask` and passes it to the cross-attention. Upstream does not,
because it trains one model per RBP, so every protein in a batch is the same one
and there is nothing to pad. We train one model over 63 RBPs at once, so a batch
mixes proteins of different lengths, padded to the longest (977 residues).
Without the mask the attention would attend to padding. This is required by the
joint setting, not an improvement on upstream's own setting.

**3. `need_weights=False`** on the cross-attention. A pure speed change with
**no effect on the arithmetic**: the weights were computed and discarded, and
asking for them forces `MultiheadAttention` onto its slow path and materialises
a `[B, Lr, Lp]` tensor — negligible at `Lr = 1`, 201 times larger at `Lr = 201`.

### `data_gerenate/annotation_tools.py` — a path bug fix, no effect on results

The helper itself is not tracked: compile it once with
`g++ -O2 -o external/music/data_gerenate/fold_str_annotion/parse_secondary_structure_v2 external/music/data_gerenate/fold_str_annotion/parse_secondary_structure_v2.cpp`.

Upstream hard-codes the helper binary as
`"./data_gerenate/fold_str_annotion/parse_secondary_structure_v2"`, which only
resolves when the process runs from the repository root. From any other working
directory the subprocess raises `FileNotFoundError`, the surrounding `except`
swallows it into `return None`, and the caller then dies on *"object of type
'NoneType' has no len()"* — after RNAfold has already spent its time folding.
Job array 24749344 lost all 63 tasks that way. The path is now resolved relative
to the module. Same binary, same output.

## Which readout goes with which checkpoint

The saved files are plain state dicts and `gpool` and `centre` have the same parameter
names and shapes, so `load_state_dict` does **not** catch a mismatch: a checkpoint loads
strictly into either readout and is then scored with the wrong one. Always pass the
readout explicitly:

| `checkpoints/music/...` | `--readout` |
|---|---|
| `gpool_5k/model_best.pth` | `gpool` |
| `centre_5k/model_best.pth` | `centre` |
| `centre_20k/model_best.pth` | `centre` |

`gpool` is the default in `CNN.__init__`, so an upstream caller that knows
nothing about the argument keeps upstream's behaviour. Our own entry points
(`scripts/music/train.py`, `scripts/music/score.py`) default to `centre`, and record the
readout in the checkpoint fingerprint so a `gpool` checkpoint cannot silently
resume into a `centre` run.

## Files we added (no upstream counterpart)

- `src/music/` — dataset, loader, training loop, checkpointing and protein-embedding
  batching for training one model over 63 RBPs at once. Upstream trains one model
  per RBP.
- `scripts/music/train.py`, `scripts/music/score.py` — our entry points.

These carry no upstream code, so they appear in no patch.

## Not copied here

`pretrained_model/RNA/` in the upstream download holds the RiNALMo weights
(2.6 GB) and is not reproduced in this folder. `python scripts/download_weights.py --model
rinalmo_giga` fetches them from the RiNALMo authors and checks the SHA-256.
