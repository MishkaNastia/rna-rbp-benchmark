# Full-length HydraRNA CORAL variant

misaac's variant (`docs/CORAL.md` §7) replaces CORAL's DNABERT-2 with a frozen RNA-FM. RNA-FM
reads at most 1,024 nucleotides, so he cuts an RNA into 1,001-nt windows, scores each window
and pools the window scores of a pair. This variant replaces the RNA encoder with
**HydraRNA**, which reads up to 10,240 nucleotides, so every RNA of CORAL's folds (at most
5,999 nt) goes through in **one forward pass**: no windows, no pooling, one prediction per
RNA–protein pair. Everything else is misaac's: the saved protein states of CORAL's
fine-tuned ESM-2, CORAL's protein projection, cross-attention, pooler and classifier, his
initialization, loss and hyperparameters.

| part | what it is | trained |
|---|---|---|
| RNA encoder | HydraRNA (`HydraAttRNA12`, 1,024-d, at most 10,240 nt) | no |
| RNA projection | linear 1,024 → 768 | yes |
| protein states | saved states of CORAL's fine-tuned ESM-2, not projected (640-d) | no |
| protein projection | linear 640 → 768 | yes |
| cross-attention, pooler | CORAL's `CrossModalityEncoder` (2 layers) and `BertPooler`, new weights | yes |
| classifier | linear 768 → 2 | yes |

## The model

HydraRNA (`github.com/GuipengLi/HydraRNA`, commit `2a3f5a2`, MIT) is a masked language model
pretrained on RefSeq and RNAcentral. Twelve layers of 1,024 dimensions; layers 6 and 12 are
flash-attention multi-head attention, the other ten are the bidirectional Hydra state-space
mixer. It has no positional embedding, and `max_positions` is 10,242 — that is, 10,240
nucleotides plus `<s>` and `</s>`. `encoder.extract_features` returns `[batch, N+2, 1024]`.

Verified from the checkpoint itself (not just the paper): `arch HydraAttRNA12`, `n_layer 12`,
`encoder_embed_dim 1024`, `Att_layers [5, 11]`, `max_positions 10242`, 84,176,852 parameters
in 147 float32 tensors, none holding NaN or Inf.

```text
Models/HydraRNA/weights/HydraRNA_model.pt
  sha256 2e04d134840df546a0eb5396b6a0ff8fd52b3d4b7daf8713f1ac641e0dbf87ff
  336,791,962 bytes
```

The authors publish no checksum, so this one is ours, recorded so a later re-download can be
compared against it. `HydraRNA_model_V2.pt` is for the secondary-structure task and is not used.

## Why HydraRNA gets its own environment

Its vendored fairseq pins `hydra-core>=1.0.7,<1.1` and `omegaconf<2.1` (`fairseq/setup.py`),
while this repository's configs need Hydra 1.3; and its Hydra mixer (mamba-ssm triton kernels)
and its MHA (flash-attention, which asserts float16 or bfloat16) are CUDA-only and
half-precision only, so it cannot run on a CPU or in the test suite.

The encoder is frozen, so its output never changes during training. It is therefore run **once
per unique RNA, in its own environment, and cached**, exactly as misaac did for CORAL's protein
tower. This removes the version conflict, lets training run with no HydraRNA and no GPU on the
RNA side, and for fold 256 costs 4,664 forward passes instead of 278,440 (27,844 pairs × 10
epochs), about 60× less. Fold 256 (train and val together) holds 27,844 pairs over 4,664 unique
RNAs — disjoint between train and val — and 6,298,628 RNA tokens, so the cache is **12.9 GB**
at float16.

`scripts/hydrarna/` is the only code that runs in that environment. Those scripts take plain
arguments instead of a Hydra config (they cannot read one); the sbatch wrappers resolve the
paths from `conf/coral_hydra_rna.yaml` in our environment and pass them in, so no path is
hard-coded. This is the one deliberate exception to the "every entry point is a Hydra script"
rule in `CLAUDE.md`.

```bash
sbatch scripts/slurm/install_hydra_rna_env.sbatch    # build coral-hydra-rna (CPU, ~1 h)
sbatch scripts/slurm/verify_hydra_rna.sbatch         # check it before caching (rtx4090, 20 min)
```

The installer (`scripts/hydrarna/install_env.sh`) follows HydraRNA's own
`install_hydrarna_env.sh` (python 3.9.12, torch 2.3.1+cu118, mamba-ssm 2.2.2, flash-attn 2.6.1,
transformers 4.44.0) with two differences: the CUDA extensions come from the upstream prebuilt
wheels of the same versions instead of being compiled (minutes instead of about an hour; only
`fused_dense_lib`, which has no wheel, is still built from the flash-attention v2.6.1 source),
and fairseq is installed from a copy of the clone so the clone stays pristine.

## The RNA state cache

`src/coral_pipeline/hydra_rna.py` holds the format, written by `RNAStateWriter` and read by
`RNAStateStore` / `load_fold_rna_states`:

```text
<paths.coral_hydra_rna_states_dir>/<split>_fold_<n>/
    embeddings.bin    float16, [total_tokens, 1024], RNAs one after another
    manifest.json     how it was made, and per RNA its offset, token count and sequence SHA-256
```

- Written one RNA at a time, so nothing is held in memory, and **without padding**: HydraRNA
  zeroes padded positions only between layers while its depthwise convolution and bidirectional
  scan still run over them, so a padded batch is not guaranteed to equal a single sequence.
- The manifest is written only when the writer is closed, so an interrupted job leaves a store
  that cannot be read by mistake.
- **An RNA of N nucleotides must bring exactly N+2 states.** The writer checks this for every
  RNA and `load_fold_rna_states` checks it again for the whole fold, which is what rules out a
  silently truncated encoding. A sequence above `rna.max_length` is an error, never truncated.
- Float16 because HydraRNA's kernels require half precision, so nothing is lost; read back as
  float32.

The cache always keeps `<s>` and `</s>`, as misaac's RNA-FM path keeps RNA-FM's special tokens.
Whether training reads them is `rna.use_special_tokens`, a reader setting: `false` drops them on
read and **needs no new cache**. Asking for them from a cache written without them is refused.

## Status

Steps done: the model side and the cache format (`src/coral_pipeline/hydra_rna.py`,
`tests/test_coral_hydra_rna.py`); the HydraRNA clone, the verified checkpoint, the environment
installer and the verification job.

Still to come: run the two jobs above, then the caching job, then
`src/coral_pipeline/train_hydra_rna.py` with the fold and training settings of
`conf/coral_rna_fm.yaml` (10 epochs, one pair per step, lr 1e-5, 5 % warm-up, bfloat16, seed 42,
fold `componentwise_splits_60_80`/256) and its scripts.

Full-length memory is the open risk: CORAL's RNA self-attention is quadratic in the RNA, so the
worst pair (5,999 RNA × 1,251 protein tokens) puts 0.86 GB in a single attention tensor in
bfloat16, several per attention and twice over for the two cross layers, all kept for backward.
CORAL's architecture stays unchanged; if an rtx4090 (24 GB) is not enough the answer is an h100
or gradient checkpointing on the cross layers, decided from a measurement, not an estimate.
