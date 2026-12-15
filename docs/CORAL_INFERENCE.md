[Full report workflow](../final_report/README.md)

# Reproducing published CORAL inference

This repository supplies the benchmark-specific preparation, attention-profile
export, and localization analysis scripts.  It does **not** redistribute upstream weights or raw benchmark data.  A user needs a local checkout of the authors'
[CORAL repository](https://github.com/MarioCatalano99/Coral), its released
weights, and their own authorized sequence data.

The workflow uses the authors' published `coral-epoch-9` model.  It does not
train CORAL on this benchmark.

## Required components

| Component | Obtain from | Purpose |
| --- | --- | --- |
| CORAL source | `https://github.com/MarioCatalano99/Coral` | Defines CORAL's bidirectional cross-attention architecture and inference code. |
| `checkpoints/coral-epoch-9/adapter_model.safetensors` and JSON files | CORAL's published download | Author-trained LoRA adapters plus saved CORAL cross-attention, projection, and classifier weights. |
| DNABERT-2 weights | CORAL setup | RNA encoder and tokenizer. |
| `facebook/esm2_t30_150M_UR50D` | Hugging Face, fetched by CORAL | Base protein encoder. |
| RNA windows and RBP sequences | Your authorized data storage | Inputs to the benchmark evaluation. |

The checkpoint is an adapter checkpoint, not a standalone model.  Both base
encoders and the CORAL source code are required to reconstruct the released
model.  Do not add any of these downloaded model binaries to this GitHub
repository: GitHub's normal file-size limit would reject the checkpoint, and
the upstream authors already publish the authoritative copies.

## One-time setup

Clone CORAL and follow its setup instructions to create its environment and
download the DNABERT-2 and `coral-epoch-9` weights:

```bash
git clone https://github.com/MarioCatalano99/Coral.git /path/to/Coral
git -C /path/to/Coral checkout 2ad656c8b4cb85697920d9241c2baa43a7a39357
python scripts/misaac/coral/install_rna_fm_overlay.py --coral-repo /path/to/Coral
cd /path/to/Coral
conda env create -f environment.yml
conda activate coral
pip install -e .
# Follow CORAL's README to download DNABERT-2 and checkpoints/coral-epoch-9.
```

`pip install -e .` is important: the scripts in this repository import the
canonical `coral` package from that checkout.  On a machine without internet
access, copy the already downloaded `coral-epoch-9` directory, DNABERT-2
weights, and the Hugging Face ESM-2 snapshot through an approved channel.

## Inputs

For attention-profile inference, prepare one Parquet file per RBP and split.
Each row needs at least:

```text
RBP, seq, label, clip_index
```

`seq` is the fixed-length RNA window and `clip_index` is the zero-based index
of the candidate nucleotide in that window.  The repository's sequence
preparation stage creates these fields.  Attention-profile inference also
needs a protein FASTA and a cache of LoRA-adapted ESM-2 token states.  Generate
that cache once per unique protein with:

```bash
python scripts/misaac/protein_embedding/cache_coral_lora_states.py \
  --coral-repo /path/to/Coral \
  --input-fasta /path/to/rbp_proteins.fasta \
  --output /path/to/coral_esm2_lora_states.pt \
  --device cuda
```

The cache is optional for ordinary CORAL inference, but the all-window
attention exporter requires it so repeated RBP encoding is not needlessly
recomputed.

## Save all-head attention profiles

Run this command using the CORAL environment.  It loads the released
`coral-epoch-9` weights, not a model trained in this repository:

```bash
python scripts/misaac/coral/predict_window_attention_profiles.py \
  --parquet /path/to/windows/RBP_NAME/test.parquet \
  --rbp RBP_NAME \
  --protein-fasta /path/to/rbp_proteins.fasta \
  --protein-embedding-cache /path/to/coral_esm2_lora_states.pt \
  --output-dir /path/to/results/eclip_l201_test_attention_profiles \
  --weights /path/to/Coral/checkpoints/coral-epoch-9 \
  --rna-encoder /path/to/Coral/DNABERT-2-117M \
  --device cuda
```

For every RNA window, the output stores final-layer profiles for every head:

- `protein_to_rna_profile`: RNA-token profile after averaging protein-query
  residues; use this for RNA crosslink-site localization.
- `rna_to_protein_profile`: protein-residue profile after averaging RNA-query
  tokens; use this for protein-residue/domain analysis.

Full residue-by-nucleotide matrices are intentionally not stored because they
are too large at benchmark scale.  The profiles and output directory are
regenerable and should remain outside Git.

## Evaluate crosslink-site localization

The localization script maps DNABERT-2 BPE token offsets back to nucleotides.
For each head, it asks whether attention density at `clip_index` distinguishes
observed eCLIP crosslinks from matched controls:

```bash
python scripts/misaac/coral/analyze_attention_site_localization.py \
  --results-dir /path/to/results/eclip_l201_test_attention_profiles \
  --output-dir /path/to/results/eclip_l201_attention_localization \
  --rna-encoder /path/to/Coral/DNABERT-2-117M
```

The generated `metrics.csv` contains per-RBP, macro-RBP, and pooled
candidate-site AUROC/AUPRC for every head.  `calibration.csv` bins attention
enrichment and reports observed crosslink frequency within the matched test
candidates.  These are conditional benchmark measurements, not genome-wide
crosslink probabilities.
