# CORAL inference in this repository

How we run the pretrained CORAL model with control over its stages. The original CORAL
repository (`paths.models.coral.repo`, commit `2ad656c8`) is an external dependency and is
never edited; `src/coral_pipeline/` imports its classes and functions and adapts as little as
possible. This page grows with each implemented step.

## Setup

- Settings: `conf/coral.yaml` (`model.repo`, `model.checkpoint`, `model.rna_encoder`,
  `model.protein_encoder`, `model.device`); the paths come from `conf/paths/default.yaml`.
- Environment: the CORAL conda env (torch 2.6.0, transformers 4.57.3, peft 0.18.0). Set
  `HF_HOME` to `paths.hf_cache_dir` before starting Python so ESM-2 is read from the shared
  cache.
- Tests that need the model files: `pytest -m coral` in the CORAL environment.

## 1. Loading the model (`src/coral_pipeline/loading.py`, `model.py`)

```python
from src.config import load_config
from src.coral_pipeline.loading import load_model, model_provenance

m = load_config("coral").model
model = load_model(m.repo, m.checkpoint, m.rna_encoder, m.protein_encoder, device="cpu")
model_provenance(m.repo, m.checkpoint)   # {'coral_commit': ..., 'adapter_sha256': ...}
```

`load_model` runs the calls of CORAL's `scripts/predict.py:55-65`: build `CoralPretraining`
(plain DNABERT-2 and ESM-2), add the trained adapter with `PeftModel.from_pretrained`, fold it
into the weights with `merge_and_unload()`, set eval mode. The classes are our subclasses in
`model.py`, which so far change nothing: weights and outputs are identical to the original
(`tests/test_coral_model.py`). Both encoders are CORAL's fine-tuned ones.

## 2. Tokenization (`src/coral_pipeline/tokenization.py`)

Token ids and padding come from the original functions, unchanged:

| Function | Original location | Job |
|---|---|---|
| `tokenize_for_inference` | `coral/inference.py:363-393` | sequences to unpadded token ids |
| `CoralDataCollator` | `coral/data.py:235-353` | pads a batch, returns tensors |

```python
from transformers import AutoTokenizer
from coral.inference import tokenize_for_inference
from coral.data import CoralDataCollator

rna_tokenizer = AutoTokenizer.from_pretrained(m.rna_encoder, trust_remote_code=True)
protein_tokenizer = AutoTokenizer.from_pretrained(m.protein_encoder)
examples = {"RNA_seqs": ["ACGTACGGTTAGCNA", "ACGTACGGTTAGCTAGGCTAACGTTAGC"],
            "Prot_seqs": ["MKV", "MKVLAA"]}
tokenized = tokenize_for_inference(examples, rna_tokenizer, protein_tokenizer)
features = [{k: v[i] for k, v in tokenized.items()} for i in range(2)]
batch = CoralDataCollator(rna_tokenizer=rna_tokenizer, protein_tokenizer=protein_tokenizer)(features)
```

RNA tokens are variable-length pieces (DNABERT-2 BPE); protein tokens are single residues:

```text
[CLS] A CGTA CGGTTA GC [UNK] A [SEP]                    8 tokens  (N -> [UNK])
[CLS] A CGTA CGGTTA GCTAGG CTAA CGTTA GC [SEP]          9 tokens
<cls> M K V <eos>                                       5 tokens
<cls> M K V L A A <eos>                                 8 tokens
```

| Batch tensor | Shape | Padding |
|---|---|---|
| `rna_input_ids`, `rna_attention_mask`, `rna_special_tokens_mask` | `[2, 9]` | id 3, mask 0 |
| `protein_input_ids`, `protein_attention_mask`, `protein_special_tokens_mask` | `[2, 8]` | id 1, mask 0 |

CORAL does not change the sequences (no uppercasing, no U/T conversion) and truncates only
when `max_rna_length` / `max_protein_length` (in tokens) are given.

**Our addition: nucleotide offsets.** CORAL never asks which nucleotides an RNA token covers.

```python
from src.coral_pipeline.tokenization import rna_offset_mapping

rna_offset_mapping(rna_tokenizer, examples["RNA_seqs"])[0]
# [(0, 0), (0, 1), (1, 5), (5, 11), (11, 13), (13, 14), (14, 15), (0, 0)]
```

Entry `i` is `(start, end)` of token `i` (`sequence[start:end]`), lined up with
`tokenized["rna_input_ids"]`, unpadded. `[CLS]` and `[SEP]` have `(0, 0)`; `N` is one `[UNK]`
with a 1-nt span. Recognise special tokens by position or id, not by the special-tokens mask
of other tokenizer methods, which can also flag `[UNK]`. Proteins need no offsets: token `i`
is residue `i - 1`.
