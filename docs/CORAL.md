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
model_provenance(m.repo, m.checkpoint)  # {'coral_commit': ..., 'adapter_sha256': ...}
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
examples = {
    "RNA_seqs": ["ACGTACGGTTAGCNA", "ACGTACGGTTAGCTAGGCTAACGTTAGC"],
    "Prot_seqs": ["MKV", "MKVLAA"],
}
tokenized = tokenize_for_inference(examples, rna_tokenizer, protein_tokenizer)
features = [{k: v[i] for k, v in tokenized.items()} for i in range(2)]
batch = CoralDataCollator(rna_tokenizer=rna_tokenizer, protein_tokenizer=protein_tokenizer)(
    features
)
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

## 3. Precomputed encoder states (`src/coral_pipeline/model.py`)

Originals: `Coral.forward` (`coral/model.py:554-584`: RNA encoder, protein encoder, projection,
cross encoder, pooler) and `CoralPretraining.forward` (`coral/model.py:617-696`: backbone,
heads, softmax). Our two `forward` methods are the original text plus two optional arguments.
Every added line is marked in the code: `# + misaac` (taken from misaac's modified CORAL copy)
or `# + ours`; unmarked lines are the original.

| Argument | From | Shape | Effect |
|---|---|---|---|
| `protein_hidden_states` | misaac | `[batch, protein_tokens, 640]`, **not projected** | the protein encoder is not run; `protein_batch` only needs `attention_mask` |
| `rna_hidden_states` | ours | `[batch, rna_tokens, 768]` | the RNA encoder is not run; `rna_batch` only needs `attention_mask` |

Both exist on the full model `model(...)` and on the backbone `model.bert(...)`.

```python
# Saved protein states (paths.coral_protein_states), one RBP for the whole batch.
entry = torch.load(cfg.paths.coral_protein_states, weights_only=True)["embeddings"]["QKI"]
rows = rna_batch["input_ids"].shape[0]
predictions, probabilities, cross_attentions, self_attentions = model(
    rna_batch,
    {"attention_mask": entry["attention_mask"].unsqueeze(0).expand(rows, -1)},
    output_attentions=True,
    protein_hidden_states=entry["last_hidden_state"].unsqueeze(0).expand(rows, -1, -1),
)
interaction_probability = probabilities[:, 1]
```

- The projection 640 -> 768 is applied inside `forward`, once. States that are already
  projected (768) are refused, so it cannot be applied twice.
- The states must be padded to the batch length and come with the matching mask. Values at
  padded RNA positions do not influence the real positions or the pooled output.
- States with a wrong shape, hidden size or device raise `ValueError`.
- Left at `None`, both calls are identical to the original (`tests/test_coral_model.py`).
- Differences from misaac's copy: he edited CORAL's `model.py` in place and added an
  `encode_proteins` method; here the clone is untouched and the original encoder call stays
  inline. His call `model(rna_batch, {"attention_mask": mask}, output_attentions=True,
  protein_hidden_states=states)` works unchanged. `protein_batch` has no `None` default here.

## 4. Saved protein states (`src/coral_pipeline/proteins.py`)

`load_protein_states(cache_path, fasta_path, rbp, protein_tokenizer)` returns the saved
encoder states of one RBP from `paths.coral_protein_states`, after checking that they were
computed from that RBP's sequence in `paths.rbp_fasta`.

| Key | Shape | Content |
|---|---|---|
| `last_hidden_state` | `[P, 640]` | states of CORAL's fine-tuned ESM-2, not projected |
| `input_ids` | `[P]` | token IDs of the FASTA sequence (equal to the saved ones) |
| `attention_mask` | `[P]` | all ones |
| `special_tokens_mask` | `[P]` | 1 at `<cls>` and `<eos>` |

```python
protein = load_protein_states(
    cfg.paths.coral_protein_states, cfg.paths.rbp_fasta, "QKI", protein_tokenizer
)
rows = rna_batch["input_ids"].shape[0]
predictions, probabilities = model(
    rna_batch,
    {"attention_mask": protein["attention_mask"].unsqueeze(0).expand(rows, -1)},
    protein_hidden_states=protein["last_hidden_state"].unsqueeze(0).expand(rows, -1, -1),
)
```

- Refused with `ValueError`: an RBP missing from the FASTA or from the states file, states
  that are not `[tokens, hidden]`, a FASTA sequence whose sha256 differs from the saved one,
  saved token IDs that differ from a fresh tokenization.
- The tensors are on the CPU and unbatched; the caller moves and repeats them.
- Origin: the FASTA reader is CORAL's `read_fasta`; the checks are those of misaac's
  `predict_window_attention_profiles.py` (lines 194-219); the sha256 check is ours.

## 5. Scoring the windows of one RBP (`src/coral_pipeline/predict.py`)

```bash
python scripts/predict_coral.py predict.rbp=QKI                      # L201 test windows
python scripts/predict_coral.py predict.rbp=QKI data.length=401 predict.max_rna_tokens=null
python scripts/predict_coral.py predict.rbp=QKI --cfg job --resolve  # check the config only
```

This is misaac's `scripts/misaac/coral/predict_window_attention_profiles.py` as a task of this
repository: same tokenization, batches, model call, profiles, columns and file layout.

- Input: `<paths.rbp_sequences_dir>/<RBP>/<data.split>.parquet`.
- Output: `<paths.coral_runs_dir>/<RBP>/` with `part-XXXXXX.parquet` (input columns,
  `interaction_probability`, `prediction`, `protein_to_rna_profile`, `rna_to_protein_profile`,
  `rna_token_count`, `protein_token_count`, `attention_heads`), `skipped_overlength/`,
  `processed_shards/`, `metadata.json`, `complete.json`. misaac's finished runs are in
  `paths.coral_attention_dir`; nothing is written there.
- An interrupted run continues after its last finished shard; a finished run does nothing.

| Setting (`predict.`) | Default | Meaning |
|---|---|---|
| `rbp` | required | one RBP per run |
| `batch_size` | 4 | windows per model call |
| `rows_per_shard` | 512 | rows per output file |
| `max_rna_tokens` | 512 | windows with more RNA tokens are skipped; `null` = no limit |
| `seed` | 42 | random seed |

`max_rna_tokens` is an experimental restriction, not a model limit. 512 is the value misaac's
runs took from DNABERT-2's `max_position_embeddings`, but DNABERT-2 uses relative positions
(ALiBi): a 600-token RNA is scored when the limit is `null` (tested). The real limits are GPU
memory and CORAL's training range (RNAs below 6000 nt). The files keep misaac's names for the
limit (`max_position_embeddings`, `rna_max_position_embeddings`) so they compare directly;
`metadata.json` also has it as `max_rna_tokens`.

`score_sequences(model, rna_tokenizer, sequences, protein, batch_size, max_rna_tokens)` is the
scoring loop without files, for notebooks: it returns the probabilities, predictions and
attention profiles of a list of sequences against one protein from `load_protein_states`.

On the cluster (one RBP per job, GPU):

```bash
sbatch scripts/slurm/predict_coral.sbatch QKI                         # L201 test windows
sbatch --qos=job_debug --time=00:20:00 scripts/slurm/predict_coral.sbatch QKI   # quick test
sbatch scripts/slurm/predict_coral.sbatch PTBP1 data.length=401
```

The job activates the conda env `coral`, which must contain `hydra-core` (installed with pip).
`scripts/predict_coral.py` sets `HF_HOME` to `paths.hf_cache_dir` unless it is already set.

## 6. Writing the protein states (`save_protein_states` in `src/coral_pipeline/proteins.py`)

```bash
python scripts/cache_coral_protein_states.py protein_states.output=<new file>.pt
```

Encodes every protein of `protein_states.fasta` (default `paths.rbp_fasta`) with CORAL's
fine-tuned ESM-2 and writes the file layout that `load_protein_states` reads, plus a
`<output>.json` summary. It is the `main` of the `cache_finetuned_protein_embeddings.py` that
misaac added to his CORAL copy, with the values from `cfg.protein_states` (`batch_size` 4,
`max_protein_length` 1250, `seed` 42). The default output is the existing file
(`paths.coral_protein_states`); an existing file is never overwritten, so name another one.
The protein sequences themselves come from the task `proteins`
(`python scripts/prepare_proteins.py`, see `docs/INPUT_REGISTRY.md`).
