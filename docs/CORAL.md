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
Every added line is marked in the code: `# + collaborator` (taken from the collaborator's modified CORAL copy)
or `# + ours`; unmarked lines are the original.

| Argument | From | Shape | Effect |
|---|---|---|---|
| `protein_hidden_states` | the collaborator | `[batch, protein_tokens, 640]`, **not projected** | the protein encoder is not run; `protein_batch` only needs `attention_mask` |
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
- Differences from the collaborator's copy: he edited CORAL's `model.py` in place and added an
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
- Origin: the FASTA reader is CORAL's `read_fasta`; the checks are those of the collaborator's
  `predict_window_attention_profiles.py` (lines 194-219); the sha256 check is ours.

## 5. Scoring the windows of one RBP (`src/coral_pipeline/predict.py`)

```bash
python scripts/predict_coral.py predict.rbp=QKI                      # L201 test windows
python scripts/predict_coral.py predict.rbp=QKI data.length=401 predict.max_rna_tokens=null
python scripts/predict_coral.py predict.rbp=QKI --cfg job --resolve  # check the config only
```

This is a collaborator's `predict_window_attention_profiles.py` as a task of this
repository: same tokenization, batches, model call, profiles, columns and file layout.

- Input: `<paths.rbp_sequences_dir>/<RBP>/<data.split>.parquet`.
- Output: `<paths.coral_runs_dir>/<RBP>/` with `part-XXXXXX.parquet` (input columns,
  `interaction_probability`, `prediction`, `protein_to_rna_profile`, `rna_to_protein_profile`,
  `rna_token_count`, `protein_token_count`, `attention_heads`), `skipped_overlength/`,
  `processed_shards/`, `metadata.json`, `complete.json`. the collaborator's finished runs are in
  `paths.coral_attention_dir`; nothing is written there.
- An interrupted run continues after its last finished shard; a finished run does nothing.

| Setting (`predict.`) | Default | Meaning |
|---|---|---|
| `rbp` | required | one RBP per run |
| `batch_size` | 4 | windows per model call |
| `rows_per_shard` | 512 | rows per output file |
| `max_rna_tokens` | 512 | windows with more RNA tokens are skipped; `null` = no limit |
| `seed` | 42 | random seed |

`max_rna_tokens` is an experimental restriction, not a model limit. 512 is the value the collaborator's
runs took from DNABERT-2's `max_position_embeddings`, but DNABERT-2 uses relative positions
(ALiBi): a 600-token RNA is scored when the limit is `null` (tested). The real limits are GPU
memory and CORAL's training range (RNAs below 6000 nt). The files keep the collaborator's names for the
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
the collaborator added to his CORAL copy, with the values from `cfg.protein_states` (`batch_size` 4,
`max_protein_length` 1250, `seed` 42). The default output is the existing file
(`paths.coral_protein_states`); an existing file is never overwritten, so name another one.
The protein sequences themselves come from the task `proteins`
(`python scripts/prepare_proteins.py`, see `docs/INPUT_REGISTRY.md`).

## 7. Frozen RNA-FM variant (`src/coral_pipeline/rna_fm.py`, `train_rna_fm.py`)

A second model, trained from scratch on CORAL's own dataset, not on our eCLIP windows. It is a
collaborator's RNA-FM overlay of the CORAL repository, ported into this package; the original
overlay is theirs and is not redistributed here. Only the RNA-FM backbone is ported: their two
other backbones (`dnabert2`, `rinalmo-mega`) were not part of what they shared.

| part | what it is | trained |
|---|---|---|
| RNA encoder | RNA-FM (`multimolecule/rnafm`, 640-d, at most 1024 nt) | no |
| RNA projection | linear 640 → 768 | yes |
| protein states | saved states of CORAL's fine-tuned ESM-2, not projected (640-d) | no |
| protein projection | linear 640 → 768 | yes |
| cross-attention, pooler | CORAL's `CrossModalityEncoder` (2 layers) and `BertPooler`, new weights | yes |
| classifier | linear 768 → 2 | yes |

Long RNAs: `tile_rna_sequence` cuts an RNA into windows of `chunks.window_length` (1001 nt)
every `chunks.stride` (500 nt); the last window ends at the end of the RNA. Each window is
scored against the protein; the margin of a window is logit 1 minus logit 0, and
`normalized_logsumexp_pool` turns the margins of a pair into one,
`logsumexp(margins) - log(number of windows)`. The loss is binary cross-entropy on that
margin; a pair is predicted as interacting when it is at least 0.

Environment (separate from `coral`, because `multimolecule` needs a newer PyTorch):

```bash
conda env create -f envs/coral-rna-fm.yml     # see docs/WEIGHTS.md for the weights it reads
```

The CORAL clone is not installed into it; `add_coral_repo` puts it on the import path.
RNA-FM is read from `paths.hf_cache_dir`, pinned to the commit `model.rna_fm_revision`
(`7d6e73ad…`, the snapshot the collaborator's run used), so a change on the Hugging Face hub does not
change the model.

Inputs (`conf/coral_rna_fm.yaml`, `conf/paths/default.yaml`):

- `fold.dir`: `train.csv` and `val.csv` of one CORAL fold (`paths.models.coral.datasets`;
  default `componentwise_splits_60_80`, fold 256: 24,100 and 3,744 pairs, RNAs of 15 to
  5,999 nt, half of the pairs positive). Columns `RNA_id`, `Protein_id`, `labels`, `RNA_seqs`,
  `Prot_seqs`.
- `fold.protein_states`: the states of the fold's 2,380 proteins, written by the collaborator's cache
  job (`paths.coral_fold_states_dir`, 2.4 GB). `load_fold_protein_states` refuses a file that
  was not made with `model.protein_encoder`, that is projected or of another size, that lacks
  a protein of the fold, or whose states were computed from another sequence (SHA-256 of
  `Prot_seqs`). The file records the LoRA adapter only by its path, in the collaborator's CORAL copy;
  that adapter file has the same SHA-256 as ours (`paths.models.coral.checkpoint`).

Training and validation:

```bash
# coral-rna-fm env, from the repo root (src is not installed in that env, hence PYTHONPATH)
PYTHONPATH=. python scripts/train_coral_rna_fm.py          # 10 epochs, fold 256
PYTHONPATH=. python scripts/evaluate_coral_rna_fm.py       # validation pairs, the collaborator's epoch 4
sbatch scripts/slurm/train_coral_rna_fm.sbatch             # about 33 min per epoch (rtx4090)
sbatch --time=00:30:00 scripts/slurm/train_coral_rna_fm.sbatch evaluate
```

`train_rna_fm(cfg)` writes `epoch-<N>.pt` after every epoch to
`<paths.coral_rna_fm_checkpoint_dir>/<split>/fold_<n>/` and `metrics.csv` (loss, accuracy, F1,
MCC per epoch and phase) and `arguments.txt` to `<paths.coral_rna_fm_results_dir>/<split>/fold_<n>/`.
A checkpoint has the collaborator's format, `{"trainable_state_dict", "arguments"}`: only the trained
weights, so a run cannot be resumed and the job uses the normal queue. `evaluate_rna_fm(cfg)`
loads `evaluate.checkpoint` (default: the collaborator's selected epoch 4 in
`paths.coral_rna_fm_reference_dir`) and returns the validation row.

Differences from the collaborator's script: values from the config; checkpoints and results in two
folders under our paths; `arguments.txt` is YAML; no progress bar; the protein states are
checked once before training.

## 8. Full-length HydraRNA variant

A third model: the same CORAL interaction head on a frozen **HydraRNA** encoder, which reads a
whole RNA in one pass, so there are no windows and no pooling. See `docs/HYDRARNA.md`.

## 9. RNA-FM context experiment (`src/coral_pipeline/rna_fm_context.py`, `rna_fm_context_compare.py`)

Does RNA-FM's view of the surrounding sequence help? For each eCLIP test site, the frozen
RNA-FM of the trained CORAL–RNA-FM checkpoint (section 7, the collaborator's epoch 4) encodes the
1001-nt window once. The head (cross-attention, pooler, classifier) then scores three inputs
against the saved eCLIP protein states (section 4):

| input | RNA states given to the head |
|---|---|
| `context` | the 201 nucleotide states around the site, cut from the encoding of the 1001-nt window |
| `window` | the same 201 nt encoded alone, `<cls>` and `<eos>` dropped |
| `whole_window` | all 1003 states of the 1001-nt window with `<cls>`/`<eos>`, as in training (scores only) |

The 201 nt are `extract_window(window, clip_index, 100)`: centred on the site, and shifted
inward at a gene end exactly as `prepare` shifts its windows. They are therefore the prepared
L201 windows: the comparison checks this for every site and stops on a mismatch. `context` and
`window` see the same nucleotides; only what the encoder saw differs.

The windows come from the raw split files, made in memory by `process_file` one file at a time;
nothing intermediate is written.

```bash
# coral-rna-fm env, from the repo root (src is not installed in that env, hence PYTHONPATH)
PYTHONPATH=. python scripts/predict_coral_rna_fm_context.py "preprocessing.files=[{cell_line: HepG2, rbp: QKI}]"
sbatch --array=0-62 scripts/slurm/predict_coral_rna_fm_context.sbatch                           # HepG2
sbatch --array=0-76 scripts/slurm/predict_coral_rna_fm_context.sbatch "data.cell_lines=[K562]"  # K562
sbatch scripts/slurm/compare_coral_rna_fm_context.sbatch    # after the arrays (CPU, pixi env)
```

Each array task scores one source file (`context.file_index`) on the preemptable queue. A killed
task resumes after its last finished shard if every setting in `metadata.json` is unchanged
(`batch_size` and the protein-states path are recorded there but not compared). A finished file
is skipped if its result settings (`RESULT_SETTINGS` in `rna_fm_context_compare.py`: lengths,
precision, profile dtype, checkpoint SHA-256, RNA-FM and its revision, protein encoder) are
those of the config, and refused otherwise. A variant therefore needs its own
`paths.coral_rna_fm_context_dir`, and its comparison its own
`paths.coral_rna_fm_context_results_dir`.

Output: `<paths.coral_rna_fm_context_dir>/<cell_line>/<RBP>/rep<N>/` contains:

- `context/` and `window/`: `part-XXXXXX.parquet` files with
  - the 17 site columns of the DNABERT-2 runs, `slice_start` and `slice_clip_index`;
  - `margin` (logit 1 − logit 0, float32), `interaction_probability` = sigmoid(margin) and
    `prediction` = margin ≥ 0;
  - `protein_to_rna_profile` (12 heads × 201) and `rna_to_protein_profile` (12 heads ×
    residues), from the last cross layer, in float16;
  - the token counts;
  - in `context/` only, `whole_window_margin` and `whole_window_probability`.
- `processed_shards/` (one marker per finished shard) and `complete.json`.
- `metadata.json`: the settings (the SHA-256 of the checkpoint and of the source file, the
  RNA-FM revision, the CORAL commit, the package versions, ...), counts and checks.

| Setting (`context.`) | Default | Meaning |
|---|---|---|
| `checkpoint` | `${evaluate.checkpoint}` | trained head and projections (the collaborator's epoch 4) |
| `slice_length` | 201 | nt around the site given to the cross-attention |
| `file_index` | null | one source file (an array task); null = all selected files |
| `batch_size` | 32 | windows per model call (peak 10 GiB with the longest protein) |
| `rows_per_shard` | 1024 | sites per output file and per resume step |
| `autocast` | null | null = float32; `bfloat16` = the precision of training (margins then have bfloat16 precision) |
| `profile_dtype` | float16 | attention profiles; the scores stay float32 |

The comparison (`compare_context`, CPU, pixi env) reads the folders of the selected files,
which must agree on every `RESULT_SETTINGS` value, with `length` and `slice_length` those of the
config (they choose the prepared sets); settings that may differ, such as the checkpoint path,
are listed in `metadata.json`. It works per cell line and RBP and inner-joins the three inputs
and earlier runs on `site_id`, so every metric of an RBP uses the same sites. A site, window or
slice that differs from the prepared sets (of the file's cell line and replicate), or a reference
label that differs from the scored site's, stops it. The earlier runs
(`compare.references`, folders in `conf/paths/default.yaml`) are the original CORAL on the 201-
and 1001-nt windows and the collaborator's RNA-FM run on the 1001-nt windows; a missing folder stops the
comparison, and an RBP that one of them lacks is compared without it (with a warning). Two
subsets are compared: all sites, and the centred sites, where the window is not shifted. For
each:

- AUROC, AUPRC and within-gene AUROC (positive-negative pairs of the same gene, pooled over
  genes). A gene of n sites holds about n²/4 pairs, so a few long genes weigh most:
  `within_gene_top_share` is the largest gene's share of the pairs and
  `within_gene_effective_genes` = 1 / Σ share²;
- paired differences for `compare.pairs`, with intervals from resampling the file's genes
  (the same `compare.bootstrap` resamples for every source);
- Spearman correlations (Pearson between margins) for all sites, positives and negatives;
- margin changes, separately for positives and negatives.

Output in `<paths.coral_rna_fm_context_results_dir>/<cell lines>/` (e.g. `HepG2_K562/`):

- the tables `coverage.csv`, `metrics.csv`, `differences.csv`, `correlations.csv` and
  `margin_changes.csv`;
- `summary.csv`: per cell line and for all files, across RBPs. `units` counts source files and
  `rbps` distinct RBPs: an RBP measured in both cell lines counts once, with its values
  averaged. Then the mean and median; `ci_low`/`ci_high`, the t interval of the mean over RBPs,
  which treats the RBPs as a sample (empty below two RBPs; each RBP's value already carries its
  error over genes); for differences also `fixed_rbps_ci_low`/`_high` (genes resampled, these
  RBPs only), the number of RBPs above 0 and whose own interval lies above or below 0, and the
  Wilcoxon signed-rank p-value over RBPs;
- `summary_by_fold.csv`: the same split by whether the RBP's protein is in the RNA-FM fold's
  training or validation set;
- the figures of the first pair and `mean_metrics.png`;
- `metadata.json`: the predictions folder and its settings (`prediction_settings`, and under
  `prediction_settings_varying` all values of those that differ between folders), the SHA-256
  of the protein states, the references, pairs and resampling settings, and the files not
  scored yet. A rerun may replace the folder only with a comparison of the same predictions
  (same folder and `RESULT_SETTINGS`); otherwise it stops.

Notes:

- The checkpoint was trained on CORAL's fold, not on eCLIP, and ranks eCLIP sites below
  chance on average: the comparison shows how context changes this model's scores, not whether
  context helps a model that predicts eCLIP binding.
- `window` is sensitive to precision: in bfloat16 its margins move by up to 0.44, against 0.05
  for `context`, so the experiment runs in float32.
- The two inputs also differ in where the 201 nt sit in RNA-FM's input (around positions
  401–601 against 1–201).
- Genes are resampled within each file, independently between files, as the data were split:
  every RBP and cell line was split into train, validation and test on its own
  (`docs/DATA.md`), so RBPs share test genes only by chance (about 9%). Its replicates share the
  split, so the comparison takes one replicate per cell line and RBP and stops otherwise. If the
  genes themselves are taken as a sample, the shared genes add covariance: `fixed_rbps_ci` would
  be about 10–40% wider, the t interval up to about 8% (HepG2).

## 10. HydraRNA context experiments (`src/coral_pipeline/hydra_rna_context*.py`)

Does HydraRNA's view of more surrounding sequence help the trained HydraRNA CORAL variant
(section 8; checkpoint **epoch 3**, its best validation epoch on CORAL's fold) score eCLIP
sites? Inference only. In every condition the head gets the same 201 nucleotides around the
site (the prepared L201 window, shifted inward at gene ends exactly as `prepare` shifts it);
only the input HydraRNA encoded them in differs:

| experiment | genes | conditions (HydraRNA's input) |
|---|---|---|
| `full_length` (Experiment 1) | 1,001–10,240 nt (HydraRNA reads them whole) | `window_201` (the 201 nt alone), `context_1001` (the site's 1,001-nt window), `full_context` (the whole gene) |
| `increasing_context` (Experiment 2) | > 10,240 nt | `window_201`, `context_1001`, `context_4095`, `context_10239` (site-centred windows) |
| `increasing_context_100k` (Experiment 2, as run) | > 10,240 nt | the same, on a pair-preserving subset of 357 positives per file (99,960 sites); all sites would take about 56.5 GPU-hours |

The "whole gene" is `seq_col` of the raw files: the pre-mRNA span of the gene on GRCh38.p14,
reverse-complemented on the minus strand (introns included; about 90% of the sites are
intronic). Every eligible gene is compared with the genome (`paths.genome_fasta`) when the
inputs are made. A gene longer than HydraRNA's limit (10,240 nt plus `<s>`/`</s>`) is never
truncated: it belongs to Experiment 2.

Steps, one script each:

```bash
# 1. inputs (CPU, pixi env): sites, genes, the slice tables; on scratch
python scripts/prepare_coral_hydra_rna_context.py context.experiment=full_length
# 2+3. encode (coral-hydra-rna env) and score (coral-rna-fm env) in one job
sbatch --qos=job_gpu_preemptable --partition=gpu-invest scripts/slurm/hydra_rna_context.sbatch full_length
sbatch --array=0-139 --qos=job_gpu_preemptable --partition=gpu-invest \
    scripts/slurm/hydra_rna_context.sbatch increasing_context_100k  # one task per source file
# 4. comparison (CPU, pixi env)
python scripts/compare_coral_hydra_rna_context.py context.experiment=full_length
```

- **Inputs** (`prepare_context_inputs`): the raw test files are processed in memory one at a
  time (`process_file`, as `prepare`); per site, the input of each condition
  (`condition_input`, a window via `extract_window`) and the slice to keep. A slice is stored
  under `state_id` = `gene:input_start+input_length:slice_start`, i.e. by its source and
  coordinates, so equal 201-nt sequences cut from different surroundings never share states
  (the scorer reports how far apart they are, `identical_slices.json`). Optionally
  (`positives_per_file` in the experiment's entry, e.g. `increasing_context_100k`) a pair-preserving subset: positives allocated to region
  × gene-length strata, then as many negatives from each positive's (gene, region, centre
  base) group, so every group stays 1:1.
- **Encoding** (`scripts/encode_hydra_rna_context.py`): each distinct input once, float16, eval
  mode, batches of equal length only (padding changes HydraRNA's states); `<s>`/`</s>` dropped;
  only the 201 states of each slice are written. Checks: shapes, finiteness, and the first two
  batches of each condition re-encoded one input at a time (largest gap one float16 step,
  0.031, at states up to about 23). A few inputs overflow inside HydraRNA's Hydra mixer in
  float16 (2 of the 13,079 isolated windows of Experiment 1): they are re-encoded alone in
  bfloat16, flagged (`bfloat16_fallback`), and an input that fails in bfloat16 too stops the run.
- **Scoring** (`score_context`): the epoch-3 projection (1,024 → 768), cross-attention, pooling
  and classifier against the saved eCLIP protein states (section 4), with a mask of ones over
  the 201 nucleotides and no special tokens in any condition, float32. Output per file in
  `<paths.coral_hydra_rna_context_dir>/<experiment>/<cell_line>/<RBP>/rep<N>/<condition>/`:
  the site columns (`gene_length`, `centre_base`, `centred`, `nearest_positive`, ...), the
  slice and its input, `bfloat16_fallback`, `margin`, `interaction_probability`, `prediction`,
  the 12 heads' last-layer profiles (float16); then `metadata.json` and `complete.json`.
- **Comparison** (`compare_context`): per file, every condition must have scored the same sites
  with the same 201 nt, and these must equal the prepared L201 windows. The RNA-FM context run
  (section 9) and the original CORAL (DNABERT-2, 201 and 1,001 nt) are joined on `site_id`, so
  all sources are compared on the same sites. Metrics as in section 9 (AUROC, AUPRC,
  within-gene AUROC, paired differences with gene-bootstrap intervals, summaries over RBPs),
  plus **within-group AUROC** over the (gene, region, centre base) groups, which are exactly
  1:1 in every file. It is the closest available stand-in for matched-pair concordance; it is
  not that, because the raw files carry no pair ids. Subsets: all sites; `centred` (the
  largest window fits without a shift, i.e. the site is far from both gene ends); `isolated`
  (positives with no other positive of the file within 512 nt, and all negatives). Strata by
  gene length and region. Output in `<paths.coral_hydra_rna_context_results_dir>/<experiment>/`.

**Results (2026-12-12; full report `docs/HYDRARNA_CONTEXT_REPORT.md`).** Experiment 1: 13,398
sites in 1,727 genes, all 140 files (job 24939127). Mean AUROC over 98 RBPs: `window_201`
0.474, `context_1001` 0.501, `full_context` 0.482. `full_context − window_201` +0.008 (95% CI
−0.006 to +0.022; primary, not detectable); `context_1001 − window_201` +0.027 (+0.014 to
+0.039); `full_context − context_1001` −0.019 (−0.028 to −0.009). Experiment 2 ran on the
99,960-site subset `increasing_context_100k` (array 24940365, 8.6 GPU-hours): mean AUROC 0.452,
0.449, 0.447, 0.448 for 201, 1,001, 4,095 and 10,239 nt; `context_10239 − window_201` −0.004
(−0.011 to +0.004; primary, no change); within matched groups every context is slightly below
the window. Per-RBP effects are large in both directions (τ = 0.034) and correlate across cell
lines (Spearman 0.53). Every condition ranks eCLIP sites below chance on average, as RNA-FM and DNABERT-2 CORAL
do. Result tables, figures and the report scripts: `<paths.coral_hydra_rna_context_results_dir>/<experiment>/`.

## 11. Analyses that this repository cannot reproduce

Two early attention analyses were run with a collaborator's own scripts, which are not part of
this repository and are not redistributed:

- **Crosslink-site localization of the attention profiles.** For every cross-attention head, it
  mapped DNABERT-2 BPE token offsets back to nucleotides and asked whether attention density at
  the candidate nucleotide separates observed eCLIP crosslinks from matched controls, reporting
  per-RBP, macro-RBP and pooled AUROC/AUPRC plus a calibration table. The AUROCs quoted in
  `appendix/failure_analysis/docs/CORAL_FAILURE.md` come from that script. The attention profiles it consumes *are*
  reproducible here (section 5), and `rna_offset_mapping` in `src/coral_pipeline/tokenization.py`
  is the token-to-nucleotide map it needs, but the analysis itself has no successor in this
  package.
- **The released-CORAL eCLIP scores, and the frozen DNABERT-2 and RiNALMo-mega heads**, were run
  by that collaborator. Our port reproduces their CORAL scores for QKI to within 5e-9 in
  probability (`pytest -m coral tests/test_coral_predict.py`), so section 5 can regenerate them,
  but the files themselves are theirs.
