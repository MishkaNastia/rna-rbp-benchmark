# Protein-input provenance scripts

This folder is the standalone, examiner-facing protein side of the workflow.
It is separate from the benchmark's default RNA preprocessing pipeline and does
not change `conf/`, `src/`, or any existing Slurm job.

## What is committed

- `prepare_rbp_proteins.py`: reads an external RBPKit manifest directory and
  resolves one canonical human UniProtKB sequence per RBP label.
- `filter_esm2_inputs.py`: creates the fixed 111-protein selection, recording
  excluded proteins rather than silently truncating them.
- `cache_coral_lora_states.py`: invokes CORAL's canonical LoRA-adapted ESM-2
  cache script, which saves token-level states for cross-attention.
- `self_check_registry.py`: verifies the committed 126-manifest-label,
  125-resolved-protein, 111-selected-protein registry without network or model
  access.

The committed registry and its provenance are documented in
[`docs/INPUT_REGISTRY.md`](../../../docs/INPUT_REGISTRY.md). The large FASTA,
embedding arrays and Hugging Face model cache are intentionally not committed.

## Offline check

From the repository root:

```bash
python scripts/misaac/protein_embedding/self_check_registry.py
```

## Re-running the pipeline

With a checked-out, pinned upstream RBPKit repository, write generated data
outside the Git checkout:

```bash
python scripts/misaac/protein_embedding/prepare_rbp_proteins.py \
  --manifest-dir /path/to/rbpkit/configs/manifest \
  --all-manifests \
  --output-dir "$RNA_BENCHMARK_ROOT/protein_embedding/data"

python scripts/misaac/protein_embedding/filter_esm2_inputs.py \
  --fasta "$RNA_BENCHMARK_ROOT/protein_embedding/data/rbp_proteins.fasta" \
  --metadata "$RNA_BENCHMARK_ROOT/protein_embedding/data/rbp_proteins_metadata.csv" \
  --unresolved "$RNA_BENCHMARK_ROOT/protein_embedding/data/rbp_proteins_unresolved.csv" \
  --output-fasta "$RNA_BENCHMARK_ROOT/protein_embedding/data/rbp_proteins_esm2_input.fasta" \
  --output-metadata "$RNA_BENCHMARK_ROOT/protein_embedding/data/rbp_proteins_esm2_input_metadata.csv"
```

Then use the same selected FASTA with the checked-out CORAL repository and its
GPU-capable environment. This wrapper runs CORAL's released LoRA adapter rather
than producing generic mean-pooled ESM-2 vectors:

```bash
python scripts/misaac/protein_embedding/cache_coral_lora_states.py \
  --coral-repo /path/to/coral \
  --input-fasta "$RNA_BENCHMARK_ROOT/protein_embedding/data/rbp_proteins_esm2_input.fasta" \
  --output "$RNA_BENCHMARK_ROOT/coral/protein_embedding/coral_esm2_lora_states.pt" \
  --device cuda
```

CORAL owns the cache implementation and its dependencies. The wrapper is not
part of the default benchmark test suite and does not download a model in
`--dry-run` mode.
