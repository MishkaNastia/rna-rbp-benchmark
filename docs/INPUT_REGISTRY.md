# RBP input registry

This directory contains small, versioned metadata that explains which RNA-binding
proteins (RBPs) are eligible for the benchmark's protein side.  It is not a copy
of the CLIP Parquets, FASTA sequences, ESM embeddings, model weights, or run
outputs.  Those assets remain below `RNA_BENCHMARK_ROOT`, as defined by
`conf/paths/default.yaml`.

## Canonical selection

`metadata/rbp_registry/rbp_proteins_esm2_input_metadata.csv` is the canonical
selection for the current ESM-2 protein-input work: 111 distinct `rbp_label`
values.  It retains the label used in the CLIP directory, the mapped gene symbol
and UniProt accession, sequence length, source manifests, genome builds,
protocols, and cell lines.  Code must join on `rbp_label`; do not silently
replace these labels with gene symbols because several CLIP names are aliases.

The other files document how that selection was derived:

| File | Role | Rows (excluding header) |
| --- | --- | ---: |
| `rbp_manifest_availability.csv` | All manifest/dataset availability records | 360 |
| `rbp_proteins_metadata.csv` | Resolved protein records before ESM-2 eligibility filtering | 125 |
| `rbp_proteins_esm2_input_metadata.csv` | The 111-protein ESM-2-eligible selection | 111 |
| `rbp_proteins_unresolved.csv` | Identities or sequences excluded before embedding, with a reason | 15 |

## Relationship to the shared Hydra config

The existing `conf/data/default.yaml` remains the default definition of the
benchmark's CLIP inputs (eCLIP, HepG2 and K562, two replicates, and the chosen
split).  This registry does **not** alter that configuration and no existing
pipeline reads it yet.  It is deliberately an explicit metadata input for a
future protein-embedding or inference stage.

When such a stage is implemented, it should receive the registry path through
its own Hydra config group and test the 111-label selection.  Do not add an
unused key to `conf/data/default.yaml`, change `paths.root`, or commit generated
FASTA/embedding files to make the registry available.

## Reproduction boundaries

1. Clone the public upstream RBPKit revision recorded by the reproduction
   scripts/documentation.
2. Run the RBPKit preparation adapter with `RNA_BENCHMARK_ROOT` set.  The
   adapter must write the Parquet layout documented in `docs/DATA.md` below
   `${paths.clip_dir}`; it must not write into this Git checkout.
3. Regenerate protein FASTA and ESM-2 embeddings below
   `${paths.protein_data_dir}` and `${paths.protein_embedding_dir}`.
4. Record the registry SHA-256 values below before a long run.  A changed hash
   means the protein selection has changed and results must not be compared as
   if they used the same inputs.

## Snapshot integrity

The files were copied from the local `results_local/data` provenance snapshot
on 2026-12-03. Their CSV rows and fields are unchanged; line endings were
normalized from CRLF to LF when they were added to Git. SHA-256 values below
are for the versioned repository copies:

```text
edd1825321addc79fb443405cda535dc63f86e71897d2435259d569379523656  rbp_manifest_availability.csv
67eb95f9984d5a226aeeaf2a4ccd8371142b6128fd5fecb155b03d38a0e2df7f  rbp_proteins_metadata.csv
5bc9ac416a6beef9fc10c1b30e83cd1b0a80dac9d1baa925eaf5031ee90b8ee6  rbp_proteins_esm2_input_metadata.csv
b83269a6aac87ba97c7a1051fc05cc2047074e5581d28298021453c826832868  rbp_proteins_unresolved.csv
```
