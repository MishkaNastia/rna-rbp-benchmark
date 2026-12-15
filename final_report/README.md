# Reproduce the CORAL comparison

## 1. Rebuild tables and Figure 1 on CPU

Run from this repository's root with Python 3.13. For this route alone you can clone with GIT_LFS_SKIP_SMUDGE=1. No GPU or lab account is needed.

```bash
python3.13 -m venv .venv
source .venv/bin/activate
python -m pip install -r final_report/requirements.txt
python final_report/analysis/reproduce.py
```

The command writes Figure 1 (PDF and PNG) to `final_report/figs/`, full statistics to `final_report/data/summary_stats.json`, and CSV tables to `final_report/generated/`. It checks the 98 RBP identities, macro means, window totals, attention heads, length trends and archived parity result. Figure dimensions can vary by font. The input CSVs in [data](data) are the Ubelix results with normalized line endings.

| Report | Source | Recomputed output |
|---|---|---|
| Main table, Appendix A | train_*.csv and eclip_*.csv | models.csv and epochs.csv |
| Appendix B | pair_overlap.txt and rbp_overlap_flags.csv | See the exact-sequence rerun below |
| Appendix C | [benchmark preparation](../docs/DATA.md) and [lab QC](../docs/HANDOFF.md) | Site counts from the eCLIP CSVs. The GC, intron and homology observations refer to the original data QC. |
| Appendix D | Per-RBP rows and overlap flags | paired.csv and seen_vs_unseen.csv, 10,000 resamples, seed 0 |
| Appendix E | Five released-model metric files and attention_201.csv | aggregate_by_length.csv, length_relationship.csv and attention.csv |
| Cached inference | parity.json | Check of 4,196 pairs with zero classification disagreements |

The CPU route uses archived per-RBP confidence limits and pooled scores. Raw predictions are required to recompute these values. The released model scored 14 fewer controls at 1,001 nt. Its exporter records overlength exclusions in skipped_overlength. Preserve those files on reruns.

## 2. Install the GPU workflows

Use a fresh checkout and Git LFS. These commands assume Bash on a Linux Slurm cluster. Adapt account, partition and GPU directives in the installed jobs for your cluster. Keep this benchmark checkout separate from the upstream CORAL checkout.

```bash
git lfs pull
sha256sum -c final_report/checkpoints.sha256
export BENCH="$PWD"
export CORAL_WORKSPACE="$BENCH/../coral-work"
mkdir -p "$CORAL_WORKSPACE"
export CORAL_REPO="$CORAL_WORKSPACE/coral"
export CORAL_STATE_ROOT="$CORAL_WORKSPACE/coral-state"
git clone https://github.com/MarioCatalano99/Coral.git "$CORAL_REPO"
git -C "$CORAL_REPO" checkout 2ad656c8b4cb85697920d9241c2baa43a7a39357
python scripts/misaac/coral/install_rna_fm_overlay.py --coral-repo "$CORAL_REPO"
cd "$CORAL_REPO"
set -e
sbatch --wait jobs/setup_coral_ubelix.sbatch
sbatch --wait jobs/setup_rna_fm_coral_ubelix.sbatch
sha256sum -c "$BENCH/final_report/upstream.sha256"
```

The installer applies [our cached inference changes](../scripts/misaac/coral/cached_inference.patch) to upstream CORAL under its [Apache license](../scripts/misaac/coral/CORAL_LICENSE). It adds frozen encoder modules, scripts, tests and jobs. The two setup jobs create separate environments for the released model/DNABERT-2 and MultiMolecule. Run them in order with internet access. Upstream download scripts resolve moving versions. If hashes differ, check [CORAL splits v3](https://doi.org/10.5281/zenodo.24466337) and [released adapter v3](https://doi.org/10.5281/zenodo.24465806) against the recorded hashes before proceeding.

Cached Hugging Face snapshots observed on Ubelix were facebook/esm2_t30_150M_UR50D at a695f6045e2e32885fa60af20c13cb35398ce30c, multimolecule/rnafm at 7d6e73ad3b48e042b378f9a788a56ccb4d573a27 and multimolecule/rinalmo-mega at 5e3a682eb856148fe81f12a25301962c9ffaf0ed. The ESM-2 setup prefetches this revision. Use the same local snapshot for subsequent model loads if the default revision changes.

## 3. Public-fold parity and optional retraining

From the installed CORAL directory, using the exported variables above, run the following jobs. Skip the cache and three training jobs if using the published weights for eCLIP.

```bash
sbatch --wait jobs/coral_public_fold2161_inference_parity.sbatch
sbatch --wait jobs/cache_rna_fm_coral_proteins.sbatch
sbatch --wait jobs/train_frozen_dnabert2_coral.sbatch
sbatch --wait jobs/train_rna_fm_coral.sbatch
sbatch --wait jobs/train_frozen_rinalmo_mega_coral.sbatch
```

The jobs write to `$CORAL_STATE_ROOT/results`. Compare the new metrics.csv histories against [the archived histories](../results). Choose the epoch with maximum validation MCC separately per run. Hardware and package differences can change training trajectories. Each published checkpoint stores trainable weights and run metadata, including original training paths. Those paths are informational. The frozen encoders and protein caches are reconstructed separately.

| RNA backbone | Selected epoch | Validation MCC | LFS directory under checkpoints/ |
|---|---:|---:|---|
| DNABERT-2 | 3 | 0.582 | frozen_dnabert2_coral |
| RNA-FM | 4 | 0.617 | coral_rna_fm |
| RiNALMo Mega | 4 | 0.536 | frozen_rinalmo_mega_coral |

## 4. Lab inputs and sequence preparation

For exact eCLIP scoring request authorized access from the partner lab to the processed HepG2 and K562 RBPKit files described in [DATA.md](../docs/DATA.md), or the five prepared test sets. These inputs and lab-specific manifests are external. Set RNA_BENCHMARK_ROOT to a writable root containing clip_processed. For the 111-protein FASTA follow the [protein preparation instructions](../scripts/misaac/protein_embedding/README.md). Its original SHA-256 is fbdb049622f5fd20ef953c4d89cd1a9b9b14edd495f2c1f0ef63793ec0e76b5f.

To reconstruct sites from the lab GFFs, use [RBPKit](https://github.com/AI-for-RNA-Biology/rbpkit) with GRCh38.p14, GENCODE v44 and lab manifests. The original run recorded version 0.1.0 without a Git revision. The local reference checkout was e93aef9b087de534f46739480b4eae177e50834f. Copy [both configuration files](../scripts/misaac/rbpkit) into its configs/prepare directory. From RBPKit, with its annotation and manifest paths configured, run each config one RBP at a time using the rbp_filter list.

```bash
for config in configs/prepare/hg38_eCLIP_*_usable_rigorous.yaml; do
  for rbp in $(sed -n 's/^rbp_filter: \[\(.*\)\]$/\1/p' "$config" | tr ',' ' '); do
    pixi run --locked python -m rbpkit.prepare --config-dir configs/prepare \
      --config-name "$(basename "$config" .yaml)" "rbp_filter=[$rbp]"
  done
done
```

For the per-RBP layout use the team's [sequence preparation revision](https://github.com/MishkaNastia/rna-rbp-benchmark/tree/a4f508229416c5c1c29ed8f7fc55b08978e831ce) in a separate directory. Skip this step if the lab supplied prepared windows.

```bash
git clone --no-checkout https://github.com/MishkaNastia/rna-rbp-benchmark.git "$CORAL_WORKSPACE/prep"
cd "$CORAL_WORKSPACE/prep"
git checkout a4f508229416c5c1c29ed8f7fc55b08978e831ce
pixi run python scripts/prepare_sequences.py -m data.split=test data.length=101,201,401,801,1001
```

## 5. Overlap and eCLIP scoring

Set RBP_FASTA to the absolute path of rbp_proteins_esm2_input.fasta. Each length needs 98 files at sequences/L<length>/<RBP>/test.parquet. Start with an empty output directory for a new experiment. The prediction scripts can skip existing outputs.

```bash
export SEQUENCES_DIR="$RNA_BENCHMARK_ROOT/sequences"
mkdir -p "$CORAL_STATE_ROOT/overlap"
cd "$CORAL_STATE_ROOT/overlap"
python "$BENCH/final_report/analysis/check_protein_overlap.py" "$CORAL_REPO/data/datasets" \
  "$RBP_FASTA" "$BENCH/final_report/data/eclip_rbp_list.txt" > pair_overlap.txt
diff "$BENCH/final_report/data/pair_overlap.txt" pair_overlap.txt
diff "$BENCH/final_report/data/rbp_overlap_flags.csv" rbp_overlap_flags.csv
cd "$CORAL_REPO"
sbatch --wait jobs/cache_all_rbp_finetuned_esm2.sbatch
export CHECKPOINT_ROOT="$BENCH/checkpoints"
for model in frozen_dnabert2 rna_fm rinalmo_mega; do
  sbatch --wait "jobs/${model}_coral_eclip_inference.sbatch"
  sbatch --wait "jobs/${model}_coral_eclip_classification_metrics.sbatch"
done
for length in 101 201 401 801 1001; do
  WINDOW_LENGTH="$length" sbatch --wait jobs/coral_eclip_attention_profiles.sbatch
done
sbatch --wait jobs/coral_eclip_length_classification_metrics.sbatch
sbatch --wait jobs/coral_eclip_attention_localization.sbatch
```

For retrained weights unset CHECKPOINT_ROOT and adjust epoch filenames in the inference jobs if selection changes. Classification uses threshold 0.5, average precision and 1,000 gene bootstrap draws with seed 42. The metric files in `$CORAL_STATE_ROOT/results/*classification_metrics/metrics.csv` correspond to data/eclip_*.csv. The three frozen prefixes are frozen_dnabert2_coral, rna_fm_coral and frozen_rinalmo_mega_coral. Released files use eclip_l<length>_test_classification_metrics. The 201-nt localization metrics correspond to attention_201.csv. To analyze reruns, replace these inputs and training histories in a separate copy of final_report and rerun section 1. The archived trend check will flag any change.
