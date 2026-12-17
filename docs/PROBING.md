# Linear probing

The probes test whether binding-site information is linearly accessible in frozen RNA language
model embeddings. They use one L2 logistic regression per RBP and representation, and compare
the result with a positional one-hot encoding of the same window.

The input data are described in [DATA.md](DATA.md), and the encoder weights in
[CHECKPOINTS.md](CHECKPOINTS.md).

## Design

- **Data:** 201-nt HepG2 windows for all 63 HepG2 RBPs, using the rbpkit train/validation/test
  splits. The probes started as a random 15-RBP pilot (seed 42) and were extended to all 63.
- **Representations** (one probe per RBP and representation):
  - final-layer embedding of the target nucleotide from DNABERT-2, RNA-FM, RiNALMo-mega or
    HydraRNA, all frozen; for DNABERT-2, the BPE token that contains the nucleotide, found
    through the offset mapping
  - positional one-hot encoding of the window (201 × 4 = 804 features)
- **Classifier:** L2-regularised logistic regression (lbfgs). Features are standardised on the
  training split, and the regularisation strength is chosen by validation AUROC.
- **Evaluation:** test AUROC, balanced accuracy, macro-F1 and MCC per RBP, with gene-bootstrap
  intervals. Representations are compared on the same RBPs with paired tests.

## Commands

Embedding runs in the pixi `gpu` environment. Fitting the probes needs only a CPU.

```bash
python scripts/download_weights.py --experiment probing
pixi run python scripts/probing/select_rbps.py
pixi run python scripts/probing/select_sites.py
for group in 0 1 2 3; do pixi run python scripts/probing/build_extension_sites.py --group "$group"; done
for model in dnabert2 rna_fm rinalmo_mega hydra_rna; do
  sbatch --wait scripts/slurm/probing/embed.sbatch "$model"
  for group in 0 1 2 3; do sbatch --wait scripts/slurm/probing/embed.sbatch "$model" --group "$group"; done
done
sbatch --wait --array=0-74 scripts/slurm/probing/probe.sbatch
sbatch --wait --array=0-239 scripts/slurm/probing/probe.sbatch --extension
pixi run python scripts/probing/report.py --root "$RNA_BENCHMARK_ROOT/linear_probing"
```

Settings are in [`conf/probing/`](../conf/probing). The pilot RBPs are listed in
`selected_rbps.txt` and the other 48 in `extension.yaml`. Outputs go to
`$RNA_BENCHMARK_ROOT/linear_probing/results/<RBP>/<features>/` (`metrics.json`,
`predictions.parquet`, `sweep.csv`).

The fitted probes were not saved. Refitting them is deterministic, but it needs the frozen
embeddings (see [CHECKPOINTS.md](CHECKPOINTS.md#not-saved)).

## Refitting the reported probes

Neither the classifiers nor the fitted scalers were serialised: `run_probe` keeps both in memory
and writes only `metrics.json`, `sweep.csv` and `predictions.parquet`. There is also no fitted
decision threshold to restore — `report.py` thresholds the logit at 0 (probability 0.5), and
AUROC needs none. A refit needs three things:

1. the site tables, `linear_probing/sites/` for the 15 pilot RBPs and
   `linear_probing/extension/sites/group_{0..3}/` for the other 48;
2. the frozen `target.npy` embeddings of the four encoders for those same five site tables,
   under `{scratch}/linear_probing/` (about 119 GB). They live on scratch, which is purged
   periodically; once they are gone, step 3 of the commands above has to run again on a GPU;
3. nothing for `onehot`, which is rebuilt from the window sequences.

All 315 reported probes converged and were fitted with scikit-learn 1.9.1 and numpy 2.5.5 — the
versions `pixi.toml` pins — under the settings now in `conf/probing/probe.yaml`. Each
`metrics.json` carries the `table_hash` of the site table it was fitted on, so a refit can be
checked against the table it should match. Standardisation and the choice of C are
deterministic, so a refit should reproduce `sweep.csv` and the predictions. Refit with
`--overwrite` and a `results_dir` other than the reported one, so the published outputs are left
in place.

## From outputs to result CSVs

`scripts/probing/report.py` with `--out figures/02_probing_per_rbp.csv` writes the input CSV
behind every `02_probing_*` figure and table (see [REPRODUCTION.md](REPRODUCTION.md#level-2-input-csvs-from-saved-outputs)).
