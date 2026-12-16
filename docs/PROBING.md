# Linear probing

Use 201-nt HepG2 train, val and test windows from replicate 1 under
`$RNA_BENCHMARK_ROOT/sequences/L201/<RBP>/` and the corresponding split reports.
The frozen encoders supply the last-layer vector at the target token.
`src/probing/tokens.py` maps the actual site offset, including DNABERT-2 BPE spans.
The positional one-hot vector has 804 entries. All five probes use the same eligible
sites for an RBP. Standardization fits training rows only. Validation AUROC selects
the L2 logistic regression penalty. A fit must converge before scoring test.

The commands below describe the expensive rerun on Linux Slurm. Set the variables and install
the named environments in [RERUN.md](RERUN.md) first. No model work is needed for the archived analysis.

```bash
cd "$BENCH"
pixi run python scripts/probing/select_rbps.py
pixi run python scripts/probing/select_sites.py
for group in 0 1 2 3; do
  pixi run python scripts/probing/build_extension_sites.py --group "$group"
done
for model in dnabert2 rna_fm rinalmo_mega hydra_rna; do
  sbatch --wait scripts/slurm/probing/embed.sbatch "$model"
  for group in 0 1 2 3; do
    sbatch --wait scripts/slurm/probing/embed.sbatch "$model" --group "$group"
  done
done
sbatch --wait --array=0-74 scripts/slurm/probing/probe.sbatch
sbatch --wait --array=0-239 scripts/slurm/probing/probe.sbatch --extension
sbatch --wait scripts/slurm/probing/report.sbatch
```

`conf/probing/selected_rbps.txt` names the initial 15. The four groups in
`conf/probing/extension.yaml` cover the remaining 48. Each task uses one RBP and
one feature set. Configure local data and scratch in `conf/probing/config.yaml`
or set the environment variables described in the rerun guide. Choose a fresh root
for a new run. The selection task also writes to `results/probing/selection`
in the checkout. Pass `--overwrite` only to deliberately replace an earlier selection.

After fitting, look in `linear_probing/{results,extension/results}/<RBP>/<feature>/`
for `metrics.json`, `sweep.csv` and `predictions.parquet`. To rescore those predictions
without fitting, run `python scripts/probing/report.py --root "$RNA_BENCHMARK_ROOT/linear_probing"`
in the CPU project environment. The script checks site identity and computes AUROC and
95% intervals with 1,000 paired gene bootstrap draws. Compare `linear_probing/per_rbp.csv`
to the matching columns in [the archive](../archive/probing/per_rbp.csv).
The archived table also retains threshold metrics at decision score zero.
