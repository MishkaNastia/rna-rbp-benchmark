# rna-rbp-benchmark

Benchmark of models for RNA–RBP binding prediction.

## Layout

```
conf/            Hydra configs (config.yaml + groups: data/, model/, evaluation/, experiment/)
src/             Python package: data, models, inference, evaluation, analysis, visualization
scripts/         Entry points (run.py)
notebooks/       Exploratory notebooks
tests/           pytest tests
data/            raw/ and processed/ data (not tracked)
checkpoints/     Model weights (not tracked)
outputs/         Hydra run directories (not tracked)
results/         Final tables and figures (not tracked)
docs/            Documentation
```

## Setup

```bash
conda env create -f environment.yml
conda activate rna-rbp-benchmark
```

## Usage

```bash
python scripts/run.py                          # default config
python scripts/run.py model.hidden_dim=256     # override a value
python scripts/run.py +experiment=example      # run an experiment config
python scripts/run.py -m data.batch_size=32,64 # sweep (multirun)
pytest
```

To add a model or dataset, drop a new YAML into `conf/model/` or `conf/data/` and select it with `model=<name>` / `data=<name>`.
