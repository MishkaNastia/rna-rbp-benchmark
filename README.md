# rna-rbp-benchmark

Benchmark of models for RNA–RBP binding prediction.

## Reproduce the CORAL report

[Examiner instructions](final_report/README.md) cover CPU table and figure generation,
the three Git LFS checkpoints, and the full GPU workflows. The report analysis runs
without downloading any weights or lab data.

```bash
python -m pip install -r final_report/requirements.txt
python final_report/analysis/reproduce.py
```

## Layout

```
conf/            Hydra configs: config.yaml + groups paths/, data/, preprocessing/ (see Configuration)
src/             Python package: data, models, inference, evaluation, analysis, visualization
scripts/         Entry points (run.py, slurm/)
notebooks/       Exploratory notebooks (not tracked)
tests/           pytest tests
outputs/         Hydra run directories (not tracked)
docs/            Documentation
```

## Data

Raw data and full per-window predictions are external. They live under one storage root, set in
`conf/paths/default.yaml`:

```
$RNA_BENCHMARK_ROOT/
  clip_processed/<dataset>/<RBP>/rep<N>_{train,val,test}.parquet   # eCLIP_HepG2, eCLIP_K562, iCLIP
  protein_embedding/{data,<model>}/                                 # RBP sequences, ESM-2 embeddings
  sequences/  predictions/  results/  checkpoints/                  # written by this repo
```

The default root is the lab's storage on UBELIX. Elsewhere, point it to your copy:

```bash
export RNA_BENCHMARK_ROOT=/path/to/rna_benchmark
```

In notebooks: `from src.config import load_config; cfg = load_config()` (optionally with
overrides, e.g. `load_config(["data.length=51"])`).

## Configuration

One shared Hydra config, `conf/config.yaml`, composed of groups. Every stage of the project
reads the groups it needs, so settings shared by several stages are defined once:

| group | file | contents | used by |
|---|---|---|---|
| `paths/` | `paths/default.yaml` | storage layout under `paths.root`: inputs (`clip_dir`, `protein_embedding_dir`, ...) and outputs (`sequences_dir`, `sequence_set_dir`, `prediction_dir`, `results_dir`, `checkpoint_dir`) | all stages |
| `data/` | `data/default.yaml` | dataset definition: `protocol`, `cell_lines`, `replicates`, `splits`, the `split` to use, the sequence `length`; one example file (`cell_line`, `rbp`, `replicate`, `dir`) for notebooks | all stages |
| `preprocessing/` | `preprocessing/default.yaml` | sequence preparation only: `drop_columns`, `validate`, `overwrite`, file selection (`files`, `max_files`, `integration_files`) | `src.data.prepare_sequences` |

Later stages add their own group next to these (`embedding/`, `inference/`, `evaluation/`,
`experiment/`; `model/` and `evaluation/` are still the empty placeholders of the scaffold).
They read `data.length` and `paths.sequence_set_dir` from the shared groups instead of
repeating them.

- `data.length` is the sequence length L of every stage: an odd number, the site in the
  middle and W = (L - 1) / 2 nucleotides on each side.
- Paths are built by interpolation, e.g.
  `sequence_set_dir: ${paths.sequences_dir}/L${data.length}/${data.split}`, so changing
  `data.length` or `data.split` also moves the outputs. No storage path is written in Python.
- Override any value on the command line (`data.length=201`, `data.split=val`,
  `paths.root=/elsewhere`) or with `RNA_BENCHMARK_ROOT`. Show the resolved config without
  running anything: `python -m src.data.prepare_sequences --cfg job --resolve`.
- Hydra writes each run's composed config (`.hydra/`) and log to
  `outputs/<job name>/<date>/<time>/` (multiruns: `outputs/<job name>/multirun/...`).

## Setup

```bash
conda env create -f environment.yml
conda activate rna-rbp-benchmark
```

## Published CORAL inference

The benchmark can be evaluated with the authors' released CORAL model, including
the all-head RNA-attention profiles used for eCLIP-site localization.  The
model binaries are deliberately not committed here: clone the CORAL source and
download its published checkpoint and encoder weights separately.  See
[docs/CORAL_INFERENCE.md](docs/CORAL_INFERENCE.md) for the exact components,
setup, input requirements, and commands.

## Sequence preparation

Turns the rbpkit training files of both eCLIP cell lines into one site table per sequence
length (all functions in `src/data/`, demonstrated in `notebooks/sequence_pipeline.ipynb`):

```bash
python -m src.data.prepare_sequences                                       # data.length from conf/data/ (101)
python -m src.data.prepare_sequences data.length=101
python -m src.data.prepare_sequences -m data.length=21,51,101,201,301,601,1001   # one run per length
```

Each run derives W from `data.length`, discovers the files of `data.split` under
`paths.clip_dir`, processes one file at a time (load, clean, windows, explode, labels,
metadata, identifiers; every step validated), appends each file to the Parquet output,
validates the written dataset and only then moves the outputs into
`paths.sequence_set_dir` (`<root>/sequences/L<length>/<split>/`):

| file | contents |
|---|---|
| `sequences.parquet` | one row per site: 19 columns (`gene_id` ... `seq`, `clip_index`, `window`, `length`, `label`, `cell_line`, `replicate`, `split`, `site_id`, `seq_id`) |
| `summary.csv` | one row per source file: rows and sites kept or removed, labels, checks passed, seconds, peak memory |
| `excluded.parquet` | sites removed because their gene is shorter than `data.length` |
| `config.yaml`, `prepare_sequences.log` | resolved configuration and log of the run |

Existing outputs are not replaced unless `preprocessing.overwrite=true`. Quick runs on a
few files, here into a temporary folder:

```bash
python -m src.data.prepare_sequences 'preprocessing.files=${preprocessing.integration_files}' \
    paths.sequences_dir=/tmp/sequences_test
python -m src.data.prepare_sequences preprocessing.max_files=2 paths.sequences_dir=/tmp/sequences_test
```

Every run also writes `sources.csv` (size, modification time and SHA-256 of each source
file, checked again after processing) and checks before starting that every selected file
is a readable rbpkit file.

### Full dataset on UBELIX

One file needs up to ~10 GB with every check on, so run the full dataset as a SLURM job,
one job per length (the length is only an override, never hard-coded):

```bash
sbatch scripts/slurm/prepare_sequences.sbatch data.length=101
# later, other lengths in parallel:
for L in 21 51 201 301 601 1001; do sbatch scripts/slurm/prepare_sequences.sbatch data.length=$L; done
squeue --me; sacct -j <jobid>; tail logs/rrb-prepare-sequences-<jobid>.out
```

The job activates the pixi environment and writes its Hydra folder to
`outputs/slurm/<job name>-<job id>/`.

### Validating and exploring a sequence set

```python
from src.config import load_config
from src.data import check_sequence_set, check_across_lengths, load_sequence_set
from src.data.prepare_sequences import select_source_files

cfg = load_config(["data.length=101"])
files, _ = select_source_files(cfg)  # the training files the run selects (all by default)
checks = check_sequence_set(cfg.paths.sequence_set_dir, files["path"], cfg.data.length)
```

`notebooks/sequence_analysis.ipynb` validates the set of `data.length` and shows counts per
RBP, cell line and replicate, labels, regions, nucleotide composition, crosslink positions
in the windows, exclusions and identical sequences with conflicting labels
(`src/analysis/sequences.py`). `check_across_lengths` compares sets of several lengths
(same site_id, label and metadata, nested windows, retained sites).

## Usage

```bash
python scripts/run.py                          # default config
python scripts/run.py data.rbp=FUS            # override a value
pytest                                         # tests (CPU, synthetic data)
```

With pixi instead of conda, prefix commands with `pixi run`, e.g.
`pixi run python -m src.data.prepare_sequences data.length=101`.

To add a stage, add one YAML group in `conf/<group>/` and its module in `src/<group>/`.
