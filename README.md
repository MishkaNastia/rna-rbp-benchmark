# rna-rbp-benchmark

Benchmark of models for RNA–RBP binding prediction.

## Layout

```
conf/            Hydra configs: one per task (prepare.yaml, verify.yaml) + shared paths/, data/
src/             Python package: data, models, evaluation, analysis, visualization
scripts/         Entry points, one per task (prepare_sequences.py, verify_sequences.py), and slurm/
notebooks/       Exploratory notebooks (not tracked)
tests/           pytest tests
outputs/         Hydra run directories (not tracked)
docs/            Documentation
```

## Data

Data and outputs are not in the repo. They live under one storage root, set in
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

In notebooks: `from src.config import load_config; cfg = load_config("prepare")` (optionally with
overrides, e.g. `load_config("prepare", ["data.length=51"])`).

## Configuration

One Hydra config per task. Each task config pulls in the shared groups and adds only its own
settings, so `--cfg job` shows what that task uses, and settings shared by several tasks are
defined once:

| task config | task | entry point | own settings |
|---|---|---|---|
| `conf/prepare.yaml` | make data: sequence sets from the rbpkit files | `python scripts/prepare_sequences.py` | `preprocessing`: `drop_columns`, `validate`, `overwrite`, file selection (`files`, `max_files`, `integration_files`) |
| `conf/verify.yaml` | check a prepared set without the pipeline code | `python scripts/verify_sequences.py` | `verify`: `checks` (groups to run), `gene_id_pattern` |

| shared group | file | contents |
|---|---|---|
| `paths/` | `paths/default.yaml` | storage layout under `paths.root`: inputs (`clip_dir`, `protein_embedding_dir`, ...) and outputs (`sequences_dir`, `rbp_sequences_dir`, `sequence_report_dir`, `prediction_dir`, `results_dir`, `checkpoint_dir`) |
| `data/` | `data/default.yaml` | dataset definition: `protocol`, `cell_lines`, `replicates`, `splits`, the `split` to use, the sequence `length`; one example file (`cell_line`, `rbp`, `replicate`, `dir`) for notebooks |

Later tasks get their own config next to these (e.g. `conf/embed.yaml`, `conf/evaluate.yaml`).
They read `data.length` and `paths.rbp_sequences_dir` from the shared groups instead of
repeating them.

- `data.length` is the sequence length L of every stage: an odd number, the site in the
  middle and W = (L - 1) / 2 nucleotides on each side.
- Paths are built by interpolation, e.g. `rbp_sequences_dir: ${paths.sequences_dir}/L${data.length}`
  and `sequence_report_dir: ${paths.sequences_dir}/reports/L${data.length}/${data.split}`, so
  changing `data.length` or `data.split` also moves the outputs. No storage path is written in
  Python.
- Override any value on the command line (`data.length=201`, `data.split=val`,
  `paths.root=/elsewhere`) or with `RNA_BENCHMARK_ROOT`. Show the resolved config without
  running anything: `python scripts/prepare_sequences.py --cfg job --resolve`.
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

Turns the rbpkit files of one split (`data.split`) of both eCLIP cell lines into one site
table per RBP, for one sequence length. `scripts/prepare_sequences.py` only adds Hydra; the work is
`src.data.prepare.prepare_sequences(cfg)` and the functions it calls in `src/data/`
(demonstrated in `notebooks/sequence_pipeline.ipynb`):

```bash
python scripts/prepare_sequences.py                                       # data.length, data.split from conf/data/
python scripts/prepare_sequences.py data.length=101
python scripts/prepare_sequences.py -m data.length=21,51,101,201,301,601,1001   # one run per length
```

Each run derives W from `data.length`, discovers the files of `data.split` under
`paths.clip_dir`, processes one file at a time, grouped by RBP (load, clean, windows,
explode, labels, metadata, identifiers; every step validated), appends each file to the
Parquet file of its RBP, validates the written dataset and only then moves the outputs into
place:

```
<root>/sequences/
├── L201/                     paths.rbp_sequences_dir (one folder per RBP)
│   ├── AUH/
│   │   ├── test.parquet      AUH sites of the test split, HepG2 and K562
│   │   └── train.parquet     from a run with data.split=train
│   └── ...
└── reports/L201/test/        paths.sequence_report_dir (records of the test run)
    ├── summary.csv  excluded.parquet  sources.csv
    └── prepare_sequences.log  config.yaml
```

| file | contents |
|---|---|
| `<RBP>/<split>.parquet` | one row per site of that RBP in every selected cell line and replicate, one row group per source file: 19 columns (`gene_id` ... `seq`, `clip_index`, `window`, `length`, `label`, `cell_line`, `replicate`, `split`, `site_id`, `seq_id`) |
| `summary.csv` | one row per source file: rows and sites kept or removed, labels, checks passed, seconds, peak memory |
| `excluded.parquet` | sites removed because their gene is shorter than `data.length` |
| `sources.csv` | size, modification time and SHA-256 of each source file, checked again after processing |
| `prepare_sequences.log` | the lines this run wrote to Hydra's log (command-line runs only; a run from a notebook has no log file) |
| `config.yaml` | resolved configuration, moved in last: a report without it is an unfinished run |

`pd.read_parquet("<root>/sequences/L201/AUH")` reads every split of AUH; `load_sequence_set`
(below) reads one run and refuses RBP files that do not match its report (rows, RBP, split,
length). If a run replaces the set while it loads, it raises RuntimeError: load it again.

Outputs of the same length and split (any `<RBP>/<split>.parquet` or report) are not
replaced unless `preprocessing.overwrite=true`. An overwrite replaces the whole split: it
also deletes the `<split>.parquet` of RBPs that the new run does not include. Other splits
are never touched. Quick runs on a few files, here into a temporary folder:

```bash
python scripts/prepare_sequences.py 'preprocessing.files=${preprocessing.integration_files}' \
    paths.sequences_dir=/tmp/sequences_test
python scripts/prepare_sequences.py preprocessing.max_files=2 paths.sequences_dir=/tmp/sequences_test
```

Every run checks before starting that every selected file is a readable rbpkit file, that
`preprocessing.overwrite` and `preprocessing.validate` are booleans, and that
`preprocessing.max_files` is a positive whole number or `null`. On the command line Hydra
reads only `true` and `false` as booleans: `no`, `off`, `yes` or `'false'` arrive as text,
which Python would count as true, so they are refused. In YAML files `yes`/`no`/`on`/`off`
are booleans too.

### Full dataset on UBELIX

One file needs up to ~13 GB with every check on, so run the full dataset as SLURM jobs, one
job per length and split (both are only overrides, never hard-coded). The replicates come
from `data.replicates` (`[1]` in `conf/data/default.yaml`); add `'data.replicates=[1,2]'` to
include replicate 2:

```bash
# one length and split:
sbatch scripts/slurm/prepare_sequences.sbatch data.length=101 data.split=train
# or every length and split in parallel (a set that exists stops its job, see overwrite above):
for S in train val test; do
  for L in 21 51 101 201 301 601 1001; do
    sbatch scripts/slurm/prepare_sequences.sbatch data.length=$L data.split=$S
  done
done
squeue --me; sacct -j <jobid>; tail logs/rrb-prepare-sequences-<jobid>.out
```

The job activates the pixi environment and writes its Hydra folder to
`outputs/slurm/<job name>-<job id>/`.

### Validating and exploring a sequence set

```python
import pandas as pd
from omegaconf import OmegaConf

from src.config import load_config
from src.data import (
    check_across_lengths,
    check_sequence_set,
    load_sequence_set,
    rbp_file,
    select_source_files,
)

cfg = load_config("prepare", ["data.length=101", "data.split=train"])
rbp_dir, report_dir = cfg.paths.rbp_sequences_dir, cfg.paths.sequence_report_dir
# the source files are those the run selected, so take its own config (with the job's
# overrides, e.g. data.replicates=[1,2]) instead of cfg
run_cfg = OmegaConf.load(f"{report_dir}/config.yaml")
files, _ = select_source_files(run_cfg)
checks = check_sequence_set(rbp_dir, report_dir, files["path"], run_cfg.data.length)
run = load_sequence_set(rbp_dir, report_dir, columns=["RBP", "seq", "label"])  # every RBP
auh = pd.read_parquet(rbp_file(rbp_dir, "AUH", cfg.data.split))  # one RBP
```

`notebooks/sequence_analysis.ipynb` validates the set of `data.length` and shows counts per
RBP, cell line and replicate, labels, regions, nucleotide composition, crosslink positions
in the windows, exclusions and identical sequences with conflicting labels
(`src/analysis/sequences.py`). `check_across_lengths` compares sets of several lengths
(same site_id, label and metadata, nested windows, retained sites).

### Independent checks of a sequence set

The checks above are the pipeline's own. `src/verify/` checks a finished set a second time
without importing `src.data` or `src.analysis` (a test enforces this), so a bug in the
pipeline cannot hide itself. Name the set with the overrides of the run that wrote it:

```bash
python scripts/verify_sequences.py paths.sequences_dir=<...> data.length=201 data.split=test
python scripts/verify_sequences.py data.length=201 data.split=test 'verify.checks=[values]'
```

| group | what it checks |
|---|---|
| `rebuild` | redoes every row of every RBP file from its source file with its own code, and compares all 19 columns, the summary counts, the excluded sites and the SHA-256 of the sources |
| `genome` | every window against the reference genome: `+` strand genome[start - clip_index : ... + L], `-` strand its reverse complement; site base, `end_col = start_col + 1` |
| `values` | every value of every column: types, no missing value, gene_id pattern, chromosome and region of the source file's rbpkit report, coordinates inside the chromosome, seq letters and length, clip_index, window, label = is_crosslinked, cell line, replicate, split, site_id unique in the set, seq_id; per gene one chromosome, strand and gene start |

The genome and the allowed regions come from the rbpkit report next to each source file
(`rep<N>_report.json`: `run.reference.fasta`, `active_regions`); the FASTA needs its `.fai`
index. Each check logs `PASS` or `FAIL` with examples; the run ends with `ALL OK: <n> checks
passed` or exits with an error listing the failed checks. `genome` holds every row of the set
in memory at once (`values` reads one RBP file at a time): 4 source files at L = 201 (30,228
rows) took 28 s and 1.2 GB, but a whole split, above all a training split at a large L
(about L bytes per row for `seq` alone), belongs in a SLURM job.

### Real-data test

`tests/test_realdata.py` runs the pipeline on the five `preprocessing.integration_files` (test
split, replicates 1 and 2) at L = 21 and L = 1001 into pytest's temporary folder, then runs
the pipeline's checks, a column and missing-value check of every RBP file, and each group of
the independent checks. It needs the rbpkit files on UBELIX (otherwise it is skipped), takes
1 to 2 min and about 3 GB, and is left out of plain `pytest`:

```bash
pixi run pytest -m realdata
```

## Usage

```bash
python scripts/prepare_sequences.py                  # make data, conf/prepare.yaml
python scripts/prepare_sequences.py data.length=201  # override a value
pytest                                               # tests (CPU, synthetic data)
pytest -m realdata                                   # opt-in: real rbpkit files (UBELIX)
python scripts/verify_sequences.py data.length=201  # independent checks of a set
```

With pixi instead of conda, prefix commands with `pixi run`, e.g.
`pixi run python scripts/prepare_sequences.py data.length=101`.

To add a task, add `conf/<task>.yaml` (defaults `paths` and `data`, plus its own settings), its
Hydra-free function in `src/`, and a script in `scripts/` (e.g. `scripts/prepare_sequences.py`
for `conf/prepare.yaml`) whose `@hydra.main` has `config_name="<task>"`. To add an option to a shared group (a model, say), add
one YAML in `conf/<group>/` and its module in `src/<group>/`.
