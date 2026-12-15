# rna-rbp-benchmark conventions

- Package `src` (`from src.data import ...`), Python >=3.10, full type hints, NumPy docstrings.
- Env: `pixi install && pixi shell` (or `pixi run <task>`). The model steps need their own conda environments; see `docs/WEIGHTS.md` and `docs/CORAL.md`.
- Checks before every commit: `pixi run check` (`ruff check . && ruff format --check . && pytest`).
- All settings live in Hydra configs under `conf/`. No hard-coded paths or hyperparameters in `src/`; functions take values from `cfg`, paths come from `cfg.paths`.
- Storage paths live only in `conf/paths/default.yaml`: everything is under `paths.root` (`RNA_BENCHMARK_ROOT`, default `/storage/research/dbmr_luisierlab/projects/rna_benchmark`), inputs (`clip_dir`, `protein_embedding_dir`, `models.<model>.{repo,checkpoint}`) and outputs (`sequences_dir`, `rbp_sequences_dir`, `sequence_report_dir`, `prediction_dir`, `results_dir`, `checkpoint_dir`). The dataset definition shared by all tasks (protocol, cell lines, replicates, splits, `split`, sequence `length`) and the example file go in `conf/data/`. Each task has its own config `conf/<task>.yaml`: `prepare.yaml` (make data), later e.g. `embed.yaml`, `evaluate.yaml`. It lists `paths` and `data` in its defaults and holds only that task's settings (e.g. `preprocessing:` in `prepare.yaml`). Notebooks get a task's config with `from src.config import load_config; cfg = load_config("prepare")`; no absolute paths in scripts or notebooks.
- Entry points are scripts in `scripts/` (e.g. `python scripts/prepare_sequences.py`), never runnable modules in `src/`. Each uses `@hydra.main(..., config_name="<task>")` on `conf/`, the config of its task, and only calls a Hydra-free function in `src/` (e.g. `src.data.prepare.prepare_sequences(cfg)`) that does the work, so `src/` stays importable without a Hydra run and notebooks and tests call the same code.
- Extensions: a new task is one `conf/<task>.yaml` + its function in `src/` + its script in `scripts/`; a new option of a shared group (a model, a metric) is one YAML in `conf/<group>/` + one module in `src/<group>/`. Experiments are `conf/experiment/*.yaml` with `# @package _global_`.
- `data/`, `checkpoints/`, `outputs/`, `results/`, `logs/` are not tracked. Never commit data, weights or run outputs: no weights in Git or Git LFS, pretrained ones come from their official sources and ours from the Hugging Face Hub (`docs/WEIGHTS.md`, `scripts/download_trained_weights.sh`).
- `notebooks/` **is** tracked: the numbered analysis notebooks are part of the release. Each one loads saved outputs, imports from `src/`, defines no pipeline code, and runs top to bottom in a fresh kernel. Clear the outputs and check that no absolute path is left before committing one.
- Tests run on CPU without real data or checkpoints. No pipeline or analysis logic in a notebook: it imports from `src/`.
- One commit per milestone. Never push without asking.
- Log every question, decision, change, submitted job and issue in `docs/HANDOFF.md` (newest first, `YYYY-MM-DD HH:MM` timestamp, tag). Keep its "Open questions" list current.
- Every time the user asks a question or makes a request, add a `docs/HANDOFF.md` entry at the end of the turn with the question (close to their words) and a short summary of the answer or what was done. Do this even for quick questions with no code changes.
- Each `docs/HANDOFF.md` entry also records what Claude did and why: every file created, changed or deleted, with what changed and the reason; every choice the user did not specify (a default value, a name, a dtype, a method), with the reason and the option not taken; tests, notebook runs, jobs and other checks run, with the result; anything tried and dropped or undone, and why; anything left out on purpose. Use the entry template in `docs/HANDOFF.md`.

## SLURM jobs (UBELIX)

- One script per task in `scripts/slurm/<name>.sbatch`, copied from `scripts/slurm/template.sbatch`. Submit from the repo root: `sbatch scripts/slurm/<name>.sbatch [EXPERIMENT] [overrides...]`.
- Header: `#!/usr/bin/env bash`, a one-line description, a `Usage:` line with defaults, then the `#SBATCH` block. Job names start with `rrb-`. Logs go to `logs/%x-%j.out` and `logs/%x-%j.err`.
- Body: `set -euo pipefail`; `module load Anaconda3 && eval "$(conda shell.bash hook)" && conda activate rna-rbp-benchmark` (never `conda init`); echo host, job id, git commit and `start=$(date)`; run the job; echo `done=$(date)`.
- Jobs only call `python scripts/<entry>.py` with Hydra overrides. No logic in the sbatch file. Pass `"$@"` through, set worker counts from `${SLURM_CPUS_PER_TASK}` and `hydra.run.dir=outputs/slurm/${SLURM_JOB_NAME}-${SLURM_JOB_ID}`.
- Before a long job, check the config with the task's entry point and `--cfg job --resolve` (without `--resolve`, a broken `${...}` passes), e.g. `python scripts/prepare_sequences.py <overrides> --cfg job --resolve`. After env or config changes, run `sbatch scripts/slurm/smoke_test.sbatch`.
- Accounts and QoS, cheapest first. Check current limits with `sacctmgr show qos <name>`.
  - `--account=gratis` (QoS `job_gratis`): default. CPU on `epyc2`; GPU on `--partition=gpu`, max 3 GPUs per user (h100:1, rtx4090:2; no a100/h200/rtx3090).
  - `--qos=job_cpu_preemptable` / `--qos=job_gpu_preemptable` (`--partition=gpu-invest` for GPU): many short jobs, up to 31 GPUs. Jobs can be killed and requeued, so scripts must resume from `cfg.paths.checkpoint_dir` and stay short.
  - `--qos=job_debug`: at most 20 min, for quick tests.
  - `--account=paygo --wckey=dbmr_luisierlab` costs the lab money. Use it only when the user says so.
- GPUs: `--gres=gpu:<type>:<n>` (`rtx4090`, `h100`, `rtx3090`, `a100`, `h200`). Ask for the smallest card that fits. Request memory and time close to need: a short `--time` starts sooner.
- Many RBPs or models: one job per item with `--array=0-N` and `${SLURM_ARRAY_TASK_ID}`, not one long loop.
- Heavy temporary I/O goes to `$TMPDIR`. Large intermediate files go to `/storage/scratch/dbmr_luisierlab/` (deleted after 30 days). No progress bars in batch logs: only draw them when stdout is a TTY.
- Write the script and give the `sbatch` command. Submit, cancel or resubmit only when the user asks. Check status with `squeue --me`, `sacct -j <id>` and the files in `logs/`.
