# Handoff log

Running record of questions, decisions and changes in this repo, so anyone (or any new session) can pick up where the last one stopped.

## How to use

- Add a new entry at the top of **Log** for every question asked, decision taken, change made, job submitted or problem found.
- Every question or request to Claude gets an entry, even a quick one with no code change: the question (close to the original words) and a short summary of the answer.
- Timestamp format: `YYYY-MM-DD HH:MM` in local time (Europe/Zurich). Get it with `date '+%Y-%m-%d %H:%M'`.
- Tag each entry: `Question`, `Decision`, `Change`, `Job`, `Issue`.
- For changes, name the files touched and the commit hash once committed. For jobs, give the job id and the `sbatch` command.
- Keep **Open questions** current: add unanswered questions there, and move them into the log with the answer when resolved.

## Open questions

_None yet._

## Log

### 2026-12-01 10:48 · Issue
- **Q:** "ok push"
- **A:** Push failed: no GitHub credentials on UBELIX (HTTPS asks for a username, no SSH key registered with GitHub, no `gh`). The remote `origin` (github.com/MishkaNastia/rna-rbp-benchmark) is still empty. The user needs to push from a terminal with GitHub login, or set up an SSH key / `gh auth login`.

### 2026-12-01 10:48 · Change
- **Q:** "Commit it"
- **A:** Committed `docs/HANDOFF.md` and the `CLAUDE.md` logging rules. Left the unrelated `.gitignore` edit (ignoring `notebooks/data_exploration.ipynb`) uncommitted. Could not run ruff/pytest: conda env `rna-rbp-benchmark` does not exist yet (markdown-only change).
- **Files:** `docs/HANDOFF.md`, `CLAUDE.md`

### 2026-12-01 10:47 · Decision
- **Q:** "Anytime I ask you a question and you give an answer, also log those."
- **A:** Every question or request to Claude now gets a log entry with the question and a short summary of the answer, including quick questions with no code change. Rule added to `CLAUDE.md` and to "How to use" above.
- **Files:** `docs/HANDOFF.md`, `CLAUDE.md`

### 2026-12-01 10:46 · Change
- **What:** Added `docs/HANDOFF.md` (this file) to track questions, decisions and changes with date and time. Added a rule to `CLAUDE.md` to keep it updated.
- **Files:** `docs/HANDOFF.md`, `CLAUDE.md`
- **Commit:** see 2026-12-01 10:48 entry

### 2026-11-30 18:19 · Change
- **What:** Scaffolded the project: Hydra configs (`conf/config.yaml`), `src/` subpackages (data, models, inference, evaluation, analysis, visualization), `scripts/run.py` entry point, SLURM template and smoke test, `CLAUDE.md`, `pyproject.toml`, `environment.yml`, README, `.gitignore`.
- **Commit:** `7e1d16f`
