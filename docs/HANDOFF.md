# Handoff log

Running record of questions, decisions and changes in this repo, so anyone (or any new session) can pick up where the last one stopped.

## How to use

- Add a new entry at the top of **Log** for every question asked, decision taken, change made, job submitted or problem found.
- Every question or request to Claude gets an entry, even a quick one with no code change: the question (close to the original words) and a short summary of the answer.
- Timestamp format: `YYYY-MM-DD HH:MM` in local time (Europe/Zurich). Get it with `date '+%Y-%m-%d %H:%M'`.
- Tag each entry: `Question`, `Decision`, `Change`, `Job`, `Issue`.
- For changes, name the files touched and the commit hash once committed. For jobs, give the job id and the `sbatch` command.
- Record everything Claude did and why, not only the result: each file created, changed or deleted with the reason; each choice the user did not specify, with the reason and the option not taken; what was run and its result; what was tried and dropped; what was left out on purpose.
- Keep **Open questions** current: add unanswered questions there, and move them into the log with the answer when resolved.

Entry template (drop lines that do not apply; a quick question needs only **Q** and **A**):

```markdown
### YYYY-MM-DD HH:MM · Change
- **Q:** the request, close to the user's words.
- **A:** short summary of the answer or result.
- **Changes:** one line per file: `path` (new / changed / deleted): what changed. Why: the reason.
- **Choices:** decisions Claude made that the user did not specify. Why: the reason, and the option not taken.
- **Ran:** tests, notebook runs, jobs and checks, with the result (e.g. "pytest: 132 passed").
- **Dropped:** what was tried and undone or failed, and why.
- **Not done:** what was left out on purpose, and why.
```

## Open questions

- (found 2026-12-10 20:22) `scripts/misaac/coral/predict_window_attention_profiles.py` is missing the last 24 lines of misaac's original (`CS-433-RNA-LM/coral/scripts/`): the `complete.json` write and `if __name__ == "__main__": main()`. Run as documented, it does nothing. Restore the end from the original?
- (2026-12-10 18:40) CORAL protein encoder: the checkpoint was trained with `fredzzp/esm2_t30_150M_UR50D` (its `config.json`), but inference (`predict.py`, the colleague's run) loads `facebook/esm2_t30_150M_UR50D`. Are the weights identical?
- (2026-12-11) CORAL environment: `hydra-core` and `omegaconf` are now installed in the conda env `coral` (pip, 2026-12-11); `pytest` is not, so the weights tests use a scratch folder on `PYTHONPATH`. Install `pytest` too, or add a `coral` environment to `pixi.toml` (own solve, CORAL's pinned versions) so the env is reproducible?
- (found 2026-12-03 18:09) `<root>/sequences/` is empty, last modified 17:53; at 17:35 it still held `L101/train` (18,740,250 sites, job 24227220). Was it removed on purpose? If not, it has to be rebuilt (about 1.5 h): the old set was the training split of replicates 1 and 2, so `sbatch scripts/slurm/prepare_sequences.sbatch data.length=101 data.split=train 'data.replicates=[1,2]'` (the defaults now give the rep-1 test split). A rebuild now writes the per-RBP layout (`L101/<RBP>/train.parquet` + `reports/L101/train/`, see 19:28).
- Notebooks are now untracked (2026-12-02), but `README.md` (lines 75, 136) and `docs/DATA.md` (line 68) still name `notebooks/sequence_pipeline.ipynb`, `sequence_analysis.ipynb` and `train_file_exploration.ipynb`, which a fresh clone will not have. Leave as is, reword them as local notebooks, or force-add selected notebooks (`git add -f`)?
- Step 8 asked for "all 21 agreed columns"; steps 4-7 define 19 (`src/data/schema.py`: 13 after exploding + `label` + `cell_line`, `replicate`, `split` + `site_id`, `seq_id`). Which 2 columns are missing, if any?
- SLURM environment: the conda env `rna-rbp-benchmark` does not exist (only `base`); everything was tested with the pixi env. `scripts/slurm/prepare_sequences.sbatch` activates pixi (`pixi shell-hook`, with `set +u`). `template.sbatch`, `smoke_test.sbatch`, CLAUDE.md and the README setup (`conda activate rna-rbp-benchmark`, line 73; `pixi run` is only a side note at line 200) still say conda: switch them to pixi, or create the conda env? (2026-12-04 19:13: the user ran a bare `python ...` on submit01 and got `python: command not found`; the login node has no `python`, only the system `python3` 3.9 without the project's packages.)
- Windows keep the DNA letters of `seq_col` (`T`). Convert to RNA (`U`) at some step (e.g. for RNA language models)?
- Shifted windows (site within W nt of a gene end, `clip_index != W`) are 5.6x more frequent in negatives: L=101 training set 5,613 positives vs 31,289 negatives (0.06% vs 0.33% of 9,370,125 each). Keep them, drop them, or hide `clip_index` from models? (`docs/DATA.md`, "Things to handle in preprocessing", suggests taking flanks from the genome at gene ends instead; the pipeline shifts windows inward, the user's choice of 2026-12-01.)
- Identical windows with opposite labels (L=101 training set, `notebooks/sequence_analysis.ipynb`): 22 sequences within a source file (44 sites), 46 within an RBP and cell line (93), 337 within an RBP (680); over the whole table 77,639 (166,709 sites), mostly across RBPs, where the labels belong to different RBPs. Repeats within a file are mostly overlapping genes: 82,361 rows are genomic sites shared by 2+ genes (0 with conflicting labels). Across the two replicates of an RBP and cell line 95,072 sequences repeat (195,032 sites), which matters if replicates are pooled or used as train and test. Reported, not removed: keep, deduplicate, or drop for training/evaluation?
- Exact duplicate observations (same identity fields, same site_id): none in any of the 279 training files. Step 7 keeps and reports them; the uniqueness checks of steps 8-10 are strict (as requested), so a file with one would stop the run before anything is written. If such files appear: deduplicate them, or allow reported duplicates in the checks?
- `scripts/slurm/template.sbatch` passes `+experiment=$EXPERIMENT` (default `example`) and `data.num_workers=...`, but `conf/experiment/` does not exist and no config defines `data.num_workers`, so a job copied from it fails until those lines are edited. (The smoke test's experiment step went away with `scripts/inference.py` on 2026-12-03.) Add `conf/experiment/example.yaml` and a worker setting, or drop both lines from the template?
- Data pipeline scope still open: iCLIP (not included: `clip_processed/iCLIP` has 20 training files, 20 RBPs, 5.1 GB, skipped because `data.protocol=eCLIP`), replicates separate (current) or pooled, homology-aware splits (rbpkit split by gene; homologs cross splits). K562 HNRNPU has no rep2 at the source. See `docs/DATA.md`.
- `src/data/profiling.py` `memory_gb` divides the `/proc` value in kB (KiB) by 10^6, so logged peaks are 2.3% low (L=101 maximum: 12.8 logged = 13.1 GB). Fix it before the other lengths? The L=101 `summary.csv` `peak_gb` would stay in the old unit.
- SLURM sizing for the other lengths: job 24227220 used 1 of its 4 CPUs (CPU time 1 h 20 min in 1 h 25 min) and peaked at 13.1 GB of 32 GiB. Lower to `--cpus-per-task=1` (and `--mem=24G`)?
- GC content differs between the classes (L=101): positives 46.4% GC, negatives 42.5% (G 24.9% vs 21.5%), so composition alone carries signal. Add a GC or k-mer baseline to the evaluation, or match negatives on GC?
- (found 2026-12-03 20:01, red team) A protocol with an underscore gives a wrong cell line: `DATASET_RE` (`src/data/discover.py:21`, `[A-Za-z]+_\w+`) splits `PAR_CLIP_K562` into protocol `PAR` and cell line `CLIP_K562`, which then goes into `cell_line`, `site_id` and `summary.csv`. Today's protocols (eCLIP, iCLIP) are not affected. Parse the cell line as the folder name minus `<data.protocol>_`?
- (found 2026-12-03 20:01, red team) `check_sequence_set` does not compare `excluded.parquet`'s `window`/`length` with the set's W and L, or its columns, so an `excluded.parquet` from a run of another length passes; nor does it recompute the duplicate counts of `summary.csv`. The independent check does all three (since 2026-12-04 20:11 in the repo: `src/verify/rebuild.py`, run by `scripts/verify_sequences.py`). Add the first two to `check_sequence_set` (cheap)?
- `check_sequence_set` cannot detect a change to site-level columns (gene_id, coordinates, region) made after the file was written: metadata preservation rests on the in-run step checks (56/56 in every file) and, for L=101, on the independent reconciliation with the sources. Add a post-hoc check against the sources (re-hash every site_id, compare the site lists)? (2026-12-04 20:11: the `rebuild` group of `scripts/verify_sequences.py` now does this outside the pipeline, all 19 columns; still open whether `check_sequence_set` should too.)
- Five checks raise an exception on malformed input instead of returning a failed check (found while closing the test gaps; src not changed): `check_windows` "seq and clip_index aligned with pos_col" (the per-site `zip(..., strict=True)` raises first, so this check can never be False; it is the one mutant no test can catch); `check_input_rows` with a missing `seq_col` (TypeError); `check_window_sites` "seq[clip_index] = seq_col[pos_col]" with `clip_index >= length` (IndexError); `check_sequence_files` (was `check_sequences_file`) on a file with `large_string` columns, e.g. written by pandas (ArrowNotImplementedError); `check_sequence_set` with a summary path outside the `<dataset>/<RBP>/rep<N>_<split>.parquet` layout (ValueError). Each stops the run loudly and none passes silently; the pipeline never produces these inputs. Make them return a failed check instead?
- (found 2026-12-10 19:24) The 111 embedded protein labels are 109 proteins: `TARDBP`/`TDP43` and `U2AF2`/`U2AF65` each have two labels (one eCLIP, one iCLIP) for the same UniProt entry and the same embedding. If iCLIP is added, treat each pair as one RBP or two in evaluation and protein-level splits?
- `CGI99` (iCLIP) is mapped to NUDT21 (CFIm25, O43809) in the protein metadata via the iCLIP manifest alias. CGI-99 is usually an alias of RTRAF (C14orf166). Check which protein the CLIPZ sample is.
- `src/data/prepare.py` (found 2026-12-03 15:18, updated 19:28): (a) outputs are moved one at a time with `os.replace`. Since 19:28 the old report goes first (`config.yaml` first of all) and the new `config.yaml` moves in last, so a crash while publishing leaves a report without `config.yaml`, which `load_sequence_set` and `check_sequence_set` refuse. But the RBP files of such a crash can be a mix of old and new, and `pd.read_parquet("<root>/sequences/L201/AUH")` does not look at the report. (Since 2026-12-03 21:23, `load_sequence_set` also refuses RBP files whose footers do not match the report, and a set replaced while it loads; since 2026-12-04 19:10 also a single RBP file replaced while it loads.) (b) the staging folders (now `<rbp_sequences_dir>/.<split>.staging-<pid>` and `reports/L<length>/.<split>.staging-<pid>`; readers skip both) stay behind after a SLURM timeout or kill (SIGTERM/SIGKILL skips the `finally`), and the next run (different pid) does not clean it. (After an ordinary exception both are removed, since 2026-12-03 21:23.) Clean up old `.staging-*` folders at start? Make readers check the report first?
- Outputs now go to the storage root (`paths.*_dir`). Remove the unused repo folders `data/`, `results/`, `checkpoints/` (and their `.gitkeep`/`.gitignore` lines)?
- (found 2026-12-03 15:59) With `data.replicates: [1]` (current `conf/data/default.yaml`), `preprocessing.files='${preprocessing.integration_files}'` fails (`No file matches {'cell_line': 'HepG2', 'rbp': 'AUH', 'replicate': 2}`): 2 of its 5 selectors are rep2 (HepG2 AUH, K562 AUH), and rep2 files are discovered as "unexpected" and not selectable. The same failure hits the Step 9 cell of `notebooks/sequence_pipeline.ipynb` and the quick-run example in `README.md`, which use that subset (both work with `data.replicates=[1,2]`). Make the integration subset rep1-only, or keep `replicates: [1, 2]` and select rep1 with `preprocessing.files`? (The `prepare_sequences.sbatch` header part of this question was fixed at 19:28.)
- (found 2026-12-04 19:06) `conf/paths/default.yaml` sets `protein_embedding_dir: ${paths.root}/protein_embedding`, but the root has no such folder: it has `protein_embedding_esm2raw/` and `protein_embedding_prott5/` (one per protein model). Nothing reads it yet. Point it at `${paths.root}/protein_embedding_${<model>}`, or have the folders merged into `protein_embedding/<model>/` as the comment says? (2026-12-10 19:10: `vhohenesche/prott5-embedding`, not merged yet, already points `protein_embedding_dir` at `${paths.root}/protein_embedding_esm2raw` and adds `protein_prott5_dir` and `coral_dir`. Adopt that when merging it?)
- (found 2026-12-04 19:18) With `data.replicates: [1]`, every `prepare` run prints 418 discovery warnings before any progress line (417 "unexpected rep2_<split>.parquet ...: replicate or split not configured", 1 "unexpected iCLIP"), even with `max_files=4`; they bury the useful lines (456-line log, 38 useful). Collapse them into one summary line per kind (e.g. "417 rep2 files ignored: replicate not configured")?
- (found 2026-12-04 20:11; sbatch added 21:21) `scripts/slurm/verify_sequences.sbatch` exists now (16G, 30 min). Its `genome` group holds every row of the set in memory (`seq` alone is about L bytes per row: a training split at L=1001, ~18.7 M rows, needs over 20 GB). Make `check_genome` read the rows of one chromosome at a time, so a training split fits in a normal job, or ask for more memory (e.g. `--mem=64G`)?
- (found 2026-12-04 20:11) The coordinate and value rules (`src/verify/values.py`) run only in the separate `verify` task, not inside every `prepare` run (the third proposal of 19:27). Copy them into the pipeline's checks as well (they would then be pipeline code, no longer independent), or keep them separate?

## Log

### 2026-12-11 17:57 · Decision
- **Q:** The user pasted a "Planning and implementation workflow": before implementing anything, "always present a clear, structured implementation plan and wait for my explicit approval"; implement one approved step at a time; report after each step and stop; "Approval of the overall plan does not constitute approval of all implementation steps."
- **A:** Adopted from now on. Each implementation request gets a plan first (understanding, current implementation, proposal, files and functions touched, reuse, assumptions and alternatives, small testable steps); no code changes before approval; one step per approval, then a report (what, files, how it works, tests, open issues, next step) and a stop; a problem or deviation is discussed before going on. No task came with the message, so nothing was implemented.
- **Changes:** none in the repo besides this entry. The workflow is saved in Claude's memory for this project (outside the repo) so later sessions follow it.
- **Choices:** read-only exploration for the plan, answers to questions and this log's entries are done without asking for approval. Why: the plan needs the first, and CLAUDE.md requires the entry every turn. Not taken: adding the workflow to `CLAUDE.md` (a tracked file; not asked for).

### 2026-12-11 18:00 · Job
- **Q:** (follow-up of "check if the job finished and compare with misaac")
- **A:** Job 24892222 completed (gnode39, rtx4090, 4 min 42 s, exit 0, commit 54da264): 21,756 QKI L201 test windows scored, none skipped, 43 files, 388 MB in `<root>/predictions/coral/eclip_l201_test_attention_profiles/QKI/`. Compared row by row with misaac's finished QKI run: bit-identical.
- **Ran:** comparison (temporary script, session scratch): same 43 files, 21,756 rows, columns and types; every input and count column equal; `interaction_probability` max difference 0; 0 differing predictions; `protein_to_rna_profile` (10,292,400 values) and `rna_to_protein_profile` (89,025,552 values) max difference 0; QKI AUROC 0.502143 from both (10,878 positives of 21,756).
- **Not done:** other RBPs and window lengths; no array job. misaac's `complete.json` has no `scored_rows`/`skipped_overlength_rows` fields (older version of his script); ours has them.

### 2026-12-11 17:55 · Job
- **Q:** "check if the job finished and compare with misaac"
- **A:** Job 24892222 has not started (pending, `QOSGrpGRES`; no other job uses `job_debug`), so there is no output to compare yet. A background watcher waits for the job to end; the row-by-row comparison script is ready and was tried on the 8-row trial output against the first 8 rows of misaac's QKI run (same columns and types, probability difference at most 1.0e-06, no differing prediction).
- **Changes:** none in the repo besides this entry. The comparison script is a temporary file in the session scratch folder, not in the repo.
- **Not done:** the comparison on the full QKI run.

### 2026-12-11 17:45 · Job
- **Q:** "yes install hydra and cancel the second job"
- **A:** Installed `hydra-core` 1.3.8 into the conda env `coral` with pip (it brought `omegaconf` 2.3.1 and `antlr4-python3-runtime` 4.9.3; nothing else changed: torch 2.6.0, transformers 4.57.3, peft 0.18.0). Cancelled job 24892224. Job 24892222 (`job_debug`, QKI L201) is still pending (`QOSGrpGRES`) and can now run.
- **Changes:** none in the repo besides this entry and the open question below.
- **Ran:** `scripts/predict_coral.py predict.rbp=QKI --cfg job --resolve` in the `coral` env with only the repo on `PYTHONPATH`: resolves. `squeue --me`: only 24892222.
- **Not done:** `pytest` is still not in the `coral` env; the weights tests keep using the scratch folder.

### 2026-12-11 17:40 · Change
- **Q:** "implement how you did while keeping his code on the side in misaac/protein_embedding integrate into the repo keep the orginial as a copy then run tests against to see you correctly cleanly and conciesely without verbose implement it"
- **A:** `scripts/misaac/protein_embedding/` is now also the task `proteins` plus a CORAL states writer; the originals are untouched and the tests run both on the same inputs (identical files).
- **Changes:** `src/proteins/__init__.py`, `src/proteins/registry.py` (new): `resolve_proteins`, `filter_proteins`, `validate_registry`, `prepare_proteins` and misaac's helpers (`read_manifest`, `manifest_context`, `collect_manifest_rows`, `search_uniprot`, `fetch_protein`). `conf/proteins.yaml` (new): steps, `manifest_dir`, `all_manifests`, `output_dir`, `uniprot_url`, `max_residues` 1022, `registry_dir`, `aliases`, `expected` counts. `scripts/prepare_proteins.py` (new). `src/coral_pipeline/proteins.py` (changed): `save_protein_states(cfg)`. `conf/coral.yaml` (changed): `protein_states:` block. `scripts/cache_coral_protein_states.py` (new). `tests/test_proteins_registry.py` (new, 9 tests, default suite); `tests/test_coral_proteins.py` (changed, 1 test, marker `coral`). `docs/INPUT_REGISTRY.md`, `docs/CORAL.md` (changed).
- **Choices:** one task with `proteins.steps` instead of three scripts (pattern of `verify.checks`). Aliases, UniProt URL, length limit and expected counts moved from module constants to the config. Default `all_manifests: true` (the committed registry has the hg19 rows; misaac's flag defaults to off). Default `output_dir` = `paths.protein_data_dir`, an unused folder, so the existing inputs in `esm2_embedding_dir/data` are not overwritten. `cache_coral_lora_states.py` is a wrapper around a script that exists only in misaac's CORAL copy; ours does the work itself with `load_model` and refuses an existing output file. `save_protein_states` reads the FASTA with the registry's reader (upper-cases the sequence; misaac's cache script does not; the FASTA is upper case). Not kept: his CSV input option for the cache.
- **Ran:** pixi `pytest tests/test_proteins_registry.py`: 9 passed (manifest rows equal; resolve with a fake UniProt and filter write byte-identical files; committed registry valid; three broken registries refused with the original's message). Whole suite: 362 passed, 53 deselected. Steps filter+validate on a copy of the real inputs: the three outputs are byte-identical to misaac's files in `protein_embedding_esm2raw/data`, 111 selected. CORAL env: `tests/test_coral_proteins.py`: 9 passed; `save_protein_states` on SUB1, NCBP2, QKI (CPU) vs the existing file: same keys, token IDs, hashes, headers; states differ by at most 6.0e-06. `ruff check .` passed.
- **Dropped:** two test cases of mine edited a registry row that was not there; corrected.
- **Not done:** step resolve was not run against UniProt (network; tested with a fake); no new states file written to the shared root. The two pending jobs (24892222, 24892224) still lack `hydra-core` in the `coral` env; not installed, not cancelled.

### 2026-12-11 17:35 · Job
- **Q:** "i submitted the jobs"
- **A:** Checked them: 24892222 (`job_debug`, 20 min) and 24892224 (`job_gratis`, 1 h), both `rrb-coral-predict`, both pending. `hydra-core` is still not in the conda env `coral`, so both will stop at `import hydra` unless it is installed before they start. Asked again for approval to install; nothing installed, nothing cancelled.
- **Changes:** none besides this entry.
- **Ran:** `squeue --me`, `sacct`, `scontrol show job`; `python -c "import hydra"` in the `coral` env: ModuleNotFoundError.

### 2026-12-11 17:25 · Change
- **Q:** "yes write the sbatch and fix the comment"
- **A:** `scripts/slurm/predict_coral.sbatch` written, not submitted. The comment above `models:` corrected. The job cannot run yet: the conda env `coral` has no `hydra-core`; asked for approval to install it.
- **Changes:** `scripts/slurm/predict_coral.sbatch` (new): one RBP per job (`[RBP]`, default QKI), `gratis`, `gpu`, `rtx4090:1`, 4 CPUs, 16G, 1 h; activates `coral`; exports `PYTHONPATH=$W` (the repo is not installed in that env), offline Hugging Face flags, thread count. `scripts/predict_coral.py` (changed): sets `HF_HOME` from `cfg.paths.hf_cache_dir` when unset, so the path is not repeated in the job file. `conf/paths/default.yaml` (changed): comment above `models:` (no `pip install -e`, no patched upstream `model.py`). `docs/CORAL.md` (changed): cluster commands.
- **Choices:** no `--array` over RBPs yet: picking the RBP from the task index needs either logic in the sbatch file or a new setting; left until the all-RBP run is wanted (not taken: misaac's `mapfile` over the folder). `job_debug` is given on the command line for the QKI test, not in the header, so the same file serves longer RBPs. 1 h default: misaac's QKI files were written within about a minute.
- **Ran:** `bash -n`: ok. `sbatch --test-only` (nothing submitted; `squeue --me` empty): accepted, estimated start tomorrow 12:00 on `gratis`, immediately with `--qos=job_debug`. The entry script end to end on 8 real QKI rows, CPU, temp folders, `HF_HOME` unset: 1 shard, `complete.json` with 8 scored. `ruff check .` passed.
- **Dropped:** first trial failed with `No module named 'src'`: the repo root must be on `PYTHONPATH` in the `coral` env; added to the job file.
- **Not done:** no job submitted; no package installed.

### 2026-12-11 17:15 · Question
- **Q:** "what is the run you want to do" (with the comment above `models:` in `conf/paths/default.yaml` selected)
- **A:** Explained the Part 4 run: one GPU job scoring all QKI L201 test windows with `scripts/predict_coral.py` into `paths.coral_runs_dir`, then a comparison with misaac's finished QKI run; nothing is submitted without the user's word. Noted that the selected comment is outdated (no `pip install -e` and no patched `model.py` needed any more) and offered to correct it.
- **Changes:** none besides this entry.

### 2026-12-11 17:05 · Change
- **Q:** "yes go ahead with part 3"
- **A:** Part 3 done: `python scripts/predict_coral.py predict.rbp=QKI` scores one RBP's windows with the saved protein states, as misaac's script does. On the first 16 QKI L201 windows our probabilities equal misaac's saved ones (max difference 1.2e-06). Stopped for approval before Part 4 (sbatch file and full comparison).
- **Changes:** `src/coral_pipeline/predict.py` (new): `predict_windows(cfg)`, `score_sequences`, misaac's `profile_array`, `write_shard`, `write_skipped_shard`. `scripts/predict_coral.py` (new): Hydra entry point. `conf/coral.yaml` (changed): `predict:` block (`rbp`, `batch_size` 4, `rows_per_shard` 512, `max_rna_tokens` 512, `seed` 42). `conf/paths/default.yaml` (changed): `coral_runs_dir` = `<prediction_dir>/coral/eclip_l<length>_<split>_attention_profiles`, so nothing goes into misaac's results. `tests/test_coral_predict.py` (new): 5 tests; `tests/test_coral_model.py` (changed): config assertions. `tests/test_coral_proteins.py`: line 1 had gained four leading spaces since the last commit (not by me; a syntax error), restored. `docs/CORAL.md` (changed): section 5.
- **Choices:** `max_rna_tokens` default 512 = misaac's value, `null` = no limit; counts special tokens as his check does. Misaac's field names for the limit kept in the output files (comparison), plus `max_rna_tokens` in `metadata.json`. `write_shard` takes the `scores` dict instead of seven lists (same columns and dtypes). The model is loaded before `metadata.json` is written so the head count comes from the model, not a literal 12. Output columns in misaac's order (`OUTPUT_COLUMNS`), not the source order. Progress via `logging`, not `print`. The script calls `add_coral_repo` before importing the module, because the module imports `coral`.
- **Ran:** CORAL env, login node CPU: all CORAL tests, 41 passed after two test fixes (218-260 s per run). `score_sequences` equals a direct unpadded model call with on-the-fly protein encoding within 1e-5; a 3500-nt RNA (above 512 tokens) is skipped at the limit and scored with `null`; `predict_windows` on 10 real QKI rows in a temp folder writes 3 shards, 1 skipped row, correct `complete.json`, and a second run rewrites nothing; vs misaac's `part-000000.parquet` (16 rows): probability gap 1.2e-06, profile gap 6.0e-07, same predictions and token counts. `scripts/predict_coral.py predict.rbp=QKI --cfg job --resolve` resolves. `ruff check .` passed; pixi `pytest`: 353 passed, 52 deselected.
- **Dropped:** two wrong test expectations of mine: output columns in source order (they follow misaac's list), and the parquet list type name `item` (it reads back as `element`).
- **Not done:** no sbatch file, no job, no full-RBP run, no AUROC (Part 4 and later). `scripts/misaac/` untouched. `<root>/predictions/` does not exist yet; the first real run creates it.

### 2026-12-11 16:45 · Question
- **Q:** "yes present the part 3 proposal"
- **A:** Presented the Part 3 proposal: `src/coral_pipeline/predict.py` (`predict_windows(cfg)`, `score_sequences`, misaac's shard writers), a `predict:` block in `conf/coral.yaml` (`rbp`, `batch_size`, `rows_per_shard`, `max_rna_tokens`, `seed`), `paths.coral_runs_dir`, `scripts/predict_coral.py`. Stopped for approval; no code written.
- **Changes:** none besides this entry.

### 2026-12-11 16:30 · Change
- **Q:** "yes go ahead with part 2"
- **A:** Part 2 done: `load_protein_states` reads one RBP's saved protein states and checks them against the FASTA. Stopped for approval before Part 3 (scoring function, config, script).
- **Changes:** `src/coral_pipeline/proteins.py` (new): `load_protein_states(cache_path, fasta_path, rbp, protein_tokenizer)`. `tests/test_coral_proteins.py` (new): 8 tests, marker `coral`. `docs/CORAL.md` (changed): new section 4.
- **Choices:** CORAL's `read_fasta` reused instead of misaac's own reader (same name rule, header up to the first `|`). Extra sha256 check of the sequence (ours; the states file stores `sequence_sha256`). Only the `{"embeddings": ...}` layout is read (misaac also accepts a file without that level; ours has it). Returns CPU, unbatched tensors under CORAL's key names; no `protein_positions` (one line from `special_tokens_mask`, needed only for attention profiles in Part 3). Not kept from misaac here: the "protein has no non-special tokens" check, which belongs with `protein_positions`.
- **Ran:** CORAL env, login node: `pytest tests/test_coral_proteins.py -m coral`: 8 passed (187 s, of which 160 s library import). All 111 saved proteins pass the hash and token-ID checks against the FASTA; QKI is `[343, 640]`. `ruff check .` passed; pixi `pytest`: 353 passed, 47 deselected.
- **Not done:** scoring loop, config, script (Part 3); `scripts/misaac/` untouched.

### 2026-12-11 16:10 · Question
- **Q:** "yes present the part 2 proposal"
- **A:** Presented the Part 2 proposal (protein cache reader): one function `load_protein_states(cache_path, fasta_path, rbp, protein_tokenizer)` in a new `src/coral_pipeline/proteins.py`, reusing CORAL's `read_fasta`, repeating misaac's checks (RBP in FASTA and cache, 2-D state, cached token IDs equal a fresh tokenization) plus a sequence sha256 check of ours. Stopped for approval; no code written.
- **Changes:** none besides this entry.

### 2026-12-11 15:50 · Change
- **Q:** "Yes, start with Part 1." with rules for the integration: keep `scripts/misaac/` unchanged as a reference; reuse CORAL and `src/coral_pipeline/` functions; `scripts/` for entry points, `src/` for logic; no unnecessary wrappers; preserve misaac's inference behaviour; distinguish original CORAL, misaac's additions and ours; make the maximum RNA token length configurable (experimental restriction vs model limit); "Implement only Part 1 for now ... Wait for my approval before proceeding to Part 2."
- **A:** Part 1 done: `protein_hidden_states` (misaac's argument) is accepted by our `Coral.forward` and `CoralPretraining.forward`. Stopped for approval before Part 2 (protein cache reader).
- **Changes:** `src/coral_pipeline/model.py` (changed): `Coral.forward` gains `protein_hidden_states` (protein encoder skipped, projection still applied once); new override of `CoralPretraining.forward` = original body + `protein_hidden_states` and `rna_hidden_states` handed to `self.bert`; line markers now `# + misaac` / `# + ours`. `tests/test_coral_model.py` (changed): 7 new weight tests. `docs/CORAL.md` (changed): section 3 rewritten for both arguments.
- **Choices:** reuse `_check_hidden_states` for the protein checks instead of copying misaac's four inline checks (same conditions, one helper; his error texts are not kept). No `encode_proteins` method (misaac added one; the original inline encoder call stays, so fewer changed lines). `protein_batch` keeps no `None` default (misaac's has one, but his code then requires it anyway). `protein_hidden_states` placed before `rna_hidden_states` so it has the position it has in misaac's `Coral.forward`. `CoralPretraining.forward` body repeated in our file because the `self.bert(...)` call sits inside it; a wrapper could not pass the arguments through.
- **Ran:** CORAL env, real weights, login node CPU: `pytest tests/test_coral_model.py -m coral`: 21 passed (237 s). Default path of the full model bit-identical to the original `forward` (predictions, probabilities, logit margin, attentions); injected protein states (and protein + RNA states) bit-identical, hooks show the encoders are not called; QKI states from the cache vs on-the-fly: max probability difference 5.1e-09; 2-D, wrong-length and projected (768) states refused. Line diff against the original: only marked lines, the signature, the docstring and the indentation of the wrapped encoder calls differ. `ruff check .` passed; pixi `pytest`: 353 passed, 39 deselected. `ruff format --check .`: clean except the untracked `CORAL_failure.md`.
- **Not done:** max RNA token length setting (belongs to Part 3, where the windows are tokenized); cache reader (Part 2); `scripts/misaac/` untouched.

### 2026-12-11 16:05 · Change
- **Q:** "lets kind of undo and I want instead to use misaac code misaac/coral make clean the repo up a bit"; answers to my questions: "not remove everything but implement what misaac/coral did and clean that and build upon"; make it runnable from the user's clone; fix misaac's 15 lint errors; then "Keep the existing implementation in `misaac` as a reference for now. The goal is to integrate the relevant functionality into the main `scripts/` and `src/` directories in a clean, concise, and modular way".
- **A:** Lint errors fixed now. For the integration I presented a proposal and stopped for approval (see the reply); no integration code written yet. Nothing of `src/coral_pipeline/` was removed.
- **Changes:** `scripts/misaac/coral/*.py`, `scripts/misaac/protein_embedding/*.py`, `tests/test_misaac_protein_registry.py` (changed): import order, two redundant `int()` casts, one unused `noqa` (ruff `--fix`), and the executable bit on the six scripts with a shebang. Why: `ruff check .` passes on the whole repo again. Behaviour unchanged.
- **Ran:** `ruff check .`: All checks passed. `pytest tests/test_misaac_protein_registry.py`: 4 passed.
- **Not done:** the truncated end of `scripts/misaac/coral/predict_window_attention_profiles.py` is not restored: the file stays a reference, and its function moves to `src/` + `scripts/` in the proposal.

### 2026-12-11 15:40 · Change
- **Q:** "lets first branch out"
- **A:** Created and switched to the branch `aganshof/coral-pipeline` from the current HEAD of `aganshof/sequence-sets-verify`. Local only, nothing pushed.
- **Choices:** name `aganshof/coral-pipeline` (the `aganshof/<topic>` pattern of the existing branch, topic = the package name). The old branch was left where it is: it still contains today's CORAL commits (from `7574ff5` on). Not taken: moving `aganshof/sequence-sets-verify` back to `9a0c3e5` so that the CORAL work is only on the new branch; that rewrites a branch and was not asked for.
- **Not done:** the uncommitted items that are not from these sessions (`scripts/slurm/verify_sequences.sbatch`, the two deleted `__init__.py`, untracked `CORAL_failure.md`) came along unchanged.

### 2026-12-11 15:30 · Question
- **Q:** "this is the function I dont understand: _check_hidden_states("
- **A:** Explained `_check_hidden_states` in `src/coral_pipeline/model.py`: a guard that only runs when precomputed states are passed to `Coral.forward`; it compares the tensor's shape and device with the batch's attention mask and the expected hidden size and raises `ValueError` on a mismatch; it computes and returns nothing. No code change.

### 2026-12-11 15:15 · Question
- **Q:** "explain model.py what you changed exactly and what ach function does exactly"
- **A:** Walked through `src/coral_pipeline/model.py` part by part: the imports of the original classes, `_check_hidden_states`, `Coral.forward` (original body + `rna_hidden_states`, the only behavioural change), and `CoralPretraining.__init__` (switches `self.bert` to our `Coral`). No code change.

### 2026-12-11 15:00 · Change
- **Q:** "yes go ahead with step 4"
- **A:** Step 4 done: our `Coral.forward` accepts precomputed RNA states and then skips the RNA encoder. Default path bit-identical to the original; injected states give bit-identical outputs.
- **Changes:**
  - `src/coral_pipeline/model.py` (changed): `Coral.forward` = the original body (model.py:554-584) plus the optional argument `rna_hidden_states`, added lines marked `# +`; new helper `_check_hidden_states` (3 dimensions, first two equal the mask, hidden size, same device). Why: enter the backbone after the RNA encoder.
  - `tests/test_coral_model.py` (changed): fixture `example_batch` (CORAL's tokenization + collator) and 8 new test cases: default path vs `OriginalCoral.forward` on the same instance (with and without attention), injected states vs default run with a hook proving the RNA encoder is not called (with and without attention), values at padded positions do not matter, three refusals.
  - `docs/CORAL.md` (changed): section 3.
- **Choices:**
  - The copied body is kept in the original layout inside `# fmt: off` / `# fmt: on`. Why: ruff format would rewrap 15 lines and hide what really changed. A `difflib` comparison with the original shows only the signature, a docstring and the marked lines differ.
  - The expected hidden size is read from `self.projection.out_features` (768). Why: no new constant; it is the size the cross encoder receives. Not taken: reading the RNA encoder's config.
  - The default path is compared by calling `OriginalCoral.forward(ours.bert, ...)` on the same object. Why: same weights by construction, so any difference would come from the code.
  - Example batch: CORAL's 3 sample pairs plus a shortened copy of the first (RNA 30 nt, protein 40 aa). Why: the 3 samples have near-equal lengths and gave no padding.
- **Ran:** `ruff check`: clean; `ruff format --check .`: clean except the untracked `CORAL_failure.md` (after formatting the code blocks of `docs/CORAL.md`). CORAL env, `pytest tests/test_coral_model.py -m coral`: 14 passed (211 s). Pixi env, the two CORAL test files: 1 passed, deselected otherwise.
- **Dropped:** first version of the example batch used 2 sample pairs (no padding: the padding test failed on its own precondition), then `head(4)` of a 3-row file (IndexError); replaced as above.
- **Not done:** the argument is on `model.bert` only; `CoralPretraining.forward` (probabilities) passes it on in Step 8. Protein states, cross outputs and early stop are Steps 5-7.

### 2026-12-11 14:20 · Question
- **Q:** "yes present the step 4 proposal"
- **A:** Presented the Step 4 proposal and stopped for approval; nothing implemented. Proposal: override `forward` in our `Coral` subclass with CORAL's original body plus one optional argument `rna_hidden_states` (`[B, R, 768]`): when given, the RNA encoder call is skipped and `rna_batch` only needs `attention_mask`. A small shape check precedes it. Tests on the real weights: default call identical to the original; states captured from the RNA encoder and passed back give identical outputs; the RNA encoder is not called; wrong shapes are refused.

### 2026-12-11 14:05 · Change
- **Q:** "yes go ahead with step 3"
- **A:** Step 3 (tokenization) done. CORAL's `tokenize_for_inference` and `CoralDataCollator` are used unchanged; the one new function gives the nucleotide span of each RNA token.
- **Changes:**
  - `src/coral_pipeline/tokenization.py` (new): `rna_offset_mapping(rna_tokenizer, sequences, max_length=None)`. Why: CORAL never requests offsets, and later work needs to map tokens to nucleotides.
  - `tests/test_coral_tokenization.py` (new): 6 tests marked `coral` (tokenizer files only, no weights): the original tokenization and collator on a two-pair example, offsets aligned with CORAL's token ids, token text and full coverage, truncation, fast-tokenizer requirement.
  - `docs/CORAL.md` (new): setup, model loading, tokenization with the example.
- **Choices:**
  - A separate function instead of an adapted `tokenize_for_inference`. Why: the collator passes on only the keys it knows, so an added `offset_mapping` key would be lost; both originals stay untouched.
  - Offsets are returned unpadded as lists of `(start, end)` tuples, one list per sequence. Why: same form as the unpadded `rna_input_ids` of `tokenize_for_inference`. Not taken: a padded tensor (padding belongs to the collator).
  - No protein offsets. Why: the ESM-2 tokenizer is not a fast tokenizer and has one token per residue.
  - The function raises `ValueError` for a tokenizer that is not fast, instead of the tokenizer's own less clear error.
- **Ran:** `ruff check`, `ruff format --check`: clean. `pytest tests/test_coral_tokenization.py -m coral` in the CORAL env: 6 passed (185 s, almost all of it importing the libraries). In the pixi env the two CORAL test files give 1 passed, 12 deselected.
- **Not done:** no encoder call and no `forward` change (Step 4, needs approval).

### 2026-12-11 13:40 · Question
- **Q:** "ok continue to next step"
- **A:** Presented the Step 3 proposal (tokenization) and stopped for approval; nothing implemented. Proposal: reuse CORAL's `tokenize_for_inference` and `CoralDataCollator` unchanged; add one function `rna_offset_mapping(rna_tokenizer, sequences, max_length=None)` in a new `src/coral_pipeline/tokenization.py`, plus tokenizer-only tests.
- **Ran:** CORAL's tokenization and collator on a two-pair toy example in the CORAL env (tokenizers only) to show ids, masks, padding and offsets: RNA pads with id 3, protein with id 1; `N` becomes `[UNK]` (id 0) with offset (13, 14); `[CLS]`/`[SEP]` have offset (0, 0); the ESM-2 tokenizer is not a fast tokenizer, so it has no offsets (one token per residue anyway).

### 2026-12-11 13:20 · Question
- **Q:** "what is the mode provenance function"
- **A:** `model_provenance(repo, checkpoint)` in `src/coral_pipeline/loading.py` returns two identifiers: the git commit of the CORAL clone and the SHA-256 of `adapter_model.safetensors`. It does not load or change the model; it is meant to be written next to results and saved embeddings so they can be traced to the exact code and weights. Nothing calls it yet.

### 2026-12-11 13:05 · Question
- **Q:** "make sure the protein ecoder you put in coral is the lora finetuned one like coral"
- **A:** Yes. `load_model` loads plain ESM-2 first and then merges CORAL's adapter into it (same calls as CORAL's `predict.py`). Checked on the real weights: 182 of the 517 weight tensors shared with plain `facebook/esm2_t30_150M_UR50D` differ from it; on QKI the encoder reproduces the saved fine-tuned states (`paths.coral_protein_states`) to 6.0e-06, while plain ESM-2 is off by 3.3 (mean absolute value of the states: 0.20).
- **Changes:** `tests/test_coral_model.py` (changed): new test `test_protein_encoder_is_the_lora_finetuned_one` (marker `coral`). Why: keep the check.
- **Ran:** `pytest tests/test_coral_model.py -m coral` in the CORAL env: 6 passed.

### 2026-12-11 12:46 · Change
- **Q:** "I do not want to build an entirely new inference framework from scratch if CORAL already provides much of the required functionality ... subclassing CORAL's existing classes and adapting their forward methods ... Implement only one approved component at a time." The plan was approved; its approval covers Step 2 (model loading) only.
- **A:** Step 2 done: the original CORAL model loads into two subclasses of ours that change nothing yet, and on the real weights they are identical to the original (same state dict, same outputs).
- **Changes:**
  - `src/coral_pipeline/__init__.py` (new): package docstring. Why: home of the CORAL adaptations.
  - `src/coral_pipeline/model.py` (new): `Coral(coral.model.Coral)` with no change; `CoralPretraining(coral.model.CoralPretraining)` whose `__init__` switches `self.bert` to our `Coral`. Why: later steps add optional arguments to `forward` here, next to the original names.
  - `src/coral_pipeline/loading.py` (new): `add_coral_repo` (puts `<repo>/src` on `sys.path`), `load_model` (the calls of CORAL's `scripts/predict.py:55-65` with our subclass), `model_provenance` (clone commit + adapter SHA-256).
  - `conf/coral.yaml` (new): `model:` block only (`repo`, `checkpoint`, `rna_encoder` from `paths.models.coral.*`, `protein_encoder`, `device`).
  - `tests/test_coral_model.py` (new): 1 CPU test of the config, 5 tests marked `coral` on the real weights.
  - `pyproject.toml` (changed): marker `coral`, deselected by default (`-m 'not realdata and not coral'`).
- **Choices:**
  - `load_model` is in `loading.py`, not `model.py` as the plan said. Why: `model.py` imports `coral` at the top (needed to subclass), so the function that makes `coral` importable cannot live in it. Not taken: defining the subclasses inside a function (harder to compare with the original file).
  - `self.bert.__class__ = Coral` instead of rebuilding `self.bert`. Why: the original constructor builds it itself; rebuilding would load both encoders twice. The subclass adds no parameters, so checkpoint keys are unchanged (tested).
  - `load_model` returns the model as CORAL's script does; provenance is a separate function. Not taken: a wrapper object around the model.
  - `protein_encoder` id is a setting in `conf/coral.yaml`, not a path (as decided 2026-12-10 20:24).
  - `conf/coral.yaml` lists `data` in its defaults although it uses nothing from it. Why: `conf/paths/default.yaml` has keys that interpolate `${data.length}`, so `--cfg job --resolve` needs the group.
  - The weights tests ran on the login node CPU with 4 threads (decision 2 of the plan was not answered; no job was submitted).
  - Tests fix the torch seed before building each model. Why: a few weights are neither pretrained nor in the checkpoint and would otherwise differ between two builds.
- **Ran:** `ruff check` and `ruff format --check` on the new files: clean. `pixi run pytest`: 353 passed, 17 deselected. Weights tests with `~/.conda/envs/coral/bin/python -m pytest tests/test_coral_model.py -m "coral or not coral"` (`HF_HOME=<root>/protein_embedding/huggingface_cache`, offline): 6 passed in 223 s, peak 3.7 GB. `model_provenance`: commit `2ad656c8b4cb85697920d9241c2baa43a7a39357`, adapter `95ca515b…a68082db`. `git status` of `Models/Coral`: unchanged.
- **Dropped:** nothing.
- **Not done:** no `forward` change, no tokenization, no storage, no pipeline script (later steps, each needs approval). The CORAL conda env has no `pytest`, `hydra-core` or `omegaconf`; they were put in a scratch folder (`pip install --target`, used through `PYTHONPATH`) so the env itself is unchanged. A reproducible CORAL environment is still to be proposed.

### 2026-12-11 12:40 · Decision
- **Q:** A series of requests on a modular CORAL inference pipeline (spec with Experiments 1-3; then "Modular CORAL inference framework" with step-by-step approval; then "based as closely as possible on the original CORAL functions").
- **A:** Experiments are postponed. Approved design: reuse CORAL's `CoralConfig`, classes, `tokenize_for_inference`, `CoralDataCollator`, `read_fasta` as they are; adapt `Coral.forward`, `CoralPretraining.forward` and `predict_interactions` minimally in `src/coral_pipeline/` (optional `rna_hidden_states`, `protein_hidden_states`, `cross_outputs`, `pooled_output`, `stop_after`, `return_intermediates`); storage is new and designed at Step 10. 15 steps, each explained, tested and approved separately.
- **Ran (read-only explorations):** repo conventions; CORAL model internals (first attempt stopped by the model's safeguards, redone after the user switched the session model); data feasibility on HepG2 rep1 test (14,917 genes, 515,398 sites: median gene 6,366 DNABERT-2 tokens, only 10.9% of sites lie in a gene that fits 6,000 tokens; CORAL was trained on RNAs under 6,000 nt).
- **Earlier decisions kept for the later experiment phase:** context region centred on the site (2,001 / 5,001 / 10,001 nt) for the window-after-embedding experiment; gene chunks of 5,001 nt with stride 2,500 and max/mean pooling for the pair-level experiment; HepG2 first; baseline re-scored and cross-checked.

### 2026-12-11 12:35 · Question
- **Q:** "how the data will be loaded into coral"; "how are the embeddings of the proteins saved and how do you retrieve their identity"; (2026-12-10) "explain how it uses the cahced embeddings".
- **A:** CORAL receives token ids and masks, not files. Protein states are one `.pt` dictionary keyed by RBP label (`paths.coral_protein_states`): per entry `last_hidden_state [tokens, 640]`, `attention_mask`, `input_ids`, `sequence_sha256`, `source_fasta_header`. Identity is the label (same in the data folder, the `RBP` column, the FASTA header and the cache key), guarded by re-tokenising the FASTA record and comparing token ids.

### 2026-12-10 20:24 · Change
- **Q:** "this was the sbatch to run: [coral_eclip_attention_profiles.sbatch]" / "from this maybe I want to maybe configure in configs so thats its easier to run" / "like that we have the maybe embeddings path and such already stored in the config" / "I would like to use the coral model here [paths.models.coral]"
- **A:** Asked the scope; the user chose **paths only** (no new task, script or sbatch) and then chose **their own clone** over misaac's checkout. Added the inputs and outputs of CORAL window-attention inference to `conf/paths/default.yaml`.
- **Changes:**
  - `conf/paths/default.yaml` (changed), under EMBEDDINGS: `esm2_embedding_dir` (`protein_embedding_esm2raw`), `rbp_fasta` (the 111-record FASTA), `coral_dir` (`<root>/CORAL`), `coral_protein_states` (the 151 MB `.pt` of LoRA-merged, unprojected ESM-2 token states). Under OUTPUTS: `coral_results_dir` and `coral_attention_dir` (`eclip_l${data.length}_${data.split}_attention_profiles`, which reproduces the existing folder names). Under MODELS: `models.coral.rna_encoder` (the DNABERT-2 directory in the user's clone). Comments say what each holds and that the colleague's 161 GB of finished runs already fill `coral_attention_dir` for all 98 RBPs at five lengths, so a new run needs its own output folder.
  - `tests/test_config.py` (changed): asserts `rbp_fasta`, `coral_protein_states`, `coral_attention_dir` and `models.coral.rna_encoder` against the default root.
- **Choices:**
  - Key name `coral_dir` matches the one `vhohenesche/prott5-embedding` already uses for the same folder, so merging that branch conflicts less.
  - Added and then removed a `paths.external.coral_code` key for misaac's checkout (the "decide later" answer), because the user then chose their own clone. Why it was tempting: that checkout is the only code that runs this path today. Why removed: the config should name one CORAL, and an out-of-root path would also break the "every storage path lives under `paths.root`" invariant of CLAUDE.md and `test_root_from_env`.
  - Dropped a `models.coral.protein_encoder: facebook/esm2_t30_150M_UR50D` key after adding it: a Hugging Face model id is a setting, not a storage path, so it does not belong in `conf/paths/`. It belongs in a task or model config when one exists.
- **Ran:** `pytest tests/test_config.py` 7 passed; `ruff check` on `src`/`tests`/`conf` clean except the inherited `I001` in `tests/test_misaac_protein_registry.py`; `ruff format` applied to `tests/test_config.py`. Resolved all seven new paths from the `prepare` config and confirmed each exists on disk.
- **Issue (blocks running it from the user's clone):** `scripts/misaac/coral/predict_window_attention_profiles.py` imports the `coral` package, so the clone must be `pip install -e`'d into the coral env, and scoring from `coral_protein_states` needs `model.py` to accept `protein_hidden_states`, which upstream (and so the user's clone) does not. Misaac's copy also inserts its own `src/` on `sys.path` instead of relying on the install.
- **Issue (the pasted sbatch cannot be submitted as written):** `#SBATCH --partition=gpu` with `--qos=job_gpu_preemptable` is rejected: `scontrol` shows `gpu` allows only `job_gratis,job_debug,job_gpu,job_interactive`, while `job_gpu_preemptable` is allowed on `gpu-invest`. `sacct` confirms every task of arrays 24632321 and 24784141-44 actually ran on `gpu-invest`. Its other values are misaac's: `$SLURM_SUBMIT_DIR/coral`, `$workspace/.conda/envs/coral/bin/python`, his `logs/` (the user has ACL write access there) and an output folder where every RBP is already `complete.json`.
- **Issue (confirmed, found by the 20:22 entry):** our merged copy of the script is **4 lines short of misaac's**: it ends at the last `print` and has no `if __name__ == "__main__": main()`. Running it does nothing and exits 0, which looks like success. The other differences are only our 100-character reformatting plus the `sys.path` line.
- **Not done:** no new task, script or sbatch (the user's choice), nothing ported into the clone, nothing submitted. Not committed.

### 2026-12-10 20:22 · Question
- **Q:** "in this code do we run coral if so where" (`scripts/misaac/coral/predict_window_attention_profiles.py`)
- **A:** Yes. CORAL is imported from the CORAL repo (`from coral.model import CoralConfig, CoralPretraining`, lines 36-37; the comment says to `pip install -e` the clone first). `load_model` (98-105) builds `CoralPretraining` from DNABERT-2 + ESM-2, loads the LoRA checkpoint (`coral-epoch-9` by default) with `PeftModel.from_pretrained(...).merge_and_unload()`, moves it to the device and calls `eval()`. `main` calls it at line 258. The forward pass is lines 320-325, `model(rna_batch, {"attention_mask": ...}, output_attentions=True, protein_hidden_states=...)`, on batches of 4 windows. It returns the prediction, the class probabilities and the cross-attention; line 344 keeps `P(class 1)`, lines 326-328 keep the last layer's attention. The protein encoder does not run here: lines 198-205 load the RBP's cached ESM-2 states from `--protein-embedding-cache` (made beforehand by `scripts/misaac/protein_embedding/cache_coral_lora_states.py`, which calls CORAL's `cache_finetuned_protein_embeddings.py`), and lines 207-220 only tokenize the protein to check the cached token ids match the FASTA.
- **Issue found:** the repo copy (378 lines, identical to misaac's `CS-433-RNA-LM/rna-rbp-benchmark/` copy) is cut off. It has no `if __name__ == "__main__": main()`, so `python scripts/misaac/coral/predict_window_attention_profiles.py ...` (as in `docs/CORAL_INFERENCE.md:80`) defines the functions and exits without running CORAL. It also never writes `complete.json`, which line 190 checks for. The version misaac actually ran, `CS-433-RNA-LM/coral/scripts/predict_window_attention_profiles.py` (382 lines, modified 2026-12-10 08:15), has both at the end (lines 359-382: count the skipped rows, write `complete.json`, call `main()`). Apart from that, the two differ only in line wrapping and in how `coral` is imported (the original adds `<coral repo>/src` to `sys.path`). So the published results come from code that is fine; only the copy here does not run. Added to Open questions.
- **Ran:** read the script; `grep` for a main guard and for callers; `diff` against both of misaac's copies; read `cache_coral_lora_states.py` and the run command in `docs/CORAL_INFERENCE.md`.
- **Not done:** the copy was not fixed, because the user asked a question and did not request a change.

### 2026-12-10 20:12 · Question
- **Q:** "can you look in missac and see how he ran inference given the data" / "using the already embedded proteins"
- **A:** Three jobs in `temp/misaac/code/CS-433-RNA-LM/coral/jobs/`, all submitted from the workspace root (`SLURM_SUBMIT_DIR` finds `coral/` and `.conda/envs/coral`).
  1. **Embed once** (`cache_all_rbp_finetuned_esm2.sbatch`, Dec 1): `scripts/cache_finetuned_protein_embeddings.py` over the 111-record FASTA, writing `<root>/CORAL/protein_embedding/coral_finetuned_esm2_states.pt`. It counts the FASTA records and unique ids first and stops on a mismatch.
  2. **Score the windows** (`coral_eclip_attention_profiles.sbatch`): `--array=0-97%3`, one RBP per task, `gpu` + `job_gpu_preemptable`, `rtx4090:1`, 4 CPUs, 32G, 12 h. It takes `WINDOW_LENGTH` (101|201|401|801|1001), checks the env, the window folder, the FASTA and the cache exist, asserts exactly 98 RBP folders, picks `rbps[$SLURM_ARRAY_TASK_ID]`, and runs `predict_window_attention_profiles.py` with `--protein-embedding-cache` pointing at the `.pt`, `--batch-size 4 --rows-per-shard 512`. So the protein tower never runs: each task loads its RBP's cached states.
  3. **Metrics** (`coral_eclip_length_classification_metrics.sbatch`, `--array=0-4`, CPU): `analyze_attention_profile_classification.py` over the saved shards, `--threshold 0.5 --n-bootstrap 1000 --seed 42`, writing `eclip_l<L>_test_classification_metrics/{metrics.csv,report.md}`. No model is loaded.
  - `submit_attention_length_chain.sh` chains L1001, L801, L401, L101 with `--dependency=afterok`.
- **Actual runs:** L201 first as array `24632321` (2026-12-07 22:56 to 2026-12-08 00:02, 98 tasks, every one COMPLETED, 4 to 5 min each at 3 concurrent). Then the chain `24784141`-`24784144` on 2026-12-10 08:16 to 12:41 (L1001, L801, L401, L101), all COMPLETED, 45 s to 3 min 44 s per task. Resumable by design: atomic shards plus `complete.json`, so a resubmit is a no-op.
- **Outputs:** all five lengths have 98 RBP folders, each with `complete.json`; 28 to 37 GB per length (161 GB in all). Each folder keeps `metadata.json` recording the parquet, the weights, the cache path and the protein token ids, plus `part-*.parquet` shards. L201 metrics confirm the headline of `CORAL_failure.md`: macro-RBP AUROC 0.4821, pooled 0.4874, macro-F1 0.4118 over 1,170,024 windows.
- **Noted:** their logs show only the benign HF warning that `pooler.dense` is newly initialised in both encoders (CORAL does not use the poolers; `CORAL_failure.md` §1.2 already measured them as the only zero blocks).
- **New today:** `cache_rna_fm_coral_proteins.sbatch`, `setup_rna_fm_coral_ubelix.sbatch` and `train_rna_fm_coral.sbatch` (13:40 to 16:55), with the 2.4 GB `rna_fm_coral/` cache of 19:04. They are moving to an RNA-FM RNA tower and training, not just inference.
- **Ran:** read the three sbatch files and the chain script; `sacct` on the five arrays; `ls`/`du` of all five result folders and their `complete.json`; one task log and its stderr; `metadata.json` and `complete.json` of L201 QKI; `report.md` and `metrics.csv` of the L201 metrics.
- **Not done:** nothing submitted, nothing written in their folders (the user has ACL write access there, so this stayed read-only).

### 2026-12-10 19:58 · Question
- **Q:** "I understand where the protein embedding cache comes from. However, I want to understand exactly how, during inference, each RNA sequence is associated with its correct protein embedding." Asked for the code path, the `.pt` structure, the mapping, per-RBP or mixed batches, identifiers vs indices, how states and masks reach CORAL, and a verification on L201.
- **A:** One RBP per process, matched by name, with two guards.
  - **RBP identifier:** the `--rbp` CLI argument (`scripts/misaac/coral/predict_window_attention_profiles.py:84`), not the filename or FASTA header. But l. 269-271 require the parquet to have `seq` and `RBP` columns and l. 279-280 raise if any row's `RBP` differs from `--rbp`, so our own metadata column is the authority; a wrong `--rbp` stops the run.
  - **Cache structure** (verified by loading it): top level `schema_version`, `model`, `input`, `embedding_config`, `embeddings`. `embeddings` is a dict of 111 string keys; each entry has `last_hidden_state` `[tokens, 640]` float32, `attention_mask` `[tokens]`, `input_ids` `[tokens]`, `sequence_sha256`, `source_fasta_header`.
  - **Mapping:** by identifier, `entries[args.rbp]` (l. 202), after the same key is looked up in the FASTA dict (l. 195-197). No positional indexing anywhere. Second guard, l. 216-220: the FASTA record is re-tokenised and the run stops unless the IDs equal the cached `input_ids`.
  - **Batches:** one RBP per process (one `--parquet`, one `--rbp`; the colleague runs an array, one task per RBP). Within a batch, l. 319 `protein_state.unsqueeze(0).expand(batch_size, -1, -1)` gives every RNA row the same protein states, so a batch can never mix RBPs.
  - **Into CORAL:** `model(rna_batch, {"attention_mask": repeated_mask}, output_attentions=True, protein_hidden_states=repeated_states)` (l. 320-325). The mask is the FASTA tokenisation's own `attention_mask` (l. 260), expanded; the cached `attention_mask` is not used. `protein_batch` has no `input_ids`, so the protein tower is skipped and the states enter at `self.projection`.
  - **Verified on L201 QKI:** 21,756 rows, `RBP` column = {QKI}; FASTA `QKI` = 341 residues, 343 tokens; cache `QKI` states (343, 640), header `QKI|gene=QKI|uniprot=Q96PU8`; cached `input_ids` equal the freshly tokenised FASTA (True) and differ from PTBP1's (False); `sha256` of the FASTA sequence matches `sequence_sha256`; both masks sum to 343. The registry row agrees independently: QKI, Q96PU8, reviewed, length 341.
- **Ran:** greps of every `args.rbp` use and the parquet reading in the script; `torch.load` of the cache to print its structure; a verification script (`/tmp/.../scratchpad/verify_pairing.py`, read-only) using the script's own `read_fasta` and the ESM-2 tokenizer; registry and FASTA header cross-check.
- **Not done:** no code written in the repo, nothing submitted. The `protein_hidden_states` gap of 19:42 still stands: this path needs the colleague's `model.py`.

### 2026-12-10 19:42 · Question
- **Q:** "in the code where does it use the saved protein embeddings to do the coral inference", then "ok but where are you fetching the protein embeddings from"
- **A:** Code path, then the file.
  - Written by `scripts/misaac/protein_embedding/cache_coral_lora_states.py`, which only builds a command and calls CORAL's own `scripts/cache_finetuned_protein_embeddings.py`; that saves per protein `last_hidden_state` (unprojected, 640-dim), `input_ids` and the length into one `.pt`.
  - Read in `scripts/misaac/coral/predict_window_attention_profiles.py`: l. 198-203 load and select the RBP, l. 204-205 check the shape, l. 216-220 re-tokenise the FASTA and refuse to run unless the cached `input_ids` match, l. 319 `expand` the states across the batch, l. 320-325 call `model(rna_batch, {"attention_mask": ...}, protein_hidden_states=repeated_states)`. The protein dict has no `input_ids`, so the protein tower never runs; inside the model the cached states go straight into `self.projection` (640 to 768) and then the cross-attention.
  - The file: `--protein-embedding-cache` is required with no default. The colleague's sbatch (`coral_eclip_attention_profiles.sbatch` l. 35-36) passes `<root>/CORAL/protein_embedding/coral_finetuned_esm2_states.pt` (151 MB, written 2026-12-01 21:23 by `im26w275`) and the FASTA `<root>/protein_embedding_esm2raw/data/rbp_proteins_esm2_input.fasta` (111 records). The sidecar `.json` records: 111 proteins, `facebook/esm2_t30_150M_UR50D`, hidden 640, `unprojected: true`, `truncation: false`, max length 1250, adapter `coral-epoch-9` (their copy of the path).
  - Checked: all 98 RBPs of `<root>/sequences/L201` are in the cache's 111 proteins; 13 cache entries are unused.
- **Issue:** `protein_hidden_states` is not a CORAL feature. It exists only in the colleague's `model.py` (their l. 568-600, 659), which the merge did not bring in: the user's clone (`paths.models.coral.repo`) has no such parameter, so the merged script raises `TypeError` against it, while `docs/CORAL_INFERENCE.md` tells the user to `pip install -e` that clone. Fix = port their optional argument (about 30 lines of validation plus a two-line branch in `Coral.forward`), which is also where RNA-side caching would hook in.
- **Issue:** neither path is in `conf/paths/default.yaml`: `<root>/CORAL/` is not in our config at all (the unmerged `vhohenesche/prott5-embedding` adds `coral_dir: ${paths.root}/CORAL` for it), and the FASTA sits under `protein_embedding_esm2raw/`, which our `protein_embedding_dir` does not point at (open question of 2026-12-04 19:06).
- **Noted:** `<root>/CORAL/protein_embedding/rna_fm_coral/componentwise_splits_60_80_fold_256_esm2_states.pt` (2.4 GB) appeared at 19:04 today, so the colleague is caching states for CORAL's own benchmark splits as well.
- **Ran:** `grep`/`sed` of the two scripts and both `model.py` copies; read the colleague's sbatch and the cache sidecar JSON; `ls` of `<root>/CORAL/protein_embedding/`; compared the cache's protein list with our 98 RBP folders.
- **Not done:** no code written, nothing ported, nothing submitted.

### 2026-12-10 19:32 · Issue
- **Q:** "push it"
- **A:** The push was refused: this node has no GitHub credentials for writing. `git push origin aganshof/sequence-sets-verify` ended in `could not read Username for 'https://github.com'` (it tried `gnome-ssh-askpass` with no display). Fetching works because the repository is public and reads need no login.
  - `~/.ssh/` holds only `id_ed25519_ubelix_internal` (an internal UBELIX key, not registered with GitHub); `ssh -T git@github.com` gives `Permission denied (publickey)`; no `credential.helper` is set, globally or locally.
  - The branch was pushed before (origin has it at `a4f5082`), so the credentials exist somewhere else, not on this node in a non-interactive shell.
  - For the user to run in their own terminal, where git can prompt: `cd /storage/research/dbmr_luisierlab/temp/aganshof/rna-rbp-benchmark && git push origin aganshof/sequence-sets-verify` (username + a personal access token as the password). Or set up SSH: `ssh-keygen -t ed25519 -C "ubelix"`, add the `.pub` to GitHub, then `git remote set-url origin git@github.com:MishkaNastia/rna-rbp-benchmark.git`. Offered to do the SSH setup; not done, since adding the key needs their GitHub account.
- **Ready to push:** 6 local commits on `aganshof/sequence-sets-verify` (`40cb43c` paths, `3aa1c7c` the misaac merge and its 3 commits, `12a86b5` and this entry). Pushing this branch also brings misaac's 3 commits onto its remote; `main` stays untouched.
- **Ran:** `pytest` 352 passed, 12 deselected. `ruff check`/`ruff format --check` excluding `scripts/misaac/`, their test and `CORAL_failure.md`: clean (54 files). With them: the 15 inherited errors, unchanged. `git push` (failed, nothing sent), `ls ~/.ssh`, `git config --get-all credential.helper`, `ssh -T git@github.com`.
- **Not done:** did not create an SSH key, store a token, or change the remote URL. Why: credentials are the user's to set up, and each of those is hard to undo quietly. Did not fix the 15 ruff errors in the merged files (see 19:10).

### 2026-12-10 19:30 · Question
- **Q:** "what was merged"
- **A:** Listed the 16 files of `3aa1c7c` (+2,258 lines, nothing deleted, nothing of ours changed except the log). Three groups:
  - **RBP protein registry** (`metadata/rbp_registry/`, 4 CSVs): 360 manifest rows over 126 RBP labels; 125 resolved to reviewed human UniProt entries; 111 within the ESM-2 length limit (the cohort used for the protein embeddings); 15 unresolved with a `failure_reason`. Documented in `docs/INPUT_REGISTRY.md`.
  - **Scripts** (`scripts/misaac/`): `protein_embedding/prepare_rbp_proteins.py` (manifest label to UniProt, standard library only), `filter_esm2_inputs.py` (length preflight, records every exclusion), `cache_coral_lora_states.py` (thin wrapper around CORAL's own cache script: LoRA-merged ESM-2 token states, not mean-pooled vectors), `self_check_registry.py` (offline check of the committed CSVs), and `coral/predict_window_attention_profiles.py` (scores one RBP's windows, saves final-layer cross-attention profiles both ways; this is the script behind our eCLIP scores) plus `coral/analyze_attention_site_localization.py` (maps BPE tokens back to nucleotides, scores the crosslink nucleotide by attention density, AUROC/AUPRC).
  - **Docs and tests:** `docs/CORAL_INFERENCE.md` (components, setup, inputs, commands), a README section pointing to it, and `tests/test_misaac_protein_registry.py` (4 tests: registry consistency, manifest parser, ESM-2 preflight, wrapper command).
  - Nothing in `src/`, `conf/`, `scripts/run.py` or `scripts/slurm/` was touched: their work sits beside the shared pipeline on purpose, and no data, weights or results were committed.
- **Ran:** `git diff --stat HEAD^1 HEAD`, row and column counts of the 4 CSVs, docstrings of the 6 scripts, headings of both new docs, `git diff` of the README section, test names.

### 2026-12-10 19:24 · Question
- **Q:** "in missac can you look for the proteins were embeed"
- **A:** misaac embedded the same **111 RBP labels** in two ways. vhohenesche's ProtT5 run uses the same 111. Those 111 labels are **109 distinct proteins**: `TARDBP`/`TDP43` (Q13148) and `U2AF2`/`U2AF65` (P26368) are each one protein under its eCLIP label and its iCLIP label.
  - ESM-2 raw (`facebook/esm2_t33_650M_UR50D`, mean-pooled, 111 x 1280, 2026-11-28): `<root>/protein_embedding_esm2raw/esm2_t33_650M/{embeddings.npz,embedding_metadata.csv,run.json}`. An identical copy is in `temp/misaac/results/protein_embedding/`.
  - CORAL LoRA-adapted ESM-2 (`esm2_t30_150M` + `coral-epoch-9` adapter, unprojected token states, 640-d, no truncation, 2026-12-01): `<root>/CORAL/protein_embedding/coral_finetuned_esm2_states.pt` + `.pt.json` (lists the 111 ids).
  - Not benchmark RBPs: `<root>/CORAL/protein_embedding/rna_fm_coral/componentwise_splits_60_80_fold_256_esm2_states.pt` (2.4 GB, 2026-12-10 19:04) holds 2,380 proteins from CORAL's own training data (PDB chain ids such as `1FFK_A`, UniProt ids). It is the input for misaac's RNA-FM CORAL training (`rnafm-coral-cache`/`-train` jobs in `temp/misaac/logs/`).
  - Selection (`docs/INPUT_REGISTRY.md`, `metadata/rbp_registry/`): 126 manifest labels → 125 resolved to UniProt → 111 kept. The 15 not embedded: `TBRG4` (FASTKD4 not resolved in UniProt), and 14 longer than ESM-2's 1,022-residue limit: CPSF160 (iCLIP), DHX30, DROSHA, FAM120A, GEMIN5, PRPF8, PUM2, RBM27, SF3B1, SLTM, SUGP2, TNRC6A, UPF1, XPO5. These were dropped, not truncated. `clip_processed/` holds none of the 15.
  - By protocol: 91 eCLIP only, 13 iCLIP only, 7 both. Seven labels are aliases of the gene symbol: AARS→AARS1, CGI99→NUDT21, HUR→ELAVL1, SMB→SNRPB, TDP43→TARDBP, TROVE2→RO60, U2AF65→U2AF2.
  - Against our sequence sets: every L (101 to 1001) has 98 RBPs, and all 98 are embedded. The other 13 embedded labels are the iCLIP-only RBPs (CELF2, CELF4, CGI99, EIF4E, FUS, HNRNPL, HUR, MATR3, SMB, STAU1, TDP43, TIAL1, U2AF65), because our sets are eCLIP only.
- **Ran (read-only):** read `run.json`, `embedding_metadata.csv`, `embeddings.npz` (shape (111, 1280)) and both `.pt.json` sidecars. The `.pt` files were not loaded. Compared label sets: ESM-2 raw = CORAL = ProtT5. `diff` of the registry CSVs in the repo against the storage copies: identical apart from line endings. Compared with the RBP folders under `<root>/sequences/L*/` and `clip_processed/`.
- **Issue:** the conda env `rna-rbp-benchmark` still does not exist (`conda activate` failed), so the checks used the base Anaconda `python3` (see the SLURM environment open question).
- **Not done:** no files changed apart from this log.

### 2026-12-10 19:24 · Question
- **Q:** "did you pull and merge from missac"
- **A:** Yes, verified again now. `git merge-base --is-ancestor origin/misaac/reproducible-inputs HEAD` succeeds, so all three of their commits (`c2661e4`, `11c7780`, `a43e4e8`) are in this branch through merge commit `3aa1c7c`, and their files are on disk (`scripts/misaac/coral/`, `scripts/misaac/protein_embedding/`, `docs/CORAL_INFERENCE.md`, `docs/INPUT_REGISTRY.md`, `metadata/rbp_registry/`). A fresh `git fetch` of their branch shows 0 new commits: their tip is still `a43e4e8` (2026-12-10 18:50). "Pull" was done as fetch + merge, two steps instead of `git pull`, so the merge could be inspected before it was recorded.
- **Still local:** the branch is 5 commits ahead of `origin/aganshof/sequence-sets-verify`; nothing pushed, and `main` is untouched.
- **Ran:** `git merge-base --is-ancestor`, `git log --graph`, `ls` of the merged paths, `git fetch origin misaac/reproducible-inputs`.

### 2026-12-10 19:10 · Change
- **Q:** "can you git pull and merge"
- **A:** Nothing to pull: `aganshof/sequence-sets-verify` is level with its remote and 0 behind `main`. Asked what to merge; the user chose misaac only, and to commit the pending work first. Two commits, both local:
  - `40cb43c` "Group the storage paths by section and add the model paths": `conf/paths/default.yaml`, `tests/test_config.py`, `CLAUDE.md`, `docs/HANDOFF.md`.
  - `3aa1c7c` merge of `origin/misaac/reproducible-inputs` (3 commits, 16 files, +2,258 lines): `metadata/rbp_registry/`, `docs/INPUT_REGISTRY.md`, `docs/CORAL_INFERENCE.md`, `scripts/misaac/protein_embedding/`, `scripts/misaac/coral/` (including `predict_window_attention_profiles.py`, the script behind the eCLIP scores), `tests/test_misaac_protein_registry.py`.
  - The branch is now 5 commits ahead of its remote. Not pushed.
- **Conflict:** `docs/HANDOFF.md`, because both branches append entries at the top of the log. Resolved by keeping all 72 entries (68 ours, 4 theirs from 2026-12-03 11:54 to 12:24) in newest-first order, each entry's text unchanged. Checked with a script: no marker left, every heading and body of both sides present and byte-identical, the merged region ordered. The one out-of-order pair (2026-12-01 11:47 before 11:49) predates the merge.
- **Choices:**
  - Did not fix the 15 `ruff check` errors the merge brings in (all in misaac's files; see Issue below). Why: a merge commit should carry their code as written; mixing in a reformat would hide what the merge changed and muddle authorship. Alternative: `ruff check --fix` on those files in a follow-up commit (9 of the 15 are auto-fixable).
  - Committed only the four files of my own work, leaving the pre-existing deletions of `src/evaluation/__init__.py` and `src/visualization/__init__.py` and the comment edit in `scripts/slurm/verify_sequences.sbatch` uncommitted. Why: they are not from this session (see 2026-12-07 entry), and removing packages from the repo is the user's call. They did not block the merge.
  - Merged with `--no-commit --no-ff` first, to inspect and resolve before anything was recorded.
- **Ran:** `git fetch --all --prune` (worked: credentials now in place, unlike 2026-12-02); `git merge-tree` dry runs on both colleague branches; before the first commit `ruff check .` clean, `pytest` 348 passed; after the merge `pytest` 352 passed, 12 deselected (their 4 tests included).
- **Issue:** `ruff check .` now reports 15 errors, all in the merged files: 6 `I001` (import order), 6 `EXE001` (shebang without an executable bit), 2 `RUF046` (redundant `int()`), 1 `RUF100` (unused `noqa`), 1 `S310` (`urlopen` without a scheme check, `prepare_rbp_proteins.py`). So `ruff check . && ruff format --check . && pytest` no longer passes on this branch, which CLAUDE.md requires before a commit.
- **Issue:** `ruff format --check .` also flags `CORAL_failure.md` (ruff formats Python blocks inside markdown). The file is untracked and the user kept it so; its code blocks are a record of commands that were run, so reformatting them would misreport what ran.
- **Not done:** no push (CLAUDE.md: never push without asking). `vhohenesche/prott5-embedding` (8 commits: ProtT5 embeddings, `src/embedding/`, `pixi.lock`) not merged, as asked. Its `conf/paths/default.yaml` edits will conflict with the restructured file when it is merged: it renames `protein_embedding_dir` to `${paths.root}/protein_embedding_esm2raw` and adds `coral_dir` and `protein_prott5_dir` (this also answers the open question about the missing `protein_embedding/` folder).

### 2026-12-10 18:56 · Question
- **Q:** "is there a way to only run the DNABERT part first and save the embeddings then do preprocessing on those embeddings then continue into the pipeline"
- **A:** Yes. CORAL's RNA tower never sees the protein, so it can run alone (`Models/Coral/src/coral/model.py`, `Coral.forward` l. 553-582): `rna_encoder` gives per-token states, the protein tower gives its own, and only then do `cross_encoder` (2 cross-attention layers), `pooler` (masked mean, LayerNorm per modality, concat, dense, tanh) and `cls.seq_relationship` (2 logits) combine them. Stage 1 = load CORAL, keep `bert.rna_encoder`, save token states + attention mask per window. Stage 2 = load those with the cached protein states, run cross-encoder, pooler and head. The colleague already does this on the protein side (`coral_finetuned_esm2_states.pt`; `CORAL_failure.md` §1.2 measured cached vs fresh at max |Δlogit| 1.9e-6).
- **Three catches given:**
  1. Stage 1 must use CORAL's fine-tuned DNABERT, not the stock `DNABERT-2-117M`: 102 of the adapter's 598 tensors are LoRA weights inside `rna_encoder` (`word_embeddings`, `Wqkv`, `gated_layers`, `wo`, ...).
  2. Save per-token states and the mask, not one pooled vector: the cross-attention needs every token.
  3. Storage (measured with CORAL's tokenizer on 1,800 real windows per length, 768 dims, float32, all 1.17 M test windows): L101 22 tokens/window = 80 GB; L201 42 = 149 GB; L401 80 = 287 GB; L801 156 = 562 GB; L1001 195 = 701 GB. float16 halves these. `/storage` has 21 TB free, scratch 15 TB, so one or two lengths fit, not all five.
- **Also said:** worth it to reuse one DNABERT pass across several downstream experiments; not worth 150 GB for a single scoring run. Preprocessing the embeddings (normalising, reducing, pooling) changes what the cross-attention layers were trained on, so scores stop being comparable with the colleague's: measure against the unmodified path first.
- **Ran:** read `model.py` (`Coral`, `CoralPretraining`, `BertPooler`, `CrossModalityEncoder`), `adapter_config.json` and the adapter's tensor names (`safe_open`), `CORAL_failure.md` §4.3; tokenised 1,800 windows per length with the clone's tokenizer; `df -h`.
- **Not done:** no code written, nothing submitted. Why: waiting for the user to pick a length.
- **Issue:** the first attempt at this entry was cut off by a safety classifier mid-tool-call, so it was written on the next turn (19:0x) instead of at 18:56.

### 2026-12-10 18:50 · Change
- **Q:** "I want it to be separated more like this:" a `conf/paths/default.yaml` with `# Root directory`, then `# ====` blocks `DATA` (`clip_dir`, `sequences_dir`, `protein_data_dir`) and `EMBEDDINGS` (the paste ended there).
- **A:** Rewrote `conf/paths/default.yaml` in that style: Root directory, then DATA, EMBEDDINGS, MODELS, OUTPUTS, HYDRA, each under a 30-character `# ====` header. Only the grouping and comments changed: all 12 storage paths resolve exactly as before, and the key names are unchanged.
- **Changes:** `conf/paths/default.yaml` (changed). Sections:
  - DATA: `clip_dir`, `sequences_dir`, `rbp_sequences_dir`, `sequence_report_dir`, `protein_data_dir`.
  - EMBEDDINGS: `protein_embedding_dir`, `hf_cache_dir`.
  - MODELS: `models.coral.{repo,checkpoint}`.
  - OUTPUTS: `prediction_dir`, `results_dir`, `checkpoint_dir`.
  - HYDRA: `output_dir`.
- **Choices:**
  - The sections after EMBEDDINGS (MODELS, OUTPUTS, HYDRA) were not in the paste. They follow its style.
  - `rbp_sequences_dir` and `sequence_report_dir` go in DATA right after `sequences_dir`, because they are its subfolders. Alternative: an OUTPUTS entry.
  - Inline comments dropped to match the paste. These were the folder-layout notes, e.g. `<RBP>/<split>.parquet`, the read-only/output split, the CORAL commit and Zenodo note, and the `RNA_BENCHMARK_ROOT` hint. The layouts are still described in `docs/DATA.md` and in the 18:36/18:44 entries. Can be restored on request.
- **Ran:**
  - Resolved the old and the new `paths` with the same `data` settings: same 12 keys, same values.
  - `pixi run pytest`: 348 passed, 12 deselected. `ruff check .`: clean.
- **Not done:** `CLAUDE.md` unchanged. It still describes the paths as inputs and outputs, which is still true of the keys. Not committed.

### 2026-12-10 18:44 · Change
- **Q:** "I want instead in paths to have something like this for models: `models: coral: repo: Models/Coral, checkpoint: checkpoints/coral/model.pt`"
- **A:** `conf/paths/default.yaml` now has a `models:` block instead of `model_dir`. Code reads `cfg.paths.models.coral.repo` (`<root>/Models/Coral`) and `cfg.paths.models.coral.checkpoint` (`<root>/Models/Coral/checkpoints/coral-epoch-9`). Both folders exist.
- **Changes:**
  - `conf/paths/default.yaml` (changed): `model_dir` removed; `models.coral.repo` and `models.coral.checkpoint` added in their own "Models" section after the inputs. Why: the user's layout.
  - `tests/test_config.py` (changed): the default-path test asserts the two CORAL paths instead of `model_dir`. `test_root_from_env` now walks nested groups through a new helper `storage_paths` and asserts `models.coral.checkpoint` is among them. Why: it looped over the top-level keys of `cfg.paths` and called `Path()` on each value, which fails on the nested `models` block.
  - `CLAUDE.md` (changed): the input list names `models.<model>.{repo,checkpoint}` instead of `model_dir`.
- **Choices:**
  - Values written as `${paths.root}/Models/Coral`, not the relative `Models/Coral` of the example. Why: every other storage path resolves to an absolute path under `paths.root` (`RNA_BENCHMARK_ROOT`), and `test_root_from_env` checks this. Code can use the value directly, without joining it to the root.
  - Checkpoint set to the real weights, `Models/Coral/checkpoints/coral-epoch-9`, not `checkpoints/coral/model.pt`. Why: that file does not exist (`<root>/checkpoints/` does not exist at all), and CORAL's pretrained weights are a LoRA adapter folder (`adapter_model.safetensors` + `adapter_config.json`, loaded with `PeftModel.from_pretrained`), not a single `model.pt`. The checkpoint is written relative to `${paths.models.coral.repo}`, so moving the clone means editing one line.
  - Lowercase key `coral`, as in the example.
- **Ran:** `pixi run pytest`: 348 passed, 12 deselected (same deselection as before: real-data tests). `ruff check .` and `ruff format --check tests/test_config.py`: clean. Resolved `paths.models.coral.*` from the `prepare` and `verify` configs: both folders exist.
- **Not done:** no `conf/models/` folder or model settings file (undone at 18:40). Not committed. The IDE (Pylance) warns that `omegaconf` cannot be resolved in `tests/test_config.py`, because it is not using the pixi interpreter (`src/config.py` imports the same package); the tests run fine with pixi.

### 2026-12-10 18:40 · Change
- **Q:** "I want to have a separate folder for Models in config and save a yaml file called CORAL.yaml"; then, during the turn: "ah no actually no i dont like that". Asked which part; the user chose "Undo all of it".
- **A:** Built the model config, then removed all of it. The repo is back to the state of 18:36: only `paths.model_dir` (with its first comment), its assertion in `tests/test_config.py` and `model_dir` in the CLAUDE.md input list remain.
- **Changes:** none left (net). Made and then undone:
  - `conf/models/CORAL.yaml` (new, then deleted with `conf/models/`). It held `# @package model` (read as `cfg.model`), `name`, `repo_dir`/`checkpoint`/`rna_encoder` derived from `${paths.model_dir}/Coral`, `protein_encoder: facebook/esm2_t30_150M_UR50D`, and `inference:` `batch_size 4`, `max_rna_length 6000`, `max_protein_length 1250` (tokens), `precision float32`, `seed 42`. These were the defaults of the clone's `scripts/predict.py` and `src/coral/paths.py`.
  - `tests/test_config.py`: `test_coral_model_config_composes` added, then removed.
  - `CLAUDE.md`: a rule for `conf/models/<MODEL>.yaml` added, then removed.
  - `conf/paths/default.yaml`: `model_dir` comment changed to point at `conf/models/`, then restored.
- **Choices (dropped with the undo):** folder `conf/models/` (lowercase, to match `src/models/` and the `conf/<group>/` + `src/<group>/` rule), not `conf/Models/` as written; `# @package model`; locations derived from `paths.model_dir`, not new keys in `conf/paths/default.yaml`. Which of these the user disliked is not known, because they chose "Undo all" over the narrower options.
- **Ran:** before the undo, `pytest tests/test_config.py` 8 passed, ruff clean, and `+models=CORAL` resolved to existing folders. After the undo, `pytest tests/test_config.py` 7 passed, ruff clean.
- **Noted while reading:** the checkpoint's `config.json` names the protein encoder `fredzzp/esm2_t30_150M_UR50D` (training), while `predict.py` and the colleague's eCLIP run use `facebook/esm2_t30_150M_UR50D`. Not checked whether these are the same weights.
- **Not done:** no new model config. Waiting for the user to say how they want it.

### 2026-12-10 18:36 · Change
- **Q:** "the coral model is found in /storage/research/dbmr_luisierlab/projects/rna_benchmark/Models/Coral"
- **A:** Registered the folder as the repo's model location: `paths.model_dir` = `${paths.root}/Models`, so CORAL is `${paths.model_dir}/Coral`. What is there:
  - Upstream clone `github.com/MarioCatalano99/Coral`, commit 2ad656c, untracked `jobs/` (2 sbatch files) and `predictions.csv`.
  - Weights `checkpoints/coral-epoch-9/adapter_model.safetensors` (LoRA adapter, 202 MB), sha256 `95ca515b…082db`. Byte-identical to the colleague's copy (`temp/misaac/code/CS-433-RNA-LM/coral`) and to the Zenodo v3 hash in `CORAL_failure.md` §1.2, so scores from this clone are comparable with the eCLIP scores already made.
  - `DNABERT-2-117M/` (RNA encoder, 447 MB), `data/datasets/` (CORAL's own splits), `data/rbd/`. Env `~/.conda/envs/coral` exists.
  - Code: `scripts/predict.py` (pairs CSV) and `predict_all_vs_all.py`. Still no protein cache or window scripts (see 18:15).
  - Job 24830028 (sample pairs) COMPLETED; its 3-row `predictions.csv` looks sane (1VBX positive at 0.965). Job 24830362 (fold 1596 val, gpu) still PENDING `QOSGrpGRES`.
- **Changes:**
  - `conf/paths/default.yaml` (changed): added `model_dir` under inputs. Why: CLAUDE.md puts every storage path in this file; nothing in the repo knew where the models are.
  - `tests/test_config.py` (changed): asserts the default `model_dir`. Why: same check as the other paths.
  - `CLAUDE.md` (changed): `model_dir` added to the list of input paths. Why: keep the list current.
- **Choices:** one generic `model_dir` (the `Models/` folder), not a `coral_dir` key. Why: more models will go into `Models/`, and a later `conf/model/coral.yaml` can point at `${paths.model_dir}/Coral`. Placed with the inputs (read only), as the clone is upstream code, not output of this repo.
- **Ran:** `pixi run pytest tests/test_config.py`: 7 passed. `ruff check`/`ruff format --check` on the test: clean. `load_config("prepare").paths.model_dir` resolves to `<root>/Models` and `Coral/` exists. `sha256sum` of both checkpoints; `sacct`/`squeue` for the two jobs.
- **Not done:** CORAL inference was not ported into this repo or the clone, and nothing was submitted or changed in `Models/Coral`. Why: the next step (score the eCLIP windows from this clone, with a protein cache and a window script, or use `predict.py` on a pairs CSV) is still the user's choice; added to Open questions. Not committed.

### 2026-12-10 18:15 · Question
- **Q:** "can you identify how to run jobs on CORAL like run inference exactly"
- **A:** There are two copies of CORAL.
  - **Colleague's working copy:** `temp/misaac/code/CS-433-RNA-LM/coral` (user `im26w275`). It is not a git repo. It has local changes to `src/coral/{model,inference,data}.py` and 7 extra scripts, and it is the copy that scored our eCLIP windows. Steps, run from the workspace root `temp/misaac/code/CS-433-RNA-LM`, because the jobs find `coral/` and `.conda/envs/coral` through `SLURM_SUBMIT_DIR`:
    1. `sbatch coral/jobs/cache_all_rbp_finetuned_esm2.sbatch`: LoRA-merged ESM-2 token states for 111 RBPs, written to `<root>/CORAL/protein_embedding/coral_finetuned_esm2_states.pt` (already exists).
    2. `sbatch --export=ALL,WINDOW_LENGTH=201 coral/jobs/coral_eclip_attention_profiles.sbatch`: array 0-97%3, one RBP per task, rtx4090, `scripts/predict_window_attention_profiles.py --batch-size 4 --rows-per-shard 512` on `<root>/sequences/L<L>/<RBP>/test.parquet`, output in `<root>/CORAL/results/eclip_l<L>_test_attention_profiles/<RBP>/part-*.parquet` + `complete.json`. `coral/jobs/submit_attention_length_chain.sh` chains L1001, L801, L401 and L101 with `afterok`.
    3. `sbatch coral/jobs/coral_eclip_classification_metrics.sbatch` (CPU, L201) or `sbatch --array=0-4 coral/jobs/coral_eclip_length_classification_metrics.sbatch` (all five lengths).
    - Their `scripts/submit_to_ubelix.sh` only syncs from a laptop and then calls `sbatch`; on UBELIX call `sbatch` directly.
  - **Catches when rerunning the colleague's jobs as they are:**
    - The output and log paths are hard-coded to the colleague's folders. All 98 RBPs already have `complete.json` at all five lengths, so a rerun only prints "already complete; skipping".
    - The user has write access to the colleague's files through ACLs, so a mistake could overwrite their results.
    - The jobs need exactly 98 RBP folders and the `test` split.
    - The attention profiles take 30 GB for L201 alone.
  - **The user's own clone:** `<root>/Models/Coral` (upstream GitHub, commit 2ad656c, env `~/.conda/envs/coral`). It only has `predict.py` for a pairs CSV (`RNA_id,Protein_id,RNA_seqs,Prot_seqs`), without a protein cache or the window scripts. Copying the scripts alone would not work, because the colleague's `model.py` also differs.
  - **The user's GPU job 24830362 is pending with `QOSGrpGRES`:** the GPUs of the shared `job_gratis` pool are all in use. Gave the faster route (`--qos=job_gpu_preemptable --partition=gpu-invest`, where the colleague's jobs ran) and its risk: `predict.py` writes only at the end and does not resume after preemption.
- **Ran:**
  - Read `CORAL_failure.md` §2, the colleague's `jobs/*.sbatch`, `scripts/submit_to_ubelix.sh`, the argparse of `predict_window_attention_profiles.py`, the README inference sections, and the user's two sbatch files in `Models/Coral/jobs/`.
  - Access checks (`test -r/-w/-x`): all colleague paths are readable and writable.
  - `diff` of the two copies: 7 scripts and 5 modules only in the colleague's; `model.py`, `inference.py` and `data.py` differ.
  - `sacct`: user jobs 24830028 (sample pairs, epyc2, COMPLETED, 2 min 56 s) and 24830362 (fold 1596 val, gpu, PENDING `QOSGrpGRES`). Colleague's L101 array 24784144 ran on `gpu-invest` with `job_gpu_preemptable`, 28 s to 2 min 48 s per RBP, 11:50 to 12:41 overall.
  - `sacctmgr show qos`: `job_gratis` group limits rtx4090=16, gpu=23; `job_gpu_preemptable` per-user rtx4090=4, gpu=31.
  - `scontrol show partition`: `gpu` does not allow `job_gpu_preemptable`; `gpu-invest` does.
- **Not done:** nothing submitted, cancelled or changed outside this log. Why: CLAUDE.md, submit only when asked. Did not port CORAL into this repo or the user's clone; offered it as a next step.

### 2026-12-10 17:27 · Question
- **Q:** "where did you find the eCLIP parquet files to run"
- **A:** The user gave the location: at 2026-12-01 10:53 they asked to explore `/storage/research/dbmr_luisierlab/projects/rna_benchmark/clip_processed/eCLIP_HepG2`, and at 11:47 they gave `/storage/research/dbmr_luisierlab/projects/rna_benchmark` as the data root. That root became `paths.root` (`RNA_BENCHMARK_ROOT`) and the inputs became `paths.clip_dir: ${paths.root}/clip_processed` in `conf/paths/default.yaml`. `src/data/discover.py` lists `<clip_dir>/<data.protocol>_<cell_line>/<RBP>/rep<N>_<split>.parquet` and keeps only the datasets, replicates and split set in `conf/data/default.yaml` (eCLIP; HepG2 and K562; rep 1; split test). The files were not made in this repo. A lab member produced them with rbpkit 0.1.0 on 2026-11-28 (folders owned by `im26w275`; code in `temp/misaac/code/rbpkit`, results recorded as `temp/misaac/results/rbpkit_hg38_eclip_usable_rigorous_no_gc/`). They used ENCODE crosslink-count GFFs from `group/genomics/CLIP_for_raphaelle/hg38/`, GRCh38.p14 and GENCODE v44 (see `docs/DATA.md`, "Provenance").
- **Ran:** read `conf/paths/default.yaml`, `conf/data/default.yaml`, `docs/DATA.md`, the 2026-12-01 log entries and the top of `src/data/discover.py`; `ls -la` of `<root>/clip_processed/` (`eCLIP_HepG2`, `eCLIP_K562` and `iCLIP`, owned by `im26w275`, dated 28 to 29 Nov).

### 2026-12-10 00:21 · Question
- **Q:** "can you look in the test.oparqrt saved as I see only 1 labels can you make sure that is not true"
- **A:** Not true: every saved file has both labels, exactly half each. The rows are ordered, so the top of a file shows only 1s.
  - All 490 RBP files (98 RBPs x L101, L201, L401, L801, L1001): labels only 0 or 1, positives = negatives in every length (585,012 each at L101/201/401, 585,011 at L801, 585,010 at L1001). No file lacks negatives or positives, and `label` = `is_crosslinked` on every row.
  - Why the order: rbpkit stores each gene twice in a split file, one row with its crosslinked sites (all True) and one with its matched control sites (all False), all positive rows first. HepG2 QKI rep1 test: 896 all-True rows (0-895), then 896 all-False rows (896-1791) for the same 896 genes, plus 532 rows without sites. The pipeline keeps the source order, so the 10,630 HepG2 rows of `L201/QKI/test.parquet` have the source's label sequence exactly: 5,315 ones, then 5,315 zeros.
  - An RBP file with several source files (one row group each) repeats the pattern per file: positives, negatives, positives, negatives. For example, the negatives of AGGF1 start at row 3,334 and those of QKI at 5,315.
  - Consequence: shuffle when training or taking a sample (`df.sample(...)`, a shuffling data loader); `df.head()` shows only positives.
- **Ran:** label counts of all 490 files (pyarrow, `label` and `is_crosslinked` only); the exploded `is_crosslinked` of the source `eCLIP_HepG2/QKI/rep1_test.parquet` compared with the output's label order.
- **Dropped:** a first source comparison that counted the 532 rows without sites as positives (an empty list exploded to NaN, and NaN cast to bool is True); redone without them.
- **Not done:** no change to the row order: the source order keeps the files easy to compare with rbpkit (the `rebuild` check). Shuffling belongs in the training loader. Offered to change it if wanted.
- **Changes:** `docs/HANDOFF.md` (changed): this entry.

### 2026-12-10 00:17 · Question
- **Q:** "where is the code that reads the label after explosion"
- **A:** Explained the path of the label through the pipeline:
  - Step 5 label: `src/data/labels.py:8` `add_binary_label(sites)`, called at `src/data/pipeline.py:142` on `exploded.sites`, right after Step 4 `explode_windows` (`pipeline.py:137`). It reads the boolean column `is_crosslinked`, refuses a non-boolean or missing value, and adds `label` = `is_crosslinked` as int64 (True → 1, False → 0), keeping `is_crosslinked`.
  - Where `is_crosslinked` comes from: it is one of the per-site list columns of the rbpkit gene table (`SITE_LIST_COLS`, `src/data/sites.py:16-25`). These are exploded together with `seq` and `clip_index` (`WINDOW_LIST_COLS`, `src/data/windows.py:24`), so each site row keeps its own value.
  - Check of the step: `check_labels` (`src/data/checks.py:267`): label is int64, only 0/1, 1 exactly where `is_crosslinked`, `is_crosslinked` kept. The counts go to `summary.csv` (`pipeline.py:159-160`).
  - Independent re-check: `src/verify/values.py` rule "label = 1 if is_crosslinked else 0".
- **Changes:** `docs/HANDOFF.md` (changed): this entry.

### 2026-12-10 00:07 · Job
- **Q:** (no new question) Result of the four prepare jobs of 00:04.
- **A:** All four COMPLETED, exit 0, 7 min 26 s each, MaxRSS 1.2 to 1.35 GB (logged peak 1.9 to 2.1 GB per file). In every log: 20/20 validation PASS, no FAIL/Error/Traceback, a `done=` line. Each set has 98 RBP folders, no staging folder left, and a full report (`summary.csv`, `excluded.parquet`, `sources.csv`, `prepare_sequences.log`, `config.yaml`) in `<root>/sequences/reports/L<L>/test/`.

  | job | L | sites | positives | removed (gene shorter than L) | size |
  |---|---|---|---|---|---|
  | 24766293 | 101 | 1,170,024 | 585,012 | 0 | 228 MB |
  | 24766294 | 401 | 1,170,024 | 585,012 | 0 | 368 MB |
  | 24766295 | 801 | 1,170,022 | 585,011 | 2 (ENSG00000244289.1: 1 positive, 1 negative) | 548 MB |
  | 24766296 | 1001 | 1,170,020 | 585,010 | 4 (ENSG00000244289.1, ENSG00000233602.1: 2 positives, 2 negatives) | 637 MB |

  - The removed sites are listed in each set's `excluded.parquet`.
  - With L201 (2026-12-04), five test sets now exist: L101, L201, L401, L801, L1001. Sizes are within 10% of the 19:24 estimates (0.24 / 0.39 / 0.57 / 0.66 GB).
  - The independent check (`verify_sequences.sbatch`) was not run on the four new sets: the user submitted prepare only.
- **Ran:** `sacct`; grep of the four logs; `ls`/`du` of the outputs; `summary.csv` and `excluded.parquet` of all five sets.
- **Changes:** `docs/HANDOFF.md` (changed): this entry.

### 2026-12-10 00:04 · Job
- **Q:** "did it finish" (the four prepare jobs the user submitted from their own terminal).
- **A:** Not yet at 00:03; all four were running with no error. The user submitted them at 2026-12-09 23:59:10 (16G, 4 h, 1 CPU; started 23:59:14 on bnode067/068):
  - 24766293 = L101, 24766294 = L401, 24766295 = L801, 24766296 = L1001;
  - all `data.split=test`, replicate 1, both cell lines.
  - After 4.5 min: 87 to 88 of 140 files, 56/56 checks on every file, at most 3.3 s and 2.1 GB per file; no FAIL, Error or Traceback line in any log.
  - Time per file barely depends on L, so each job should take about 7 min, as at L201.
  - Claude waits for the jobs to leave the queue and then checks their logs and outputs.
- **Ran:** `squeue --me`, `sacct`, the progress lines of `logs/rrb-prepare-sequences-2476629{3..6}.out`, and `outputs/slurm/.../.hydra/overrides.yaml` to map job ids to lengths. This session's shell works again.
- **Changes:** `docs/HANDOFF.md` (changed): this entry. The entries of 23:55 to 23:59 were timed while the shell was down. They are corrected to before 23:59:10, when the user submitted: their estimated 00:05 and 00:10 were too late.

### 2026-12-09 23:59 · Question
- **Q:** "where do I submit"
- **A:** In a terminal on the UBELIX login node. In VS Code (connected to UBELIX): Terminal → New Terminal opens one there. Then `cd` to the repo and paste the loop of 00:05 (`--mem=16G` or `64G`, `--time=04:00:00`). `sbatch` is a system command, so no pixi activation is needed (the job script activates pixi itself). `squeue --me` then shows four `rrb-prep` jobs.
- **Ran:** nothing (this session's shell is still broken). The time of this entry is estimated.
- **Changes:** `docs/HANDOFF.md` (changed): this entry.

### 2026-12-09 23:58 · Issue
- **Q:** "sumbit the prepare sequences: for L in 101 401 801 1001; do sbatch --time=01:30:00 --cpus-per-task=1 --mem=8G scripts/slurm/prepare_sequences.sbatch data.length=$L data.split=test; done", then "you can put more time to make sure everything finishes".
- **A:** Not submitted. This session's Bash tool fails every command (exit 1, no output): sandboxed, unsandboxed (`echo ok`), and in a fresh helper agent. No job was sent, so no job ids. The user submits from their own terminal, with `--time=04:00:00` (the sbatch's own default) instead of 1.5 h, as asked:
  ```bash
  squeue --me; ls /storage/research/dbmr_luisierlab/projects/rna_benchmark/sequences   # nothing for L101/401/801/1001 yet?
  for L in 101 401 801 1001; do
    sbatch --time=04:00:00 --cpus-per-task=1 --mem=8G scripts/slurm/prepare_sequences.sbatch data.length=$L data.split=test
  done
  ```
- **Choices:** 4 h. Why: the user asked for more time, and a user cannot raise a submitted job's limit (`scontrol update` only lowers it), so the limit has to be right at submission. 4 h is the sbatch default, about 8x the estimated 30 min for L1001.
- **Ran:** `echo ok` / `date` / `squeue` in this session (sandboxed and with the sandbox off): exit 1, no output. A helper agent (general-purpose) with the same task: its `echo ok` also failed, so it stopped before checking or submitting. The time of this entry is estimated.
- **Not done:** the duplicate check (`squeue`, existing `L101`/`L401`/`L801`/`L1001` folders) and the submission. Restarting Claude Code probably restores the shell.
- **Q (follow-up):** "maybe more memory ram put to 64 to go as dast as possible"
- **A (follow-up):** More memory does not make these jobs faster: the pipeline runs on one CPU and needs about 2 GB per file (L201 peak 2.14 GB; the real-data test at L1001 peaked at 2.6 GB in all), so RAM is never the bottleneck. Memory above need only guards against an out-of-memory kill, and a 64G request can make a job wait longer for a node (CLAUDE.md: request close to need). More CPUs would not help either. The four lengths already run in parallel as separate jobs, which is the speed-up available. Recommended 16G (about 6x the peak) with 4 h. The user decides between that and 64G; both commands were given. The shell is still broken (`echo ok`: exit 1), so nothing was submitted.
- **Changes:** `docs/HANDOFF.md` (changed): this entry.

### 2026-12-09 23:58 · Question
- **Q:** "but isnt that only after it ran?" (the verify job).
- **A:** Yes. The check runs on a finished, published set, so it can only flag a bad set; it cannot stop one from being written. What does stop a bad set is the pipeline's own checks, during the run:
  - 56 per file, and 20 on the whole set in its staging folder;
  - if any fails, nothing is published and the job fails.
  - With `--dependency=afterok`, a verify job starts only after its prepare job succeeded. If a prepare job fails, its verify job never starts: it stays pending (reason `DependencyNeverSatisfied`) unless the cluster removes it, and `scancel <id>` removes it.
  - Use: before training or evaluating on a set, look for `ALL OK` in `logs/rrb-verify-sequences-<id>.out`. On a `FAIL`, don't use the set; fix the cause and rebuild it with `preprocessing.overwrite=true`.
- **Ran:** nothing; this session's shell still fails every command (the time of this entry is estimated).
- **Changes:** `docs/HANDOFF.md` (changed): this entry.

### 2026-12-09 23:55 · Question
- **Q:** "why are you verfiying sequences" (the verify jobs in the 23:53 plan).
- **A:** Explained.
  - The user asked for it on 2026-12-04: the test "that ... makes sure all the columns exist and all the values make sense" (19:27), "yes build it", and "yes" to verifying the L201 set (21:21).
  - Adding a verify job to each of the four new lengths at 23:53 was Claude's choice, not asked for. The user can keep it or drop it.
  - Why check independently: the pipeline's own checks share its code and assumptions, so a shared mistake (strand, off-by-one, which end `pos_col` counts from) would pass them. `src/verify` redoes every row from the raw rbpkit files with separate code, compares every window with the genome FASTA (which the pipeline never reads), and checks the coordinate columns nothing else checks.
  - Result so far: L201 test 996/996 passed, no error found in the pipeline's output; it costs about 3 min and 0.9 GB per set on the free account.
  - Also gave the prepare-only loop.
- **Ran:** nothing; this session's shell still fails every command (the time of this entry is estimated).
- **Changes:** `docs/HANDOFF.md` (changed): this entry.

### 2026-12-09 23:53 · Decision
- **Q:** "can you prepare to run on both cell lines replicate 1 but only split test on lengths 101, 401, 801, 1001"
- **A:** Prepared, not submitted (CLAUDE.md: submit only when asked). Four prepare jobs (one per length), each followed by a verify job that starts only if its prepare job succeeds (`afterok`). Nothing in `conf/` needs to change, because both cell lines, replicate 1 and the test split are already the defaults in `conf/data/default.yaml`:
  ```bash
  for L in 101 401 801 1001; do
    P=$(sbatch --parsable --time=01:30:00 --cpus-per-task=1 --mem=8G scripts/slurm/prepare_sequences.sbatch data.length=$L data.split=test)
    sbatch --dependency=afterok:$P --time=01:00:00 scripts/slurm/verify_sequences.sbatch data.length=$L data.split=test
  done
  ```
- **Ran:**
  - `prepare_sequences.py data.length=<L> data.split=test --cfg job --resolve` for each L: eCLIP, cell lines [HepG2, K562], replicates [1], split test, all files, `overwrite: false`; outputs `<root>/sequences/L<L>/` and `<root>/sequences/reports/L<L>/test/`.
  - `<root>/sequences/` holds only `L201`, so none of the four sets exists and nothing is overwritten.
  - `squeue --me`: empty. `/storage`: 21 TB free.
  - L201 test `summary.csv`: 286 s for 140 files, at most 3.45 s and 2.14 GB per file; the largest test file is HepG2 SFPQ (13,226 sites).
- **Choices:**
  - `--cpus-per-task=1 --mem=8G` instead of the sbatch's 4 CPUs and 32G. Why: the pipeline is single-threaded (open question on job 24227220). Per-file peak memory comes mostly from the gene-level source data, not the windows (13 k sites x 1001 nt is 13 MB); the real-data test at L=1001 peaked at 2.6 GB in all. CLAUDE.md asks for memory close to need.
  - `--time=01:30:00` for prepare: L201 took 6 min. If time grows with L, L1001 takes about 30 min, so 1.5 h leaves room; one value keeps the loop simple.
  - `--time=01:00:00` for verify, up from the sbatch's 30 min: verify took 3 min at L201, and its `rebuild` and `genome` groups grow with L.
  - Lengths passed as overrides; `conf/data/default.yaml` not edited (it stays `length: 201`).
  - Disk: about 1.9 GB in all (L101 0.24, L401 ~0.39, L801 ~0.57, L1001 0.66 GB; 401 and 801 interpolated from the 19:24 table).
- **Found:**
  - `src/evaluation/__init__.py` and `src/visualization/__init__.py` are deleted in the working tree (`src/` changed 2026-12-09 23:48; not by this session). No file in `src/`, `scripts/` or `tests/` imports them, so the jobs are not affected. Not committed.
  - At the end of the turn, this session's shell stopped running commands (even `echo` exits 1 with no output), so this entry was written with the editor.
- **Changes:** `docs/HANDOFF.md` (changed): this entry.

### 2026-12-07 18:15 · Job
- **Q:** "did the job finish the the seqeunces generated"
- **A:** Yes, both jobs finished on 2026-12-04 and the set exists and passed every check.
  - **24529919** (prepare, rep1 test, L=201): COMPLETED, exit 0, 6 min 13 s, MaxRSS 1.6 GB.
    - 1,170,024 sites (585,012 positives) of 98 RBPs (HepG2 63, K562 77) from 140 source files; 0 sites removed for a gene shorter than 201 nt.
    - `<root>/sequences/L201/` holds 98 RBP folders, 276 MB. `<root>/sequences/reports/L201/test/` holds `summary.csv`, `excluded.parquet`, `sources.csv`, `prepare_sequences.log` and `config.yaml` (193 kB).
  - **24529943** (verify, same set; started 21:26 when 24529919 succeeded): COMPLETED, exit 0, 3 min 4 s, MaxRSS 0.9 GB. Log commit `a4f5082`. **ALL OK: 996 checks passed**, no FAIL line, no error in the `.err`.
    - rebuild 964/964 (130 s): all 1,170,024 rows rebuilt from the sources, identical in all 19 columns.
    - rbpkit 3/3.
    - genome 4/4 (27 s): every window = GRCh38.p14; strand + 593,444, − 576,580; 41 windows contain N; none outside a chromosome.
    - values 25/25 (11 s).
  - The background waiter for 24529943 was cut off when the session ended; `sacct` and the logs show the result.
- **Changes:**
  - `scripts/slurm/verify_sequences.sbatch` (changed): the sizing comment gives the measured 3 min and 0.9 GB instead of the 21:21 estimate. `--mem=16G` and `--time=00:30:00` are kept, so other lengths and splits have room.
  - `docs/HANDOFF.md` (changed): this entry. Neither change is committed.
- **Ran:** `sacct -j 24529919,24529943`; read both logs; `du` of the outputs; read `summary.csv`.
- **Also found:** `aganshof/sequence-sets-verify` now tracks `origin/aganshof/sequence-sets-verify` at `a4f5082`, so the user's push of the 21:26 commit went through.

### 2026-12-04 21:26 · Change
- **Q:** "can you commit and push"
- **A:** Committed, not pushed.
  - Commit `a4f5082` "Per-task configs, per-RBP sequence sets and independent checks", on the new branch `aganshof/sequence-sets-verify` (from `main` at `9b1d2d8`, the same as `origin/main` after `git fetch`).
  - 44 files: 15 added, 22 changed, 7 deleted. That is the whole working tree since `9b1d2d8`: per-task configs (15:06), inference removed (15:15), per-RBP layout (19:28), review fixes (12-03 21:23, 12-04 19:11), `src/verify` and the tests (20:11), the verify sbatch (21:21), and this log up to 21:21.
  - Push failed: `fatal: could not read Username for 'https://github.com'`. This node has no GitHub credentials (no credential helper, no `~/.git-credentials`, no `gh`; the only SSH key is the UBELIX-internal one), as on 2026-12-02. The user pushes from a terminal: `git push -u origin aganshof/sequence-sets-verify`.
- **Choices:**
  - A branch, not `main`. Why: `origin` is shared (branches `misaac/reproducible-inputs`, `vhohenesche/prott5-embedding`), so the change goes to `main` by a pull request or a merge the user chooses. The branch name follows the collaborators' `<initial><surname>/<topic>` pattern.
  - One commit for both milestones (layout/configs and independent checks). Why: they share files (README, `pyproject.toml`, `tests/test_config.py`, this log), and `tests/test_config.py` imports `src.verify`, so a first commit without `src/verify` would not pass the tests.
  - Author: git's automatic identity (`ag26j014@submit01.hpc.unibe.ch`), as in the three earlier commits; no `user.name`/`user.email` set.
- **Ran:** `pixi run check` before committing: ruff check and format clean; 348 passed, 12 deselected. Diff scanned for credentials: none. `git push` with prompts disabled: failed as above.
- **Job 24529919 result** (prepare, rep1 test, L=201): COMPLETED, exit 0, 6 min 13 s, MaxRSS 1.6 GB.
  - 1,170,024 sites of 98 RBPs from 140 files: `<root>/sequences/L201/<RBP>/test.parquet` and `<root>/sequences/reports/L201/test/`.
  - Every validation line PASS; peak 2.1 GB per file; no FAIL, Error or Traceback in the `.err`.
  - Its log says `commit=9b1d2d8`, but the code it ran is the `src/`, `conf/` and `scripts/` tree of `a4f5082`: after the job started at 21:19, only `scripts/slurm/verify_sequences.sbatch` and this log changed.
  - Job 24529943 (verify) was pending, its dependency met.
- **Changes:** `docs/HANDOFF.md` (changed, not committed): this entry.

### 2026-12-04 21:21 · Job
- **Q:** "yes" (to running the independent check on the set of job 24529919 when it finishes).
- **A:** Wrote `scripts/slurm/verify_sequences.sbatch` and submitted job **24529943**, which waits for job 24529919 to succeed (`afterok`) and then checks the set:
  - command: `sbatch --dependency=afterok:24529919 scripts/slurm/verify_sequences.sbatch data.length=201 data.split=test`;
  - account `gratis`, 1 CPU, 16G, 30 min;
  - log: `logs/rrb-verify-sequences-24529943.{out,err}`; Hydra folder `outputs/slurm/rrb-verify-sequences-24529943/`.
  - At submission, 24529919 was running on bnode016: 27 of 140 files after 2 min, 56/56 checks per file, peak 1.6 GB per file.
- **Changes:** `scripts/slurm/verify_sequences.sbatch` (new): CLAUDE.md layout (header, `Usage:` line, `rrb-` job name, `logs/%x-%j.*`, `set -euo pipefail`, host/job/commit/start echo, `"$@"`, `hydra.run.dir=outputs/slurm/...`, `done=` echo). It only calls `python scripts/verify_sequences.py`. Why: CLAUDE.md wants one sbatch per task, and the open question of 20:11 asked for one.
- **Choices:**
  - The pixi activation of `prepare_sequences.sbatch` instead of the template's `conda activate`. Why: the conda env does not exist (open question).
  - 1 CPU: the checks are single-threaded.
  - 16G and 30 min: an estimate for 1.17 M rows at L=201. The genome group holds all rows (about 250 MB of `seq`) plus one chromosome (up to 250 MB); `try2` (30 k rows) took 1.2 GB and 28 s. Not measured on a set this size; the sizing comment says "estimated".
  - `--dependency=afterok` instead of waiting to submit by hand: the check starts as soon as the set exists, and never runs on a failed one.
- **Ran:** `bash -n` on the new sbatch: ok. `verify_sequences.py data.length=201 data.split=test --cfg job --resolve`: `<root>/sequences/L201`, `reports/L201/test`, all three groups.
- **Not done:** no test of the sbatch file (none exists for the other sbatch files either).

### 2026-12-04 21:18 · Job
- **Q:** "ok lets run the good thing"
- **A:** Read as the real run sized at 21:08: the rep1 test split at L=201, all files, into the lab storage. Submitted job **24529919**:
  - command: `sbatch --time=01:00:00 scripts/slurm/prepare_sequences.sbatch data.length=201 data.split=test`;
  - account `gratis`, QoS `job_gratis`, partition `epyc2`, 4 CPUs, 32G;
  - output: `<root>/sequences/L201/<RBP>/test.parquet` and `<root>/sequences/reports/L201/test/`;
  - logs: `logs/rrb-prepare-sequences-24529919.{out,err}`.
- **Choices:**
  - Length 201, test split, replicate 1: the defaults of `conf/data/default.yaml`, and what the user asked about at 21:08 ("rep1 test").
  - `--time=01:00:00` instead of the sbatch's 4 h: the test split holds about 10% of the sites of train (279 training files ~1.5 h), and a short limit starts sooner. Memory kept at 32G (one training file peaked at 13.1 GB).
  - Not the full dataset (every length and split) and not replicates 1+2: not asked for.
- **Ran (before submitting):**
  - `prepare_sequences.py data.length=201 data.split=test --cfg job --resolve`: resolves to `/storage/research/dbmr_luisierlab/projects/rna_benchmark/sequences/L201` and `.../reports/L201/test`, replicates [1], `files: null` (all), `overwrite: false`.
  - `<root>/sequences/` is empty, so nothing gets overwritten.
  - `squeue --me` was empty; the peer sessions `rna-rbp-benchmark-55` and `-b6` are idle, so no duplicate job.
- **Not done:**
  - `scripts/slurm/smoke_test.sbatch` was not run, although CLAUDE.md asks for it after env or config changes: it activates the conda env `rna-rbp-benchmark`, which does not exist (open question). `prepare_sequences.sbatch` uses pixi.
  - The job runs the working tree, which is uncommitted (all changes since 9b1d2d8, tested: 348 passed), so the `commit=` its log prints is not the code that ran.

### 2026-12-04 21:16 · Question
- **Q:** "i would like to see the parquet" (the RBP files saved by the real-data test).
- **A:** Showed the L=21 set of the last real-data run (`/tmp/pytest-of-ag26j014/pytest-201/sequences_L210/L21/`):
  - Per RBP file, rows and positives (half of the rows): AUH 26,802 (HepG2 15,470, K562 11,332); HNRNPU 10,104 (K562); QKI 10,630 (HepG2).
  - The 19 columns and their types, and the first 8 rows of `QKI/test.parquet`.
  - QKI's regions (intron 10,354, three_prime_UTR 154, CDS 100, five_prime_UTR 22) and strands (+ 5,390, − 5,240).
  - One L=1001 sequence (1001 letters).
- **Changes:** CSV copies of the three L=21 files for the editor, in the session scratchpad (not the repo): `/tmp/claude-150305/s/740697451313/scratchpad/parquet_view/L21_{AUH,HNRNPU,QKI}_test.csv` (2.5 to 6.6 MB). Why: the editor cannot open Parquet without an extension. L=1001 was not exported: its 1001-letter `seq` makes the rows too wide to read. `docs/HANDOFF.md` (changed): this entry.

### 2026-12-04 21:13 · Question
- **Q:** "where can I see the output" (of the real-data test).
- **A:** Three places:
  - The saved data: `/tmp/pytest-of-ag26j014/pytest-201/sequences_L210/` (L=21) and `sequences_L10010/` (L=1001), on submit01's local `/tmp`. pytest keeps only its last 3 runs, so any 2 more pytest runs (e.g. `pixi run check`) delete them; copy them to scratch to keep them.
  - The PASS/FAIL line of every check: pytest hides the logs of passing tests. Either run `pixi run pytest -m realdata -o log_cli=true --log-cli-level=INFO`, or run `scripts/verify_sequences.py` on the saved folder, which prints and saves them.
  - The log of such a run: `outputs/verify_sequences/<date>/<time>/verify_sequences.log`.
- **Ran:** `pixi run python scripts/verify_sequences.py paths.sequences_dir=/tmp/pytest-of-ag26j014/pytest-201/sequences_L210 data.length=21 data.split=test`: ALL OK, 76 checks passed (rebuild 44, rbpkit 3, genome 4, values 25), 47,536 rows, 3,505 genes, 14 s. Log: `outputs/verify_sequences/2026-12-04/21-12-44/verify_sequences.log` (91 lines).
- **Changes:** `docs/HANDOFF.md` (changed): this entry. `outputs/verify_sequences/2026-12-04/21-12-44/` (new, untracked): Hydra folder of that run.

### 2026-12-04 21:08 · Question
- **Q:** "how much data space will it take to run on rep1 test"
- **A:** About 0.29 GB, same as the 19:24 estimate.
  - Data: 1,170,024 sites × 246.5 B ≈ 288 MB in `<root>/sequences/L201/<RBP>/test.parquet`, 140 files.
  - Report folder: under 1 MB.
  - Hydra run folder in `outputs/`: a few kB.
  - The inputs are only read.
  - Staging sits on the same file system and is moved into place, not copied, so the peak is not doubled. The exception is `overwrite=true` over an existing set.
  - `<root>/sequences/` is empty now, and `/storage` has 22 TB free.
  - At other lengths, use the 19:24 table, e.g. L1001 rep1 test 0.66 GB.
- **Ran:**
  - `find src/data conf -newermt '2026-12-04 19:24'`: only `conf/verify.yaml` and `conf/paths/default.yaml` (`genome_fasta` added and removed again at 20:11). Output format unchanged.
  - `du -sb` of `try2`: `L201` 7,451,733 B for 30,228 sites = 246.5 B per site, as at 19:24. `reports` 90,398 B for 4 files.
  - `df -h /storage`: 22 TB free.
- **Changes:** `docs/HANDOFF.md` (changed): this entry.

### 2026-12-04 21:00 · Question
- **Q:** "what is the test you implemented"
- **A:** Explained `tests/test_realdata.py` and `tests/test_verify.py`.
  - `tests/test_realdata.py` (opt-in, `pixi run pytest -m realdata`) runs the real pipeline on 5 real rbpkit files (HepG2 AUH rep1+2, HepG2 QKI rep1, K562 AUH rep2, K562 HNRNPU rep1; test split) at L=21 and L=1001, into pytest's temp folder.
  - Then 6 tests per length: the files were prepared; the pipeline's checks pass; 19 columns with types and no missing values; `rebuild`, `genome` and `values` of `src/verify` each pass.
  - `tests/test_verify.py` (45 tests, synthetic data, in plain `pytest`) shows each check fails on broken data.
- **Ran:** listed the saved output of the last real-data run (`/tmp/pytest-of-ag26j014/pytest-201/sequences_L210/`: `L21/{AUH,HNRNPU,QKI}/test.parquet` and `reports/L21/test/`). Its summary has 5 source files with 7,572 to 11,332 final sites each, half positives. Read one QKI row to show the value rules.
- **Changes:** `docs/HANDOFF.md` (changed): this entry.

### 2026-12-04 20:56 · Question
- **Q:** "did it work"
- **A:** Yes, the build works:
  - `pytest -m realdata`: 12 of 12 passed (54 s, 2.6 GB), after the L=1001 fix of 20:11.
  - `pixi run check`: lint clean; 348 passed, 12 deselected.
  - 8 of 8 deliberate breaks were caught by a failing test.
  - `verify` on `try2`: ALL OK, 76 checks.
  - Not yet run: `verify` on a whole split (no sbatch, open question).
  - Still not committed.
- **Ran:** checked that no file in `src/`, `conf/`, `scripts/`, `tests/`, `pyproject.toml` or `README.md` changed after the 20:11 entry (`find -newer`: none), so those results still hold; nothing rerun.
- **Changes:** `docs/HANDOFF.md` (changed): this entry.

### 2026-12-04 20:11 · Change
- **Q:** "yes build it" and "contunue": the opt-in real-data test and the independent checks proposed at 19:27. The user chose this session (`rna-rbp-benchmark-1e`) to finish, and the genome and regions from rbpkit's reports instead of a `paths.genome_fasta` setting (see 19:49).
- **A:** Built, not committed.
  - `scripts/verify_sequences.py` (task `verify`) checks a finished set without the pipeline code, in three groups: `rebuild` (every row redone from its source file), `genome` (every window against the reference), `values` (every value of every column, coordinates included).
  - `pytest -m realdata` runs the pipeline on the five integration files at L=21 and L=1001 into pytest's temp folder. It then runs the pipeline's checks, a column check and each `verify` group: 12 passed.
  - The real-data test found a bug in the new `values` check at L=1001; it is fixed (see Dropped).
  - Plain `pytest` stays data-free: 348 passed, 12 deselected.
- **Changes:**
  - `conf/verify.yaml` (new): task `verify`, with `verify.checks` (groups to run, default all three) and `verify.gene_id_pattern` (`ENSG\d{11}\.\d+(_PAR_Y)?`). Why: one config per task (CLAUDE.md). The `verify.regions` setting of 19:47 is gone: the regions come from the reports.
  - `conf/paths/default.yaml` (changed back): `genome_fasta` (added at 19:47) removed. Why: the user's choice. Every path stays under `paths.root`, and `test_root_from_env` is unchanged.
  - `src/verify/__init__.py` (new): package docstring with the rule that `src/verify` never imports `src.data` or `src.analysis`.
  - `src/verify/common.py`, `src/verify/rebuild.py` (cb's versions, kept). One fix in `rebuild.py`: an implicit string concatenation flagged by ruff (ISC004), now in parentheses.
  - `src/verify/genome.py` (new): `genome_check.py` as `check_genome(files, fasta)`, with `Genome`, which reads one whole chromosome through the `.fai`.
    - Uses `CheckList("genome")`, as cb's `common.py` requires.
    - A chromosome missing from the genome, a window outside its chromosome, or a `clip_index` or `seq` of the wrong size is a failed check, not a crash.
    - The FASTA is opened once per chromosome, without a context-manager class (ruff PYI034; nothing stays open between reads).
  - `src/verify/rbpkit.py` (new): `read_references(sources)` reads each source file's `rep<N>_report.json` into `Reference(fasta, regions, chromosomes)`. Chromosome sizes come from `<fasta>.fai`, read once per FASTA.
  - `src/verify/values.py` (new): `check_values` checks every value of every column (rules in the module docstring). Each rule gives one check over all rows, with the count of rows that break it and 3 examples.
    - Three rules use the row's own source report: chromosome in its genome, 0 <= start_col < chromosome length, region in its `active_regions`.
    - Per gene across the set: one chromosome, strand and gene start (`start - pos` on +, `start + pos` on −). This holds for all 23.4 M source sites (19:47).
    - `site_id` uniqueness compares 64-bit hashes, 8 bytes per row instead of 64-character strings; the check's detail gives the collision bound rows²/2^65.
  - `src/verify/run.py` (new): `verify_sequences(cfg)`.
    - Refuses unknown groups and a missing or unfinished set.
    - Runs the `rbpkit` checks first: every source has a report, the set has one genome, the FASTA exists.
    - Runs the groups asked for, logs `PASS`/`FAIL` per check, and ends with `ALL OK: n checks passed` or raises `VerificationError`, which lists the failed checks.
  - `scripts/verify_sequences.py` (new): `@hydra.main(config_name="verify")` around `verify_sequences(cfg)`.
  - `tests/test_verify.py` (new, 45 tests, synthetic data). Setup: a FASTA with `.fai` written 7 bases per line (so windows cross line breaks), one report JSON per source file, and the L=7 train set of `tests/helpers.py`. Tests:
    - a correct set passes every group; only the groups asked for run; shifted coordinates are found by every group;
    - one broken value per rule (21 cases); genes on the − strand pass, and a moved site on them fails;
    - a file without the 19 columns; a source without a report;
    - `rebuild` names the column that differs, finds a wrong summary count, and finds an RBP file outside the set;
    - `genome` on both strands at line widths 4, 6 and 60, and 6 broken rows without a crash;
    - an unfinished set, a missing set and unknown groups are refused;
    - `src/verify` imports no pipeline code (AST);
    - the CLI exits 0 with "ALL OK", and non-zero naming the failed check;
    - sequences of L=1001.
  - `tests/test_realdata.py` (new, marker `realdata`, 12 tests).
    - A module fixture per length (21, 1001) runs `prepare_sequences` with `preprocessing.files=${preprocessing.integration_files}`, `data.split=test`, `data.replicates=[1,2]` and `paths.sequences_dir=<pytest temp>`. It is skipped if `paths.clip_dir` is missing.
    - Tests: the five files are prepared; the pipeline's checks pass (`result.checks`, and `check_sequence_set` once more); every RBP file has the 19 columns in order, with their types, no missing value and rows > 0; each `verify` group passes.
  - `tests/test_config.py` (changed): `test_verify_holds_only_its_settings` (`paths`, `data`, `verify`; default checks = all groups).
  - `pyproject.toml` (changed): marker `realdata`, and `addopts = "-m 'not realdata'"`. Why: `pixi run check` stays data-free (CLAUDE.md). With `pytest -m realdata` the last `-m` wins.
  - `README.md` (changed): `verify` added to the layout and the task table; new sections "Independent checks of a sequence set" and "Real-data test"; usage lines.
  - `docs/HANDOFF.md` (changed): this entry and the open questions.
    - The 19:27 question is answered: the scripts are now in the repo, and the real-data test is built.
    - Two new questions: sbatch and memory for `verify`; value rules in `prepare`.
    - Two older items updated (`check_sequence_set` gaps).
- **Choices:**
  - Test lengths 21 and 1001, the shortest and longest planned lengths, where gene edges and shifted windows matter most. 201 is already covered by the `try2` set. The 1001 run is what found the regex bug.
  - Test split, replicates 1 and 2: the smallest split, and the integration subset has rep2 selectors (open question of 2026-12-03 15:59).
  - Output in pytest's temp folder, not a fixed cache folder in scratch: it is cleaned automatically (the last 3 runs stay in `/tmp/pytest-of-<user>/`), and no path is written in the code.
  - `gene_id_pattern` allows `_PAR_Y` although no current file has it: GENCODE adds it to the PAR genes on chrY.
  - `rebuild` check names kept as cb wrote them (prefixed by RBP or source label).
- **Ran:**
  - `pytest tests/test_verify.py`: 45 passed (56 s).
  - Mutation checks: one change at a time, each file restored byte for byte (checked with `cmp`). All 8 changes were caught by a failing test:
    - strand rule accepting `*`;
    - genome without the complement;
    - − strand gene start with the wrong sign;
    - another `site_id` definition;
    - hash uniqueness switched off;
    - regions ignored;
    - the old `[ACGTN]{1001}` pattern;
    - letters checked without the length.
  - `pytest -m realdata`, first run: 11 passed, 1 failed (L1001 `values`: `ArrowInvalid: invalid repetition size: {1001}`). After the fix: 12 passed in 54 s, peak 2.6 GB (`/usr/bin/time -v`, pipeline runs included).
  - `verify_sequences.py` on `try2` (L201 test, 4 source files, 30,228 rows; run earlier in this build): ALL OK, 76 checks (rebuild 44, rbpkit 3, genome 4, values 25), 28 s, 1.2 GB.
  - `pixi run check`: ruff check and format clean; 348 passed, 12 deselected (78 s).
- **Dropped:**
  - `paths.genome_fasta` and `verify.regions` (19:47): replaced by the reports, the user's choice.
  - The `seq` rule as one regex `[ACGTN]{L}`. pyarrow's regex engine (RE2, behind pandas' Arrow strings) refuses a repeat count above 1000, so the rule crashed at L=1001. Letters (`[ACGTN]+`) and length (`str.len() == L`) are now checked separately. The pipeline's own checks use no such pattern (grep of `src/`).
  - A README claim that a whole L=201 test split verifies in 30 s and 1.2 GB: that figure was measured on the 4-file `try2` set, so it was corrected before saving.
- **Not done:**
  - No `scripts/slurm/verify_sequences.sbatch`, and no streaming genome check: open question.
  - The value rules are not in the `prepare` run itself: open question.
  - The old scripts in `/tmp/claude-150305/s/552466682656/scratchpad/` were left in place; `src/verify/` replaces them.
  - Nothing committed or pushed, no job submitted.

### 2026-12-04 19:49 · Issue
- **Q:** "yes build it" (the opt-in real-data test and the independent checks proposed at 19:27), as received by session `rna-rbp-benchmark-cb`.
- **A:** Paused, not finished. Session `rna-rbp-benchmark-cb` (the earlier process of this conversation) and session `rna-rbp-benchmark-1e` (the conversation restarted at 19:38, see 19:47) built `src/verify/` at the same time. Before it knew, cb wrote `src/verify/common.py` (19:45:20) and `src/verify/rebuild.py` (19:47:41), replacing 1e's versions. When 1e messaged, cb stopped writing, replied with what it had written and what was left, and recommended that 1e finish, since the user talks to it. The mixed state fails at runtime: 1e's `genome.py` calls `CheckList()` without the group name that cb's `common.py` requires (imports work).
- **Changes:**
  - `src/verify/common.py` (new, replaced 1e's): `Check`, `CheckList(group)`, `VerificationError`, output columns and types, a report CSV reader that keeps text as written.
  - `src/verify/rebuild.py` (new, replaced 1e's): `check_by_hand.py` as functions (`check_rebuild`, `set_problem`, `selected_files`, `path_meta`, `rebuild_file`, `site_id`). Same rules; checks are returned instead of printed, and the set is located from the config instead of command-line arguments.
  - `docs/HANDOFF.md` (changed): this entry.
- **Choices (proposed to 1e, not applied):** read the reference FASTA and the allowed regions from rbpkit's `rep<N>_report.json` (`run.reference.fasta`, `active_regions`) instead of `paths.genome_fasta` and `verify.regions`. Why: no path outside `paths.root`, so `test_root_from_env` stays as it is, and each file is checked against the reference it was built from.
- **Ran:** the same read-only source scans as 1e's 19:47 entry, same results. `import src.verify.genome, src.verify.rebuild`: ok.
- **Not done:** everything else (`values.py`, `run.py`, the entry point, tests, the pytest marker, README); nothing run on the new code. cb writes no more repo files unless the user tells it to continue.
- **Decision (user, relayed by 1e):** 1e finishes `src/verify/` and the real-data test. The reference FASTA and the regions come from rbpkit's `rep<N>_report.json`, so `paths.genome_fasta` goes away. 1e keeps cb's `common.py` and `rebuild.py` and fixes the `CheckList()` call in `genome.py`. cb sent 1e its implementation notes (synthetic genome for tests, unshifted fixture files, report JSONs, value rules, genome-check guards, hashing site_ids, real-data fixture) and stays out of the repo.

### 2026-12-04 19:47 · Issue
- **Q:** "yes build it" (the opt-in real-data test of 19:27, with the rebuild, genome and value checks moved into the repo), then "contunue" after this session restarted at 19:38.
- **A:** Not finished: paused. Another session, `rna-rbp-benchmark-cb` (busy since 19:05, probably the earlier process of this conversation), writes the same new `src/verify/` at the same time. It replaced this session's `src/verify/common.py` at 19:45:20 and `src/verify/rebuild.py` at 19:47:41. This session stopped writing and messaged it (what is written, what is left). The user chose to wait for its reply before deciding who continues.
- **Ran:**
  - Source scans (read-only, scratchpad `scan_sources.py`; `full_coordinates` gives each gene's chrom:start:end:strand):
    - 279/279 rbpkit reports: `active_regions` = CDS, five_prime_UTR, three_prime_UTR, intron; reference `GRCh38.p14.genome.fa`; annotation GENCODE v44.
    - 837/837 split files: every gene_id matches `ENSG\d{11}\.\d+` (no `_PAR_Y`).
    - All 837 files, 23,379,326 sites (test 2,333,038 in 10 s; val+train 21,046,288 in 61 s): `end_col = start_col + 1` everywhere; `pos_col >= 0`; site chrom and strand = the gene's; `+`: start_col = gene start + pos_col; `-`: start_col = gene end - 1 - pos_col; strand only + or -; 24 chromosomes (chr1-22, X, Y); regions only the 4 above. No gene has two different chrom, strand or gene start across files (test 16,226 genes, val+train 20,384).
- **Changes (this session, before the pause; the other session may have changed them since):**
  - `conf/paths/default.yaml` (changed): `genome_fasta`, the GRCh38.p14 FASTA rbpkit used. Why: the genome check needs it, and storage paths live only in this file. It is the one path outside `paths.root` (the lab's shared genomics folder); `tests/test_config.py::test_root_from_env` asserts every path is under the root and will fail until it allows this one.
  - `conf/verify.yaml` (new): task `verify` (`verify.checks`, `verify.regions`, `verify.gene_id_pattern`).
  - `src/verify/__init__.py`, `common.py`, `rebuild.py`, `genome.py` (new; `common.py` and `rebuild.py` since replaced by the other session). Ports of `check_by_hand.py` and `genome_check.py` that return checks instead of printing. Changes: the record CSVs are read with text kept as written; an unknown chromosome or a broken row is a failed check, not a crash; the FASTA is closed after use.
- **Not done:** `src/verify/values.py`, `src/verify/run.py`, `scripts/verify_sequences.py`, `tests/test_verify.py`, `tests/test_realdata.py`, the pytest marker in `pyproject.toml`, README. Nothing run on the new code.

### 2026-12-04 19:27 · Question
- **Q:** "is there a test that takes part of the data runs it and saves it in cache and makes sure all the columns exist and all the values make sense"
- **A:** Not as one test in the repo. Three parts exist:
  - (1) pytest, on made-up data only: `tests/test_prepare_sequences.py` writes small synthetic rbpkit files (AUH: HepG2 rep1+2, K562 rep1; QKI: K562; three splits; an iCLIP folder that must be ignored) into `tmp_path`, runs the real pipeline at L=7 and checks the saved files, e.g. `test_writes_validated_outputs`, `test_one_file_per_rbp_with_all_its_experiments`, `test_output_equals_the_notebook_functions`, `test_summary_and_excluded_sites_are_saved`. pytest keeps the last 3 runs' folders under `/tmp/pytest-of-ag26j014/` (`pytest-current` links to the latest).
  - (2) Built into every real run: 56 step checks per file, 20 on the written set, and `check_sequence_set` (35) on demand. These cover the columns (19, in order, types, no missing values) and the values of `seq`, `clip_index`, `window`, `length`, `label`/`is_crosslinked`, `RBP`, `cell_line`, `replicate`, `split`, `site_id`, `seq_id`, and the counts against the sources.
  - (3) Two independent real-data checks from 2026-12-03, kept only in an old session scratchpad (`check_by_hand.py`, `genome_check.py`). Run now on the user's `try2` set, both pass.
  - Gap: the values of `chrom_col`, `start_col`, `end_col`, `strand_col` and `region_col` (and the `gene_id` format) are only checked to be copied unchanged; only `genome_check.py` tests the coordinates. Offered: move the scripts into the repo, add an opt-in real-data test, add plausibility checks (open question).
- **Ran:**
  - Read `tests/test_prepare_sequences.py` (fixture `root`, core tests) and `tests/helpers.py`. No real-data test or marker exists; the only skip is Linux-only profiling.
  - Listed the 56 step checks by running `process_file` on `eCLIP_HepG2/AUH/rep1_test.parquet`: 56/56 PASS. Listed the 35 `check_sequence_set` checks on `try2`: 35/35 PASS.
  - Coordinate columns on `try2` (30,228 rows): strand `+` 15,340, `-` 14,888; 24 chromosomes (chr1-22, X, Y); region intron 28,420, CDS 1,056, three_prime_UTR 416, five_prime_UTR 336; `end_col = start_col + 1` on every row; Ensembl `gene_id`s with version.
  - `genome_check.py try2/L201 --split test`: all 30,228 windows and site bases match GRCh38.p14, none outside a chromosome, 7 windows contain N (12 s).
  - `check_by_hand.py try2/reports/L201/test`: ALL OK, all 19 columns of 30,228 rows rebuilt from the sources and identical (8 s).
  - Found `/tmp/pytest-of-ag26j014/pytest-current/test_writes_validated_outputs0/` with the synthetic `clip_processed/` and the saved `sequences/L7/{AUH,QKI}/train.parquet`.
- **Changes:** `docs/HANDOFF.md` (changed): this entry and the open question above.
- **Not done:** no test or check written; which of the three proposals to build is the user's choice. The scripts were not copied anywhere.

### 2026-12-04 19:24 · Question
- **Q:** "how much storage will it take"
- **A:** Very little. The default run (L201, test, rep1, 140 files) writes about 0.29 GB, and the report folder adds under 1 MB. Every set the pipeline can make (7 lengths x 3 splits x rep1+2) totals about 48 GB, or 24 GB with rep1 only. The largest single set is L1001 train rep1+2 at about 10.6 GB. `/storage` has 22 TB free. Size per site is about 155 B that does not depend on length (`site_id` and `seq_id` are 64-character hex hashes that Snappy barely compresses, 54% of an L201 file) plus about 0.4 B per nt of `seq`. Table (GB, rep1 / rep1+2):

  | L | test | val | train | all splits |
  |---|---|---|---|---|
  | 21 | 0.20 / 0.39 | 0.19 / 0.39 | 1.58 / 3.15 | 2.0 / 3.9 |
  | 51 | 0.21 / 0.42 | 0.21 / 0.42 | 1.70 / 3.39 | 2.1 / 4.2 |
  | 101 | 0.24 / 0.47 | 0.24 / 0.47 | 1.91 / 3.80 | 2.4 / 4.7 |
  | 201 | 0.29 / 0.58 | 0.29 / 0.57 | 2.32 / 4.62 | 2.9 / 5.8 |
  | 301 | 0.34 / 0.67 | 0.33 / 0.66 | 2.70 / 5.37 | 3.4 / 6.7 |
  | 601 | 0.48 / 0.95 | 0.47 / 0.94 | 3.83 / 7.63 | 4.8 / 9.5 |
  | 1001 | 0.66 / 1.33 | 0.66 / 1.31 | 5.35 / 10.64 | 6.7 / 13.3 |
  | all 7 | | | | 24.2 / 48.2 |

  With `preprocessing.overwrite=true`, the old and new files of that split exist side by side until publishing (the new ones are written to a staging folder first), so the run briefly needs twice that split's size.
- **Ran:**
  - Site counts (sum of `pos_col` list lengths) of all 837 eCLIP source files, reading only that column (53 s, scratchpad `count_sites.py`). test 1,170,024 (rep1) / 1,163,014 (rep2); val 1,159,252 / 1,146,786; train 9,414,540 / 9,325,710. Train rep1+2 = 18,740,250, exactly the deleted L101 train set.
  - Bytes per site, measured on the same 4 files (HepG2 AGGF1, AUH, BCCIP, BUD13, 30,228 sites): L201 246.5 B (the user's `try2` run), L21 168.0 B, L1001 568.0 B. The L21 and L1001 sets were built by Claude: `prepare_sequences.py -m data.length=21,1001 preprocessing.max_files=4`, outputs and Hydra folder in the session scratchpad, 19 s, max RSS 1.6 GB. Per-column sizes of the L201 files: `seq` 90.7 B per site, `site_id` 67.8, `seq_id` 64.8, start/end/pos 20.
  - Check: the same model predicts 3.80 GB for the L101 train set; the real one was 3.73 GB (2% off).
  - `df -h /storage`: 22 TB free of 80 TB.
- **Choices:**
  - Lengths 51, 101, 301 and 601 were interpolated linearly between the three measured lengths, not measured. Why: the three points already fit L101 within 2%.
  - Sizes in GB = 10^9 B, the unit used elsewhere in this log.
  - Did not subtract sites excluded at long lengths (gene shorter than L). Why: 4 of 386,554 sites in the 5-file test at L1001, negligible.
- **Changes:** `docs/HANDOFF.md` (changed): this entry.
- **Not done:** sizes of later stages (embeddings, predictions) not estimated: not asked, and no code for them exists yet.

### 2026-12-04 19:21 · Question
- **Q:** "can you run all test to see everything passes"
- **A:** Everything passes: `ruff check .` clean, `ruff format --check .` 43 files formatted, `pytest` 302 passed in 48 s (0 failed, 0 skipped). The tests use synthetic data only; the real-data check is the user's 4-file run of 19:17 (passed). The SLURM smoke test was not submitted: it activates the missing conda env and would fail (open question).
- **Ran:**
  - `pixi run ruff check .`, `pixi run ruff format --check .`, `pixi run pytest -q -ra --durations=5` (whole suite).
  - `pytest --collect-only -q` for the per-file counts: identifiers 57, validation 50, prepare_sequences 48, windows 33, pipeline 22, discover 20, checks 20, metadata 10, explode_windows 10, data 10, analysis 9, config 6, labels 4, profiling 3. Slowest test 3.5 s (`test_a_run_leaves_the_console_logging_alone[none]`).
  - No file in `src/`, `tests/`, `conf/` or `scripts/` changed in the hour before, so this is the same code as the 19:12 run (302 passed then too).
  - `pixi run check` (the pixi task given to the user: `lint` then `test`), to confirm the command works: ruff clean, 43 files formatted, 302 passed in 51 s, exit 0.
- **Choices:** ran without `-x` so every failure would show (the 19:12 run used `-x`), and with `-ra` to list skipped tests (none).
- **Changes:** `docs/HANDOFF.md` (changed): this entry.
- **Not done:** `sbatch scripts/slurm/smoke_test.sbatch` not submitted (needs the user's go, and would fail on `conda activate rna-rbp-benchmark`).

### 2026-12-04 19:18 · Question
- **Q:** "what am I supposed to see if it works" (about the 4-file scratch test run).
- **A:** The user had already run it (19:17:40, `paths.sequences_dir=/storage/scratch/dbmr_luisierlab/ag26j014/try2 preprocessing.max_files=4`), and it worked: HepG2 AGGF1, AUH, BCCIP, BUD13, 30,228 sites (15,114 positive, 15,114 negative), 56/56 step checks per file, 5/5 source and 20/20 validation checks, 10 s, peak 1.7 GB per file. Explained how to read the output: 418 discovery warnings first (417 "unexpected rep2..." because `data.replicates: [1]`, 1 "unexpected iCLIP" because `data.protocol: eCLIP`), all harmless; then one `[i/N]` + `wrote` line pair per file, the PASS lines, and the last line `publishing ... sites of ... RBPs`. Success = that last line, no "Error executing job", no FAIL, `config.yaml` in the report folder. Failure = "Error executing job with overrides" and an exception; a failed check stops the run before anything is moved into the output folder. Rerunning into `try2` now gives FileExistsError by design.
- **Ran:** found `try2` and the Hydra folder `outputs/prepare_sequences/2026-12-04/19-17-40/`. In the report's `prepare_sequences.log`: 456 lines, 418 WARNING, 25 PASS, 0 FAIL, 0 ERROR/Traceback. `check_sequence_set` on `try2`: 35/35. `load_sequence_set`: (30228, 19). Tested the quick-look one-liner given to the user (`pd.read_parquet(.../try2/L201/AUH/test.parquet)`): (7898, 19).
- **Changes:** `docs/HANDOFF.md` (changed): this entry; open question on the discovery warnings.
- **Not done:** discovery warnings not changed; offered to collapse them (open question).

### 2026-12-04 19:13 · Issue
- **Q:** pasted terminal output, no words of the user's own: `python scripts/prepare_sequences.py paths.root=/storage/scratch/dbmr_luisierlab/ag26j014/try preprocessing.max_files=4` on submit01 gave `bash: python: command not found`. It was the scratch test command from Claude's 19:06 answer.
- **A:** That command had two errors, both Claude's. (1) The project environment is pixi and was not active in the user's shell, and the login node has no `python` (only the system `python3` 3.9, without hydra or pandas). Fix: prefix `pixi run`, or run `pixi shell` once per terminal. (2) `paths.root` also moves the inputs (`clip_dir: ${paths.root}/clip_processed`), so with Python found the run still stops: `FileNotFoundError: CLIP folder not found: /storage/scratch/dbmr_luisierlab/ag26j014/try/clip_processed` (reproduced). The 19:06 answer was wrong to say `paths.root` sends the outputs elsewhere; to move only the outputs, override `paths.sequences_dir` (as README line 128 already does). Corrected command: `pixi run python scripts/prepare_sequences.py paths.sequences_dir=/storage/scratch/dbmr_luisierlab/ag26j014/try2 preprocessing.max_files=4`.
- **Ran:**
  - Listed `try`: an old one-file-layout set (`L201/test/` with `sequences.parquet`, `summary.csv`, `excluded.parquet`, `sources.csv`, `config.yaml`, `prepare_sequences.log`) and a Hydra folder `run/`.
  - The user's command with `pixi run`: `--cfg job --resolve` puts `clip_dir` at `try/clip_processed`; the real run stops with the FileNotFoundError above before writing anything (Hydra folder in the session scratchpad, not `outputs/`).
  - The corrected command with `--cfg job --resolve`: `clip_dir` on the shared input, outputs `try2/L201` and `try2/reports/L201/test`, `max_files: 4`. `try2` does not exist yet.
- **Choices:** a new folder `try2` rather than `try`. Why: `try` holds the old layout; a new run would put `L201/<RBP>/test.parquet` next to the old `L201/test/` folder. That works (the old folder has no `test.parquet`, so the run neither refuses nor deletes it) but mixes two layouts. `pixi run` for a single command and `pixi shell` for a session. Not taken: `eval "$(pixi shell-hook)"` (what the sbatch uses), which is less obvious at the prompt.
- **Changes:** `docs/HANDOFF.md` (changed): this entry; the SLURM environment open question now names the README setup and this failure; the previous entry's timestamp corrected from 19:14 to 19:12 (the file's modification time; 19:14 was written without checking the clock).
- **Not done:** did not run the 4-file test (it would make the user's own run stop with FileExistsError). README and CLAUDE.md not switched to pixi: that is the open question.

### 2026-12-04 19:12 · Question
- **Q:** "Is everything ready to run"
- **A:** Yes for `prepare` (the only runnable task; no embedding, training or evaluation entry point exists yet). Lint, format and 302 tests pass, the default config resolves, all inputs are present, a real 2-file run on scratch wrote and validated correctly, and `sbatch --test-only` accepts `prepare_sequences.sbatch`. Before a full run: (1) choose length / split / replicates (defaults: L201, test, rep1 = 140 files; the deleted L101 set was train, reps 1+2); (2) 31 files are uncommitted since 9b1d2d8 (2026-12-02), so a job would log a commit that is not the code it runs: commit first?; (3) the sbatch asks for 4 CPU / 32G / 4 h, scheduler start estimate 2026-12-05 04:17; a test split needs far less (2-file run: 1.4 GB, 5 s), so `sbatch --time=00:30:00 --mem=8G --cpus-per-task=1 ...` should start sooner. `smoke_test.sbatch` and `template.sbatch` still activate the missing conda env and would fail (already an open question). Each full run logs 417 "unexpected rep2" discovery warnings with `replicates: [1]`; harmless.
- **Ran:**
  - `pixi run ruff check .`: all checks passed; `ruff format --check .`: 43 files formatted; `pytest -q -x`: 302 passed in 44 s.
  - `python scripts/prepare_sequences.py --cfg job --resolve`: paths under `/storage/research/dbmr_luisierlab/projects/rna_benchmark`, `L201`, `reports/L201/test`, overwrite false.
  - Inputs: `eCLIP_HepG2` 63 RBPs (63 rep1_test, 63 rep2_test), `eCLIP_K562` 77 RBPs (77 rep1_test, 76 rep2_test). `/storage` 22 TB free, scratch 20 TB free (94% used).
  - Real run on the login node (`submit01`, kept small on purpose): `paths.sequences_dir=/storage/scratch/dbmr_luisierlab/ag26j014/ready-check-2026-12-04 preprocessing.max_files=2` → HepG2 AGGF1 + AUH, 14,566 sites (7,283 pos / 7,283 neg), 56/56 step checks per file, 20/20 validation checks, 5 s wall, max RSS 1.4 GB. `load_sequence_set` loaded (14566, 19); `check_sequence_set` 35/35. A second identical run stopped with FileExistsError (overwrite refusal works).
  - `bash -n` on `prepare_sequences.sbatch`: ok; `sbatch --test-only` (not submitted): would start 2026-12-05 04:17 on bnode010, epyc2.
- **Choices:** overrode `paths.sequences_dir` rather than `paths.root` for the test run. Why: `clip_dir` is derived from `paths.root`, so moving the root would also move the inputs. Hydra run folders went to the session scratchpad, not `outputs/`, so the repo stays clean.
- **Changes:** `docs/HANDOFF.md` (changed): this entry.
- **Not done:** no job submitted, nothing committed (both need the user's go). The scratch test output was left in place for inspection (scratch is cleared after 30 days).

### 2026-12-04 19:11 · Change
- **Q:** "ok next": continue with the check of the 21:23 fixes (workflow `wf_64680e60-c0b`, stopped when the previous session ran out of context).
- **A:**
  - The verification workflow finished 3 of its lenses before it stopped. Of the 32 round-1 findings, 30 are closed and 2 partly. It also found 7 new defects, 2 of them caused by the 21:23 in-memory log capture. All 9 are fixed below.
  - The rest was done inline, without a new workflow (ultracode is off): 14 targeted mutants of the new guards are all killed. A real run is identical to the previous one.
  - 302 tests pass (295 before).
- **Findings and fixes:**
  - The in-memory report log of 21:23 is reverted to a slice of Hydra's log. Two reasons:
    - (a) Its handler on the `src` logger stopped Python's `lastResort` output. In a fresh notebook kernel the run's warnings, e.g. the discovery warning 'missing rep2 in eCLIP_K562/HNRNPU', no longer reached the console. With `logging.basicConfig()`, lowering `src` to INFO printed every INFO line (36 for 4 files).
    - (b) The log was written into staging after the RBP files had been moved in. A failed write (quota, I/O error) therefore left new RBP files with an empty report, and the next run needed a full rebuild.
    - Now `prepare_sequences(cfg, log_file)` again copies the part of `log_file` written since the run started. The CLI passes Hydra's log, so a reused run folder still gives one run per report. A run from a notebook has no report log, as before 21:23.
    - The log copy, the list of stale RBP files and their 'deleting ...' log lines are all done before publishing starts. Publishing is again only deletions and renames, in one function `_publish`.
  - `load_sequence_set`:
    - It now also stamps each RBP file it loads (inode, mtime) and compares the stamps at the end. An overwrite that wrote only the RBP files (report sent elsewhere) during a load gave the old summary with the new rows, without an error. It now raises RuntimeError.
    - An OSError or ValueError raised while loading becomes that RuntimeError ('load it again') when `config.yaml` or an RBP file changed meanwhile. Before, a publish during the footer check gave "files of another run" or a pyarrow FileNotFoundError.
  - `read_report_csv`: `na_values=[""]`. With `keep_default_na=False` alone, an empty `peak_gb` (memory not measured, e.g. off Linux) was read as text, so `.max()` formatting and `.mean()` failed. RBPs named `NA` or `None` still stay names.
  - Docs:
    - README validation snippet: the expected source files now come from the run's own `config.yaml` (`select_source_files(OmegaConf.load(.../config.yaml))`). With `cfg`, a set built with `'data.replicates=[1,2]'` (as the README advises) failed 'every expected source file processed'.
    - `load_sequence_set` docstring, column sizes: `seq` is the largest column only from L = 101 on. At L = 21 and 51, `seq_id` (about 70 characters) and `site_id` (64) are larger, about 40% of the memory together.
    - "no, off or 'false' are refused" holds only on the command line. In YAML files yes/no/on/off are booleans. Reworded in `conf/prepare.yaml`, the README and the `_flag` docstring.
- **Changes:**
  - `src/data/prepare.py` (changed):
    - removed `_run_log` and its handler; restored the `log_file` parameter with `_log_size` and `_copy_log` (byte offset; reads from the start if the file shrank);
    - `stale` files are computed and logged before publishing, and the final log line is now "publishing ... after N s";
    - `_publish(staging, written, stale, ...)` pre-creates the folders, then only unlinks and renames. It moves the log only if there is one, and `config.yaml` last;
    - module docstring updated.
    - Why: findings (a) and (b) above.
  - `scripts/prepare_sequences.py` (changed): passes `Path(HydraConfig.get().runtime.output_dir) / f"{job.name}.log"` again. Why: the report log comes from Hydra's log.
  - `src/data/sequence_set.py` (changed):
    - `load_sequence_set`: column checks moved before any disk access. Everything that reads the disk is inside a `try` that turns OSError/ValueError into RuntimeError when a stamp changed. RBP files are stamped before the footer check and compared at the end. The RuntimeError message now starts "The sequence set ...". Docstring updated (race, column sizes);
    - `read_report_csv`: `na_values=[""]`, docstring updated.
    - Why: findings above.
  - `tests/test_prepare_sequences.py` (changed):
    - new `log_file` fixture: a pre-filled log file with a FileHandler on `src` at INFO, like Hydra's;
    - `run_cli` now uses a new `run_python` helper;
    - `test_writes_validated_outputs` expects `REQUIRED_REPORT_FILES` (no log without a log file);
    - `test_overwrite_replaces_the_whole_split`: the old log is gone, and the 'deleting ...' line is checked with `caplog`;
    - `test_a_report_alone_blocks_a_run`: 4 outputs;
    - the crash and staging tests pass `log_file`, so the log move is covered;
    - `test_report_log_holds_this_run_only` rewritten for the slice (no earlier line, no L5 lines);
    - new: `test_a_failed_log_copy_keeps_the_previous_set` (snapshot equal) and `test_a_run_leaves_the_console_logging_alone[none, basicConfig]` (subprocess: the warning reaches stderr, no INFO line).
  - `tests/test_validation.py` (changed), new tests:
    - `test_load_sequence_set_turns_a_publish_during_the_footer_check_into_runtime_error`: a real overwrite run publishes inside `_check_rbp_files`;
    - `test_load_sequence_set_detects_an_rbp_file_replaced_while_loading[while the sites are read, after the footer check]`;
    - `test_read_report_csv_keeps_names_and_numbers`.
  - `README.md` (changed): log row ("command-line runs only"), settings paragraph (command line vs YAML), the validation snippet uses the run's `config.yaml`, and the race sentence names the RuntimeError.
  - `conf/prepare.yaml` (changed): comment on booleans (command line vs YAML); the header says the log is for command-line runs.
  - `notebooks/sequence_analysis.ipynb` (untracked, changed; outputs kept):
    - cell 3 prints the log's last line only if the log exists;
    - cells 4 and 5 take the expected files from the run's `config.yaml` (`config`) instead of `cfg`.
    - Why: same as the README snippet; a set made from a notebook has no log.
  - `docs/HANDOFF.md` (changed): this entry; the prepare.py open question now mentions the RBP-file stamps.
- **Choices:**
  - Revert to Hydra's log instead of fixing the in-memory capture: the review suggested a forwarding handler with `propagate=False`, which would still rewire logging. Why: copying a file has no side effects, and notebook runs never had a log before 21:23. Not taken: keeping a report log for notebook runs.
  - RBP file stamps, not only a row-count compare of the loaded tables. Why: stamps also cover `load_sites=False` and replacements with equal row counts.
  - Column checks of `load_sequence_set` now come before the disk checks. Why: they depend only on the arguments. As a result, a bad column on a missing set now gives the column ValueError first.
  - The notebook uses the run's `config.yaml` rather than adding the job's overrides to `load_config`. Why: it cannot drift from the job.
  - This entry sits below the 19:14 entry of a parallel session (newest first by timestamp).
- **Ran:**
  - `ruff check . && ruff format --check . && pytest`: all clean, 302 passed.
  - Mutation check, inline (scratchpad `mut3/mutate.py`, one copy of the tree per mutant, targeted tests): 14/14 killed. Mutants:
    - no `na_values`; no RBP file stamps; no error conversion; no final stamp check;
    - log copied after publishing; log copied from byte 0; log moved even when missing; a handler or an INFO level set on `src`;
    - `_flag` accepting text; `max_files` accepting negatives; stale files kept; `config.yaml` removed last; `config.yaml` moved in first.
    - An unmutated control passes (27 passed).
  - Real CLI run into the scratchpad (`rbp-run3`: AGGF1 + AUH, test, L201, 4 files): exit 0. The report log equals Hydra's log (fresh run folder). Both RBP files are identical to the 21:23 run (14,074 + 19,296 rows). `check_by_hand.py` ALL OK. The new README snippet passes 35/35 checks; `load_sequence_set` reads `peak_gb` as float64.
- **Dropped:** the 21:23 in-memory log capture (`_run_log`), see above.
- **Not done:** the remaining lens of `wf_64680e60-c0b` (mutation testing by agents) was not resumed, because ultracode is off; the inline mutation check above replaces it. No commit: none was requested.

### 2026-12-04 19:06 · Question
- **Q:** "how are things saved exactly guide me"
- **A:** Walked through the save path of the `prepare` task (the only task that writes data so far). Where: `conf/paths/default.yaml`, all under `paths.root` = `/storage/research/dbmr_luisierlab/projects/rna_benchmark` (`RNA_BENCHMARK_ROOT`). What: one run = one `data.length` and one `data.split`; it writes `sequences/L<length>/<RBP>/<split>.parquet` (19 columns of `src/data/schema.py`, no nulls, one row group per source file) and the records in `sequences/reports/L<length>/<split>/` (`summary.csv`, `excluded.parquet`, `sources.csv`, `prepare_sequences.log`, `config.yaml` last). How: build in hidden `.staging-<pid>` folders, validate, then publish by renames; refuses to overwrite unless `preprocessing.overwrite=true`. Plus Hydra's run folder (`outputs/...`) and SLURM logs (`logs/%x-%j.*`) in the repo, not tracked. Read back with `src.data.sequence_set.load_sequence_set`. Pointed out that nothing is saved at the moment: `<root>/sequences/` is empty (the L101 train set of job 24227220 is gone, see Open questions).
- **Ran:** read `conf/paths/default.yaml`, `conf/prepare.yaml`, `conf/data/default.yaml`, `src/data/prepare.py`, `src/data/sequence_set.py`, `src/data/schema.py`, `src/data/pipeline.py` (`write_site_tables`, `file_fingerprints`), `scripts/prepare_sequences.py`; listed `<root>` and `<root>/sequences/` (empty); `sacct` for 24227204 (FAILED after 6 s) and 24227220 (COMPLETED, 1 h 25 min; its log shows the old single-file layout `L101/train/sequences.parquet`).
- **Changes:** `docs/HANDOFF.md` (changed): this entry, and an open question on `protein_embedding_dir` not matching the folders on disk. Why: found while listing the root.
- **Not done:** no code or config changed; the embedding path is left for the user to decide.

### 2026-12-03 21:23 · Change
- **Q:** (no new question) Results of the review workflow `wf_aeb1a490-810` on the per-RBP layout change (promised in the 19:28 entry), and the fixes.
- **A:** The review ran 4 lenses (publishing, readers, docs, tests by mutation testing on a copy of the tree), each followed by a skeptical verifier: 8 agents, 400 tool calls, 76 min. The verifiers confirmed all 32 findings (8 publishing, 4 readers, 5 docs, 15 tests; a few overlap). No finding showed wrong data from a normal run. Each needs one of: an unusual setting value, a caller mistake, a reused Hydra run folder, a path override, or a reader running while an overwrite publishes. 18 were behaviours no test covered (mutants that passed all 255 tests). All are fixed. 295 test cases pass (255 before). A fresh real run (AGGF1 + AUH, test, L201) gives the same rows, excluded sites and summary as before the fixes; the independent rebuild and the genome check pass. A second workflow (`wf_64680e60-c0b`) checks the fixes: it re-runs the 32 reproductions, mutation-tests the new guards and looks for new defects. Results in the next entry.
- **Findings and fixes:**
  - Settings:
    - `preprocessing.overwrite=no`, `off` or `'false'` arrive as text, which Python counts as true. The run went ahead as an overwrite and deleted the split files of RBPs not in the run. Now `overwrite` and `validate` must be true or false (TypeError).
    - `preprocessing.max_files=-1` (meant as "all") kept all files but the last (pandas `head`). With an overwrite, the RBP of the dropped file was deleted (ZRANB2 on the real test split). Now `max_files` must be null or a whole number >= 1 (ValueError).
  - RBP folders whose names start with `.` or `_`: readers skip such folders, so a full run processed them and then failed validation with messages that did not name the cause. Now they are refused before processing, by name.
  - The report staging folder stayed behind when the RBP staging folder could not be created (an ordinary exception, not a kill). Both are now created inside the `try`.
  - Report log: `prepare_sequences.log` was a copy of Hydra's log file. Hydra appends to that file when a run folder is reused, so the report of a second run held the lines of the first, e.g. of a failed attempt. The copy also landed after `config.yaml`. Now the run collects its own log lines (a handler on the `src` logger, in memory) and writes them into the report just before `config.yaml` moves in. Runs from a notebook now get a log too. `prepare_sequences` no longer takes `log_file`.
  - `load_sequence_set`:
    - `rbps` with a repeated name loaded that RBP twice and silently duplicated its rows. `summary["rbp"]`, with one row per source file, repeats names. Now `rbps` is deduplicated and sorted by name.
    - With `rbps`, `summary`, `excluded` and `sources` stayed whole-run, so `check_across_lengths` failed on correct subsets. Now all of them cover the chosen RBPs.
    - It never compared the RBP files with the report. Files of another length (e.g. a `paths.rbp_sequences_dir` override without `L<length>`), or files replaced by an overwrite that used another report folder, loaded silently. Now, before any site is read, the footer of each RBP file is checked against the report: the row count, and the RBP, split and length of the rows.
    - A load that overlapped a publish of the same length and split returned the old summary with the new RBP files. Now `config.yaml`'s inode and modification time are compared at the start and at the end: RuntimeError, load again.
    - Arguments:
      - a str `columns` or `rbps` was split into letters; now TypeError;
      - repeated columns were kept; now deduplicated;
      - unknown columns raised ArrowInvalid or KeyError; now a ValueError up front;
      - unknown `rbps` went unchecked with `load_sites=False`; now always checked.
  - RBP names that pandas reads as missing (`NA`, `None`, `nan`, `NULL`) broke `load_sequence_set` and `check_sequence_set` after a successful run. The report CSVs are now read as written (`read_report_csv`).
  - Docs:
    - README "Full dataset on UBELIX" said "one job per length", but with the current defaults each job builds only the rep-1 test split. It now gives one job per length and split and names the replicates used. The file size estimate is now ~13 GB (job 24227220 peaked at 13.1 GB), not ~10 GB.
    - `--cfg job` without `--resolve` lets a broken `${...}` pass with exit 0. The smoke test step, the CLAUDE.md pre-flight check and the script docstring now use `--cfg job --resolve`.
    - README said a task's script is `scripts/<task>.py`, but the only task's script is `scripts/prepare_sequences.py` (for `conf/prepare.yaml`). Reworded; the `template.sbatch` placeholder is now `scripts/<entry>.py`.
    - The `load_sequence_set` docstring said leaving out `site_id` and `seq_id` saves "most of the memory". It saves 11-36%, and from L=201 on `seq` is the largest column. Reworded.
  - Tests: every one of the 18 surviving mutants now has a test that fails on it. Covered:
    - `prepare_sequences`:
      - a failed overwrite keeps the old set byte for byte;
      - a crash at each step of publishing (removing the old report, moving an RBP file, the report, the log) leaves no `config.yaml`;
      - the order of the moves: RBP files first, `config.yaml` last;
      - a report alone blocks a run;
      - an overwrite keeps other lengths;
      - a source changed during the run stops it;
      - a bad source stops the run before any processing;
      - a source file without final sites gives an empty RBP file.
    - `write_site_tables`: two splits of one RBP interleaved; one log line per RBP file.
    - The readers:
      - `rbp_files` skips `.`/`_` folders;
      - `load_sequence_set` refuses a report without `config.yaml`, with two splits, or with a missing RBP file (also with `load_sites=False`).
    - `check_sequence_set` passes on a test set and on sets without excluded sites.
    - Plus tests for each new guard above.
  - `run_cli` (CLI tests) imported the main checkout's `src` through the editable install, so in a copy or a worktree the CLI tests ran other code. Now the tree under test goes first on `PYTHONPATH`.
- **Changes:**
  - `src/data/prepare.py` (changed):
    - `_flag` checks `overwrite` and `validate`; `select_source_files` checks `max_files`; `prepare_sequences` refuses RBP names with `SKIPPED_PREFIXES`. Why: settings that silently do something else, and runs that cannot be published.
    - `_run_log` (context manager) collects the run's log lines. Why: the report log should hold only this run, also from a notebook.
    - `_publish` is split into `_publish_rbp_files` and `_publish_report`, so the log is written between them and `config.yaml` stays last.
    - Staging folders are created inside the `try`.
    - The `log_file` parameter is removed.
    - New constant `LOG_FORMAT` (Hydra's format).
  - `src/data/sequence_set.py` (changed):
    - `REPORT_FILES` is now in publishing order (`config.yaml` last), and `_publish` uses it in both directions.
    - New `SKIPPED_PREFIXES` and `read_report_csv`.
    - `load_sequence_set`: the footer checks (`_check_rbp_files`, `_column_values`), the `config.yaml` stamp (`_stamp`), the split agreement with `config.yaml`, and the `rbps`/`columns` handling above.
    - New docstrings for `SequenceSet` and `load_sequence_set`.
  - `src/data/validation.py` (changed): `check_sequence_set` reads the CSVs with `read_report_csv`. The `check_across_lengths` docstring says `excluded` must cover the same RBPs as the sites.
  - `src/data/__init__.py` (changed): exports `read_report_csv`.
  - `scripts/prepare_sequences.py` (changed): calls `prepare_sequences(cfg)` without the Hydra log path. Its docstring uses `--cfg job --resolve`.
  - `conf/prepare.yaml` (changed, comments only): `validate`/`overwrite` take true or false only; `max_files` is null or N >= 1.
  - `README.md` (changed): the report table (log and `config.yaml` rows, tree order), what `load_sequence_set` refuses, the settings checks, the UBELIX section, and the rule for a task's script.
  - `CLAUDE.md` (changed): the pre-flight check is `--cfg job --resolve`. Why: without `--resolve` the check it describes does not catch a broken interpolation.
  - `scripts/slurm/smoke_test.sbatch` (changed): its "prepare config resolves" step now resolves. `scripts/slurm/template.sbatch` (changed): `scripts/<entry>.py`.
  - `tests/test_prepare_sequences.py`, `tests/test_validation.py`, `tests/test_pipeline.py` (changed):
    - 3 tests updated: the report now always has the log, the overwrite test checks the new log, and the moves test checks the order;
    - new tests for the 18 mutants and the new guards (295 test cases, 255 before);
    - `run_cli` uses `PYTHONPATH`.
  - `docs/HANDOFF.md` (changed): this entry. Open questions: exact rebuild command for the deleted L101 set; the prepare.py (a)/(b) question notes what changed.
- **Choices:**
  - Exceptions:
    - TypeError for a non-boolean `overwrite`/`validate` (wrong type; ruff TRY004 asks for it). ValueError for `max_files` (wrong value). Not taken: one ValueError for both.
    - Strict booleans: 0 and 1 are refused too. Hydra already reads true/false of any case as booleans, so nothing legitimate is lost. Not taken: accepting 0/1.
  - `rbps`:
    - Sorted by name, the order of a full load, whatever order or container the caller uses. Not taken: keeping the caller's order without repeats.
    - It restricts every part of the result (files, sites, summary, excluded, sources). Not taken: whole-run records plus a docstring warning.
  - Loader footer checks:
    - Total rows per RBP, not per row group, so a file re-saved with other row groups still loads. Not taken: per row group (stricter).
    - RBP, split and length from footer statistics (no data read), falling back to reading the column if a row group has none.
  - Race check: `config.yaml` is removed first and a new file moves in last, so any overlap changes its inode. The check raises RuntimeError. Not taken: a run id in every file (changes the file format).
  - Run log:
    - Kept in memory, not in a staging file: lines from before the staging folders exist are kept, and an early failure creates no folders.
    - The `src` logger is set to INFO for the run only if it is quieter, then restored.
    - `REQUIRED_REPORT_FILES` stays without the log. The log is for people, and older notebook runs have none.
  - `.`/`_` RBP names are refused in `prepare_sequences`, not in `select_source_files`: the limit comes from the output layout.
  - CLAUDE.md is changed only in the line that names the check.
- **Ran:**
  - `ruff check .` and `ruff format --check .`: pass.
  - `pytest`: 295 passed (255 before).
  - `python scripts/prepare_sequences.py --cfg job --resolve`: exit 0, resolved paths.
  - Real run into the scratchpad (`'preprocessing.files=[{rbp: AGGF1}, {rbp: AUH}]'`, test, L201): 10 s, 33,370 sites.
    - Rows, `excluded.parquet` and `summary.csv` (without time and memory) are identical to the 19:28 run.
    - The report log is byte-identical to Hydra's log of the same (new) run folder.
    - Scratchpad `check_by_hand.py`: ALL OK. `genome_check.py`: all windows match GRCh38.
  - Scratchpad battery (`battery.py`, synthetic sets now built by the new code): 154 of 154 results as expected, line for line the same as before the fixes (timings and the check's file name aside).
- **Dropped:** a ValueError for the boolean settings (ruff asked for TypeError).
- **Not done:**
  - `pd.read_parquet` of an RBP folder still does not look at the report (open question).
  - The FileExistsError message still says "of length L" when a custom `paths.rbp_sequences_dir` holds files of another length; it lists the paths, which show it.
  - `check_sequence_set` still does not compare `excluded.parquet` window/length (open question).
  - Notebooks not re-executed; they call `prepare_sequences(cfg)` and `load_sequence_set` without the changed arguments.
  - Nothing committed.

### 2026-12-03 20:01 · Issue
- **Q:** (no new question) Results of the red-team workflow `wf_f6169d9a-253` on the independent check (promised in the 18:33 entry), and the port of the check to the per-RBP layout of 19:28.
- **A:** The red team tested the old-layout check (`check_by_hand.py` v2) through 4 lenses (rows, files, false alarms, independence) with 8 agents, 369 tool calls and 78 min. Each probe was followed by a verifier. 14 findings were confirmed, 9 distinct after merging duplicates, and 1 more was judged real without being in the confirmed list. None of them means a wrong set passed in practice: every missed error needs a hand edit, a re-save or a future pipeline change. All 9 that apply are fixed in the new-layout check, which now replaces the old one (`check_by_hand.py`, `genome_check.py` and `battery.py` in the scratchpad; the old versions are in `old_layout/`). Two findings are about the pipeline itself and are now open questions: a protocol with an underscore gives a wrong cell line, and the validator never compares `window`/`length` in `excluded.parquet`.
- **Findings and what was done** (scratchpad check only; no repo change in this entry):
  - Column types were never compared: `1 == 1.0 == True`, so float or bool versions of int columns passed. Now the Arrow type of each of the 19 columns must be the pipeline's (string or large_string, int64, bool), and the same for the compared columns of `excluded.parquet`.
  - `excluded.parquet`: `window` and `length` were never compared, and extra or missing columns went unnoticed. A stale `excluded.parquet` from an L9 run passed in an L7 set, and the pipeline's own `check_sequence_set` passes it too. Now both columns are part of every compared excluded row, and the file must have exactly the pipeline's 16 columns.
  - `summary.csv` metadata, step checks and duplicate counts, and the SHA-256 and duplicate rows of `sources.csv`, were never checked. Now:
    - cell line, RBP, replicate and split of each row must equal those of its path, and `checks passed` must equal `checks` (with a note when a file ran no step checks);
    - the 6 duplicate counts are recomputed from the rebuilt rows: duplicate observations (rows, site_ids), shared genomic sites (rows, conflicting labels) and identical windows (rows, conflicting labels). They follow the definitions in `src/data/identifiers.py`, written again, and match on the real set (e.g. AUH K562: 28 shared-site rows, 64 identical-window rows);
    - each source must appear once in `sources.csv`, with the size and SHA-256 it has now.
  - File order for `max_files` sorted replicates by file name (`rep10` < `rep2`), unlike the pipeline. Fixed before the results came: sorted by cell line, RBP and replicate number.
  - False alarms for correct sets in other folders (custom `paths.*`, a symlink). The folder check now passes for the default names, or for the folders `config.yaml` says the run wrote to. Anything else is a note, unless the names look like a set of another length or split.
  - A folder argument containing `=` was read as a Hydra override and crashed. Now any existing folder is taken as a folder.
  - A cell line listed twice, together with `max_files`, gave a false alarm (the check counted its files twice; the pipeline does not). Now cell lines are deduplicated.
  - The override form crashed against the 19:00 config (`paths.sequence_set_dir` removed). The new check uses `paths.rbp_sequences_dir` and `paths.sequence_report_dir`.
  - A protocol with an underscore gives a wrong cell line, in the pipeline and in the check: `DATASET_RE` (`src/data/discover.py:21`) splits `PAR_CLIP_K562` into protocol `PAR` and cell line `CLIP_K562`. Today's data (eCLIP, iCLIP) is not affected. The check now takes the cell line from the folder minus `<data.protocol>_` of `config.yaml`, so it flags such a set (probe: the pipeline wrote `CLIP_K562`, the check exits 1). The pipeline is not changed: added to Open questions.
  - Hardening, from findings the verifiers judged not to be real problems:
    - rows are counted from the data, not from the Parquet footer, and read without pandas metadata (a crafted footer or metadata could hide or rename rows);
    - a source whose modification time changed but whose bytes did not is a note, not a FAIL;
    - a missing source file is a FAIL, not a traceback, and an unreadable RBP file is a FAIL;
    - a non-boolean `is_crosslinked` in a source fails explicitly;
    - any crash exits with 3, so it can never look like "differences found" (1).
  - Not changed (verifier: not a problem):
    - Overrides given to the check only locate the set; its settings come from `config.yaml` (by design, 18:33).
    - A set fails once new source files appear in `clip_dir` (it is then out of date).
    - `docs/DATA.md` ("Things to handle in preprocessing") suggests genome flanks at gene ends, while the pipeline shifts windows inward, as the user chose on 2026-12-01. This was added to the shifted-windows open question.
- **Ran:**
  - New check on the real 2-RBP set: ALL OK, 3 s.
  - Battery (`battery.py`, 154 results, all as expected):
    - 12 controls pass;
    - 70 of 70 mutations caught on synthetic L7, and 63 of 63 applicable on the real set (7 do not apply). 18 mutations are new: 7 type changes, a corrupt RBP file, 3 `excluded.parquet` changes, 5 `summary.csv` changes and 2 `sources.csv` changes;
    - 7 new controls pass: a folder path with `=`, custom output folders (3 ways of calling), a report folder reached through a symlink, a cell line listed twice with `max_files=2`, and a source with only a new modification time;
    - 2 probes exit 1 as expected: the `PAR_CLIP` cell line, and a source deleted after the run.
  - Exit paths: an old-layout folder exits 2 with a message; a corrupt `summary.csv` exits 3 ("THE CHECK CRASHED ... not a verdict on the set").
- **Not done:** the pipeline's own validator (`check_sequence_set`) still does not compare `excluded.parquet`'s `window`/`length` or columns, or the duplicate counts of `summary.csv`. Added to Open questions; no repo code changed for the red team's findings.

### 2026-12-03 19:28 · Change
- **Q:** "ok now instead of ourputting all I want it to output sequences/L_201/{RBP}/" (one folder per RBP instead of one `sequences.parquet` for all RBPs).
- **A:** Done. One run (one length, one split) now writes one file per RBP, `<root>/sequences/L201/<RBP>/<split>.parquet`. It holds that RBP's sites from every selected cell line and replicate, one row group per source file. The other splits of the same length sit next to it (`AUH/train.parquet`, `AUH/test.parquet`). The run's records moved out of the data folder to `<root>/sequences/reports/L201/<split>/`: `summary.csv`, `excluded.parquet`, `sources.csv`, `config.yaml` and `prepare_sequences.log`. Asked the user two questions: they chose `<split>.parquet` per RBP (over one file per RBP with all splits, or a folder per split) and the folder name `L201` (current style, over `L_201`). Verified on a real run (2 RBPs, 4 files) with the pipeline's own checks, the independent rebuild and the genome check. Old-layout sets (`L201/test/sequences.parquet`, e.g. the user's `/storage/scratch/dbmr_luisierlab/ag26j014/try/`) are not read by the new code. Nothing committed.
- **Changes:**
  - `conf/paths/default.yaml` (changed): `sequence_set_dir` (`<sequences_dir>/L<length>/<split>`) is replaced by `rbp_sequences_dir: ${paths.sequences_dir}/L${data.length}` and `sequence_report_dir: ${paths.sequences_dir}/reports/L${data.length}/${data.split}`. Why: the data and the records of a run now live in different folders.
  - `src/data/sequence_set.py` (rewritten). Why: it names the files of a set and loads one.
    - Adds the file-name constants (`REPORT_FILES`, `REQUIRED_REPORT_FILES`), `rbp_file(rbp_dir, rbp, split)` and `rbp_files(rbp_dir, split)` (the `<RBP>/<split>.parquet` that exist, skipping folders starting with `.` or `_`, as pyarrow does).
    - `load_sequence_set(rbp_dir, report_dir, columns, load_sites, rbps=None)` takes the RBPs and the split from `summary.csv`, so files of other runs are never read. It raises if a record or an RBP file is missing. `rbps=` loads a subset.
    - `SequenceSet` gains `split` and `files` (RBP -> path).
  - `src/data/pipeline.py` (changed): `write_site_tables` writes one Parquet file per RBP and split. Files are processed in a stable sort by RBP, so only one writer is open at a time. It logs "wrote AUH/test.parquet: N sites from K files".
  - `src/data/checks.py` (changed): `check_sequences_file` became `check_sequence_files(files, summary, length)`, which takes RBP -> path. New checks: "one file per RBP of the summary" and "RBP of every row = the RBP of its file". The other checks run over all files; `site_id` must be unique across them.
  - `src/data/prepare.py` (changed):
    - `select_source_files` takes the first `max_files` in discovery order, then groups the files by RBP (stable sort).
    - New `existing_outputs`: without `overwrite`, any `<RBP>/<split>.parquet` of the length or any record blocks a run.
    - Two staging folders, each next to its destination: `<rbp_sequences_dir>/.<split>.staging-<pid>` for the RBP files and `reports/L<length>/.<split>.staging-<pid>` for the report. Readers skip both: the names start with `.`. Why two (a fix made during this request): the first version staged everything next to the report. With `paths.rbp_sequences_dir` and `paths.sequence_report_dir` on different file systems (tried: `/tmp` and `/storage/scratch`), publishing then failed after validation with `OSError: [Errno 18] Invalid cross-device link`, and on an overwrite only after the old report had been deleted. The new test `test_outputs_are_staged_next_to_their_destination` fails on that first version and passes now.
    - Publishing: the old report is removed first (`config.yaml` first of all), then the RBP files move in, then the `<split>.parquet` of RBPs not in this run are deleted. The new report moves in last, with `config.yaml` last of all.
    - `PreparedSequences` now has `rbp_dir`, `report_dir` and `files`.
  - `src/data/validation.py` (changed): `check_sequence_set(rbp_dir, report_dir, expected_paths, length, ...)` takes the split from `config.yaml`. New checks: "summary: every file of the split in config.yaml" and "no RBP file of this split outside the set". The dataset checks are now prefixed `dataset:`.
  - `src/data/__init__.py` (changed): exports `check_sequence_files`, `existing_outputs`, `REPORT_FILES`, `rbp_file` and `rbp_files`; `OUTPUT_FILES` and `check_sequences_file` are gone.
  - Docs to match the new layout:
    - `README.md`: layout tree, file table, overwrite rule, validation example.
    - `CLAUDE.md` (path keys), `conf/prepare.yaml` (header; `overwrite` comment: replaces the whole split).
    - `scripts/prepare_sequences.py` docstring; `scripts/slurm/prepare_sequences.sbatch` header (also fixes "all training files" and "default 101").
    - `src/analysis/sequences.py` docstring.
  - Tests:
    - `tests/test_config.py`: the new keys.
    - `tests/test_prepare_sequences.py` (rewritten), new tests:
      - one file per RBP with all its experiments;
      - RBP files without a report still block a run;
      - splits sit next to each other;
      - an overwrite replaces the whole split;
      - files are grouped by RBP after `max_files`;
      - every move stays next to its destination (the fix above).
    - `tests/test_validation.py`, new tests: a stray RBP file, a missing RBP file, rows in the wrong RBP file, a summary of another split; the loader's `rbps=`.
    - `tests/test_checks.py`: renamed tests, an RBP mapping and an empty mapping.
    - `tests/test_pipeline.py`: one file per RBP, and splits kept apart.
  - `notebooks/sequence_analysis.ipynb` (untracked; cells 0, 1, 3, 4, 5, 7) and `notebooks/sequence_pipeline.ipynb` (untracked; cells 49-51) now use `rbp_dir`/`report_dir`, the new `load_sequence_set`/`check_sequence_set` calls and `prepared.files`/`report_dir`; the old module name `src/data/prepare_sequences.py` in the text is now `prepare.py`. Outputs of the edited code cells are cleared.
  - Scratchpad (`/tmp/claude-150305/s/552466682656/scratchpad/`, not the repo): `check_by_hand_new.py`, `genome_check_new.py` and `battery_new.py` are the new-layout versions of the three checks. They will replace the old files once the red-team run on the old check has finished (done at 20:01: now `check_by_hand.py`, `genome_check.py` and `battery.py`; the old ones are in `old_layout/`). `check_by_hand_new.py` takes the report folder, optionally followed by the RBP folder, or the prepare overrides. Without an RBP folder it uses `<sequences_dir>/L<length>` next to `reports/`, or else the `paths.rbp_sequences_dir` saved in `config.yaml`.
- **Choices:**
  - Key names `rbp_sequences_dir` and `sequence_report_dir`. Why: each says what the folder holds. Not taken: keeping `sequence_set_dir` with a new meaning, which would have silently changed old code and notebooks.
  - An overwrite replaces the whole split: it also deletes the `<split>.parquet` of RBPs that the new run does not include. RBP folders are never removed, since they hold other splits. Why: otherwise a quick rerun with fewer RBPs leaves `L201/*/test.parquet` mixing two runs, with no report that describes them all. Not taken: replacing only the RBPs of the new run, which would allow building a split piece by piece.
  - `config.yaml` is moved in last and the old report is removed first. Why: a report without `config.yaml` marks an unfinished publish, and the loaders refuse it. This also resolves the open question about an old `prepare_sequences.log` surviving an overwrite (removed from Open questions) and narrows the question about one-at-a-time moves (updated there).
  - `max_files` is applied before grouping by RBP. Why: it keeps meaning "the first N discovered files". Not taken: grouping first, which would change which files a quick run takes.
  - Each staging folder sits next to its destination, and starts with `.`. Why: moves never cross file systems, and readers of `L201/` see only RBP data. Not taken: refusing to run when the two folders are on different file systems.
  - `rbps=` in `load_sequence_set`, not asked for. Why: with one file per RBP, loading a few RBPs is cheap.
  - Cleared the outputs of the edited notebook cells, since they came from the old code and the old set. Not taken: keeping outputs that no longer match their code.
- **Ran:**
  - `ruff check .`, `ruff format --check .`: pass. `pytest`: 255 passed (244 before, 11 new). `python scripts/prepare_sequences.py --cfg job` shows the new keys.
  - Across file systems (RBP folder on `/storage/scratch/dbmr_luisierlab/ag26j014/claude-xdev-test`, report in the scratchpad, synthetic inputs): the first version failed with EXDEV as described above. After the fix, a run and then an overwrite with QKI only both publish; the overwrite deletes `AUH/train.parquet`. The test folder was removed afterwards.
  - Real run on the login node: `pixi run python scripts/prepare_sequences.py 'preprocessing.files=[{rbp: AGGF1},{rbp: AUH}]' paths.sequences_dir=<scratchpad>/rbp-run/sequences hydra.run.dir=<scratchpad>/rbp-run/hydra` (defaults: test, L=201, rep1). Result: 4 files (HepG2 + K562); `AGGF1/test.parquet` has 14,074 sites from 2 files and `AUH/test.parquet` 19,296 from 2. All validation checks PASS; 9 s.
  - Independent rebuild (`check_by_hand_new.py`, no `src.data` code): ALL OK. All 19 columns of the 33,370 rows were rebuilt from the sources and are identical; 3 s. With an old-layout folder, a folder that is not a report and a missing set, it exits 2 with a message instead.
  - Genome check (`genome_check_new.py`): 33,370 of 33,370 windows equal GRCh38.p14 (16,832 on +, 16,538 on −). The site base and `end_col = start_col + 1` match everywhere; 5 windows contain N. 13.6 s, 1.05 GB peak. A base flipped in a copy was caught (exit 1).
  - Battery (`battery_new.py`):
    - 11 of 11 controls pass. Two are new: L7 train and val side by side, and L13 val overwritten with K562 QKI only, which deletes the stale `AUH/val.parquet`.
    - Mutations: 52 of 52 caught on synthetic L7, and 46 of 46 applicable on the real set (6 do not apply: no excluded sites, no other split).
    - The 10 new layout mutations: a stray RBP file (2 kinds), a missing RBP file, an RBP file in a hidden folder, an empty file, rows moved or copied into another RBP's file, a file of another split, and a whole RBP gone.
    - Rerun after the staging fix: the same result, 110 of 110.
  - Notebooks, run outside Jupyter (scratchpad `run_cells.py`, `run_step9.py`):
    - All code cells of `sequence_analysis.ipynb` ran against the real 2-RBP set, with `load_config` overrides in place of the defaults: no failures, 35 of 35 `check_sequence_set` checks pass.
    - Cells 50-51 of `sequence_pipeline.ipynb` ran with a stand-in for the Step 8 `batch` (the same two files, test split). `data.replicates=[1,2]` was needed (open question 15:59). Result: one RBP file, 20 of 20 checks, written rows = Step 8 result.
- **Not done:**
  - No commit (not asked).
  - Notebooks not re-executed in Jupyter: there is no full set on disk, and Step 8 peaks at ~10 GB.
  - Old-layout sets are not converted. Rerun step 2 into an empty `paths.sequences_dir`. An old `L201/test/` folder left next to the RBP folders makes `pd.read_parquet("<root>/sequences/L201")` fail (`ArrowInvalid` on its `config.yaml`; tried on a copy). Without it, that call reads all 33,370 rows of the run.
  - The checks are not added to `src/` or `scripts/`.
  - The red-team results on the old check are still pending.
  - Review workflow `wf_aeb1a490-810` was still running at the time of writing; results in the next entry. It has 4 independent reviewers of the uncommitted diff (publishing and writing; readers and validators; docs; test gaps by mutation testing on a copy), each followed by a skeptical verifier.

### 2026-12-03 18:33 · Issue
- **Q:** (pasted terminal output) `pixi run python .../scratchpad/check_by_hand.py paths.sequences_dir=/storage/scratch/dbmr_luisierlab/$USER/try` failed with `FileNotFoundError: /storage/scratch/dbmr_luisierlab/ag26j014/try/L201/test/sequences.parquet`.
- **A:** The commands ran in the wrong order: the check (step 3) ran before the prepare run (step 2) had written the set. The user's prepare run (`preprocessing.max_files=2 paths.sequences_dir=/storage/scratch/dbmr_luisierlab/ag26j014/try`, run folder `try/run`) started 18:11:55 and finished 18:12:01 with all checks PASS (5 source, 56/56 step checks per file, 18 dataset checks; HepG2 AGGF1 + AUH rep1 test, 14,566 sites). The same check command afterwards: ALL OK. The check now explains a missing set or a run still in progress instead of printing a traceback.
- **Changes** (scratchpad `/tmp/claude-150305/s/552466682656/scratchpad/` only, nothing in the repo):
  - `check_by_hand.py` (rewritten). Why: rereading it while debugging showed five holes that would let a wrong set pass. (1) It filtered output rows using the pipeline's own `summary.csv` metadata, so a consistently wrong cell line would pass. (2) It compared 6 of the 19 columns. (3) It never checked that every output row belongs to a processed file. (4) It compared excluded sites by count only. (5) It took the file list from `summary.csv`. New version:
    - Rebuilds all 19 columns; `site_id` and `seq_id` are rebuilt from the formula documented in `src/data/identifiers.py`.
    - Takes cell line, RBP, replicate and split from the source path.
    - Requires every row of `sequences.parquet` and `excluded.parquet` to come from a processed file.
    - Re-derives the expected file list from the set's `config.yaml` (protocol, cell lines, replicates, `preprocessing.files`, `max_files`, sorted like discovery).
    - Checks the `summary.csv` counts, `sources.csv` (paths, size, mtime), the folder name and the column order.
    - Exit codes: 0 OK, 1 differences, 2 no finished set. It prints "a prepare run is still writing this set" when a `.<split>.staging-*` folder exists.
    - Accepts the set folder or the prepare overrides. Settings come from the set's `config.yaml`, so `max_files` need not be repeated.
    - Still imports no `src.data` code.
  - `battery.py` (new): controls and mutations for the check.
  - `genome_check.py` (new): compares every output window with GRCh38.p14, the FASTA rbpkit used (from `rep1_report.json`), through its `.fai` index.
- **Choices:**
  - The check reads its settings from the set's `config.yaml`, not from the command line. Why: the user ran it without `preprocessing.max_files=2`, which would have made the file-list check fail.
  - The genome check uses its own `.fai` reader. Why: pyfaidx, pysam and Biopython are not in the env, and adding a dependency for a scratch check was not worth it.
  - It reads each chromosome once instead of seeking once per window. Why: the first version took 50 s for 14,566 windows and its time grows with the number of rows (about 1M in a full test set).
- **Ran:**
  - The user's exact command after 18:12:01: old version ALL OK; new version ALL OK (2 files, 14,566 rows, 0 excluded sites, 4 s).
  - Missing folder: exit 2 with the "run step 2 first" message.
  - Battery controls, made with the real pipeline from synthetic sources: 8 of 8 sets pass (L7 with excluded sites and shifted windows, L5, L3 test, L9 with a selector, L11 with `max_files=3`, L13 with one cell line and rep1, L21 with every site excluded, L1).
  - Battery mutations: 43 of 43 damaged copies caught on synthetic L7, and 38 of 38 on the real 2-file set (the 5 excluded-site mutations do not apply: no excluded sites there).
  - Genome check on the user's set: 14,566 of 14,566 windows equal the genome (7,702 on +, 6,864 on −), the site base matches everywhere, `end_col = start_col + 1` everywhere, 5 windows contain N. 37 s, 0.96 GB peak. 3 negative controls caught.
  - Red-team workflow `wf_f6169d9a-253` (4 independent probes, each followed by a verifier) was still running at the time of writing; results in the next entry.
- **Not done:** the checks were not added to `src/` or `scripts/` (not asked; offered again). The full 140-file test set was not built or checked.

### 2026-12-03 18:09 · Question
- **Q:** "how do i test if prepare_sequences.py gives the correct thing".
- **A:** Three levels, all run now on the current defaults (test split, L=201, rep1). (1) `pixi run pytest`: synthetic split files with known answers (`tests/helpers.py`); proves the code matches its spec. (2) A small real run, `preprocessing.max_files=2` with `paths.sequences_dir` and `hydra.run.dir` pointed at a scratch folder: the run checks itself (5 source checks, 56 step checks per file, 18 dataset checks) and writes nothing unless all pass; read `prepare_sequences.log` for `FAIL`. (3) An independent rebuild: for every source site, cut the window by hand from `seq_col` (start = `min(max(pos - W, 0), len(seq) - L)`, `clip_index = pos - start`, genes shorter than L excluded) with plain pandas and no pipeline code, then compare the multiset of (gene_id, pos_col, start_col, is_crosslinked, seq, clip_index) with `sequences.parquet`, plus `label = is_crosslinked` and the excluded count per file. Level 3 is the one that tests "what I want" and not "what the code says". Afterwards, for a full set: `check_sequence_set` and, across lengths, `check_across_lengths` (`src/data/validation.py`).
- **Ran:**
  - `pixi run pytest`: 244 passed (84 s).
  - `python scripts/prepare_sequences.py preprocessing.max_files=2` into the scratchpad: HepG2 AGGF1 + AUH rep1 test, 14,566 sites, 56/56 step checks per file, 5/5 source and 18/18 dataset checks PASS, 6 s, peak 1.5 GB.
  - Independent rebuild (scratchpad `check_by_hand.py`): AGGF1 6,668/6,668 and AUH 7,898/7,898 sites identical, labels OK, 0 excluded = 0 too-short genes. ALL OK.
  - Negative control: changed one base next to the site in one output row of a copy; the rebuild reported DIFFERENT for that file and showed the two windows. So the check can fail.
- **Choices:** ran on the login node (two ~28 MB test files, 1.5 GB peak). Outputs in the session scratchpad (`/tmp/claude-150305/s/552466682656/scratchpad/`, temporary), not in the shared `sequences/` or repo `outputs/`. The rebuild compares every row, not a sample. Why: test files are small, so a full comparison is cheap. It uses `load_config` only to resolve paths.
- **Issue:** `<root>/sequences/` is empty (folder modified 17:53). At 17:35 it held the L=101 training set (made 2026-12-01, job 24227220). Not removed by Claude in this session; added to open questions.
- **Not done:** the rebuild script was not added to `src/` (not asked); offered as a post-hoc source check (see the open question on `check_sequence_set`).

### 2026-12-03 18:02 · Question
- **Q:** "so where are the new columns added for RBP and label and rep and such .."
- **A:** All in `process_file` (`src/data/pipeline.py`), one function per step, each with `DataFrame.assign`: step 3 `add_windows` (`pipeline.py:130`, `src/data/windows.py:148-153`) adds `seq`, `clip_index` (lists per gene row), `window`, `length`; step 4 `explode_windows` (`pipeline.py:134`) adds no column, turns the lists into one row per site (this is where each site gets its own `RBP`, `pos_col`, `is_crosslinked`, `seq`, ...); step 5 `add_binary_label` (`pipeline.py:139`, `src/data/labels.py:36`) adds `label` = `is_crosslinked` as int64 0/1; step 6 `add_experiment_metadata` (`pipeline.py:142`, `src/data/metadata.py:61-67`) adds `cell_line`, `replicate`, `split` from the path (`parse_split_path`) and checks `RBP` against the folder name; step 7 `add_identifiers` (`pipeline.py:145`, `src/data/identifiers.py:178-186`) adds `site_id` (SHA-256 of `gene_id`, `pos_col`, `chrom_col`, `start_col`, `end_col`, `strand_col`, `RBP`, `cell_line`, `replicate`, `split`) and `seq_id` = `site_id` + `_L<length>`. `RBP` itself is not added: it is an rbpkit column (see 17:56). Net: 10 columns after step 2 -> 19 at the end (`seq_col` dropped in step 4).
- **Ran:** grep and read of the `assign` lines in `windows.py`, `labels.py`, `metadata.py`, `identifiers.py`. No code changed.

### 2026-12-03 18:00 · Question
- **Q:** "where is this function called: clean_gene_rows".
- **A:** Pipeline: one place, `process_file` (`src/data/pipeline.py:120`, step 2, with `drop_columns` = `cfg.preprocessing.drop_columns` passed down from `prepare_sequences` -> `write_site_tables` -> `iter_process_files`). Otherwise: exported in `src/data/__init__.py`; called in `notebooks/sequence_pipeline.ipynb` (untracked); tests `tests/test_data.py` (3 tests of the function itself), `tests/test_checks.py:58` (builds input for `check_clean_rows`), `tests/test_pipeline.py:122`. It calls `drop_rows_without_sites` (which calls `check_sites_aligned`) and then drops the columns.
- **Ran:** grep for `clean_gene_rows` in `src/`, `scripts/`, `tests/`, `notebooks/`. No code changed.

### 2026-12-03 17:58 · Question
- **Q:** "do you first remove the unnecessary columns and then explode?"
- **A:** Yes, in two drops, both before the explode. Order in `process_file`: load (15 columns) -> step 2 `clean_gene_rows` (`src/data/pipeline.py:120`) drops empty rows and the 5 `preprocessing.drop_columns` (`full_`, `utr3_`, `utr5_`, `exon_`, `intron_coordinates`) -> 10 columns -> step 3 `add_windows` (`pipeline.py:130`) cuts `seq` and `clip_index` per site from `seq_col` and adds `window`, `length` -> 14 columns -> step 4 `explode_windows` (`pipeline.py:134`) drops `seq_col` (`src/data/windows.py:207`) and only then explodes (`windows.py:208`) -> 13 columns. `seq_col` has to stay until step 3 (the windows are cut from it) and must go before the explode, or the whole gene sequence would be copied onto every site (~15 GB for one train file, per the `explode_sites` docstring). On `eCLIP_HepG2/AUH/rep1_test.parquet`: 2,386 rows x 15 -> 1,724 x 10 -> 1,724 x 14 -> 7,898 sites x 13; mean `seq_col` 97,698 nt per gene row vs 201 nt per window.
- **Ran:** `pixi run python` running `load_split`, `clean_gene_rows`, `add_windows`, `explode_windows` on that file and printing shapes and columns. No code changed.

### 2026-12-03 17:57 · Question
- **Q:** "when you explode did you check to remove if when you explode you get no values".
- **A:** Yes, twice, and it is checked. pandas `explode` turns an empty list into one row of NaN; the pipeline removes empty rows before that can happen. (1) Step 2 `clean_gene_rows` -> `drop_rows_without_sites` (`src/data/sites.py:66-89`): checks that all 8 site lists of a row have the same length (`ValueError` otherwise; a missing value counts as an empty list) and drops rows with 0 sites; reported as `rows without sites (removed)` in `summary.csv` (HepG2 AGGF1 rep1 train: 7,756 of 20,056). Checked by `check_clean_rows`: "no row with empty pos_col", "removed rows = rows with empty pos_col", "site lists aligned in every row". (2) `explode_sites` (`sites.py:158`) calls `drop_rows_without_sites` again right before `rows.explode(...)`, so it is safe on its own. After exploding, `check_window_sites` checks "sites + invalid = sum of pos_col lengths" (no extra NaN rows) and "every site equals its list entries"; sites with no window (gene shorter than `length`, `seq` None) are split off into `excluded.parquet`, not kept as NaN. Last guards: the Parquet schema is non-null (writing fails on a missing value) and `check_sequences_file` "no missing values". Tests: `tests/test_data.py` `test_drop_rows_without_sites`, `test_explode_sites_missing_lists_count_as_empty`.
- **Ran:** read `src/data/sites.py`, `explode_windows` in `src/data/windows.py`, check names in `src/data/checks.py`; `pixi run python` demo on a 2-row table (one empty list): plain `df.explode` gives a NaN row, `explode_sites` does not. No code changed.

### 2026-12-03 17:56 · Question
- **Q:** "where does it add a column of rbp and add the name of the rbp".
- **A:** Nowhere: the `RBP` column comes from rbpkit. In each source file it is a list column, one entry per site, aligned with `pos_col`, `is_crosslinked`, etc. (e.g. `eCLIP_HepG2/AUH/rep1_test.parquet`: `['AUH', 'AUH', ...]`, only value `AUH`). Step 4 (`explode_windows` -> `explode_sites`, `src/data/sites.py:159`, `RBP` in `SITE_LIST_COLS` at line 23) turns each list entry into one site row, so each row gets its `RBP` string there. Step 6 `add_experiment_metadata` (`src/data/metadata.py:50-60`) only checks it: every site's `RBP` must equal the protein folder name of the path (from `parse_split_path`), else `ValueError`; it is not overwritten. The same check is repeated as "RBP = protein folder of the path" in `check_experiment_metadata` (`src/data/checks.py:325`). Step 6 does add `cell_line`, `replicate`, `split` from the path (`metadata.py:61-67`). The lowercase `rbp` in the discovery table and `summary.csv` is the folder name.
- **Ran:** `pixi run python` reading `gene_id`, `pos_col`, `RBP`, `is_crosslinked` of `eCLIP_HepG2/AUH/rep1_test.parquet`: `RBP` is `large_list<large_string>`, distinct values `['AUH']`. First attempt with `pc.unique` on the list column failed (no kernel for lists); flattened first. Read `metadata.py`, `sites.py`. No code changed.

### 2026-12-03 17:47 · Question
- **Q:** "ok with our current config show where it iterates through each protein, show which proteins and what function does this".
- **A:** The loop is over files, not proteins: one file = one protein x cell line x replicate x split. Chain: `prepare_sequences` (`src/data/prepare.py:220`) -> `write_site_tables` (`src/data/pipeline.py:318`, loop at 360: write each file's sites as one row group) -> `iter_process_files` (`pipeline.py:187`, the actual `for path in paths:` at 217, wraps each call in `profile` for time and memory) -> `process_file` (`pipeline.py:77`, steps 1-7 on one file: parse the path, load, clean, windows, explode, label, metadata, IDs, checks). With the current config (eCLIP, HepG2 + K562, rep1, test): 140 iterations, HepG2 63 then K562 77, alphabetical within each; 98 distinct proteins, 42 in both cell lines (processed once per cell line), 21 HepG2-only, 35 K562-only. Listed all proteins per cell line.
- **Ran:** `pixi run python` with `select_source_files(load_config('prepare'))`: 140 files, 98 proteins, lists as above. Read `process_file` and `iter_process_files`. No code changed.

### 2026-12-03 17:35 · Question
- **Q:** "how does sequences .parquet output and summary.csf" (what the two outputs look like).
- **A:** Shown on the only full set on disk, `<root>/sequences/L101/train` (made 2026-12-01). `sequences.parquet`: 18,740,250 rows, 19 non-null columns, 279 row groups (one per source file). One row per site: rbpkit site fields (`gene_id`, `pos_col`, `chrom_col`, `start_col`, `end_col`, `strand_col`, `region_col`, `RBP`, `is_crosslinked`), the window (`seq`, 101 nt; `clip_index`, the site's position in `seq`, 50 unless the site is near a gene end; `window` 50; `length` 101), `label` (0/1 = `is_crosslinked`), file metadata (`cell_line`, `replicate`, `split`) and IDs (`site_id`, a SHA-256 of gene, positions, coordinates, strand, RBP, cell line, replicate, split; `seq_id` = `site_id` + `_L101`). `summary.csv`: 279 rows x 24 columns, one row per source file: `path`, `cell_line`, `rbp`, `replicate`, `split`, row/site counts through the steps (`input rows` 20,056 -> `rows with sites` 12,300 -> `sites` 50,424 -> `final sites` 50,424 for HepG2 AGGF1 rep1), `positives`/`negatives` (25,212 each), the reported-not-removed counts (`shifted windows`, duplicates, shared genomic sites, identical windows, with conflicting-label counts), `checks passed`/`checks` (56/56), `seconds`, `peak_gb`.
- **Ran:** `pixi run python` reading the Parquet schema and footer, the first 3 rows of row group 0, and `summary.csv` head of `<root>/sequences/L101/train`. Read `SITE_ID_FIELDS` in `src/data/identifiers.py`. No code changed.

### 2026-12-03 17:32 · Question
- **Q:** "what does this do:" (pasted `src/data/prepare.py` 210-255: the staging folder, fingerprints, `write_site_tables`, `check_sequences_file`, `check_files_unchanged`, `os.replace`, `finally`, final log and return).
- **A:** Builds the whole dataset in a hidden temporary folder next to the output (`<root>/sequences/L201/.test.staging-<pid>`) and moves it into `paths.sequence_set_dir` only if every check passes; on any error the `finally` deletes the temporary folder, so a failed run leaves the output folder as it was. Inside: fingerprint the sources -> `sources.csv`; process every file into `sequences.parquet` + `excluded.parquet`, one `summary.csv` row per file; validate the written `sequences.parquet` against the summary (`check_sequences_file`: schema, row and positive counts per file, per-file step checks, no missing values, unique `site_id`, `seq_id`, `length`, `window`, seq length and letters, `clip_index` range, label) plus fingerprint again and compare (sources unchanged); log each check PASS/FAIL; `require_checks` raises on any failure; write `config.yaml`; move the 5 files into place with `os.replace`. After the `try`: log total sites, files, time and peak memory, copy the run log as `prepare_sequences.log`, return `PreparedSequences`. Pointed to the three known gaps already in Open questions: moves are one file at a time (a crash mid-move on overwrite mixes old and new); a SLURM kill skips `finally` and leaves the staging folder; an overwrite without `log_file` keeps an old log.
- **Ran:** read the check names of `check_sequences_file` (`src/data/checks.py`). No code changed.

### 2026-12-03 17:25 · Question
- **Q:** "what does this do: readiness = check_source_files(files["path"])" (`src/data/prepare.py:205`).
- **A:** A quick check, before any processing, that every selected file can be processed. For each path it reads only the Parquet footer (schema and row count, not the data) and returns a dict of 5 named checks -> True/False: at least one file; every file exists; every file opens as Parquet; every file has exactly the 15 rbpkit columns (`RBPKIT_COLUMNS` in `src/data/clip.py`, any order, no extra or missing); every file has rows. Each check covers all files at once, so a failure says which check failed, not which file. The next lines log each as PASS/FAIL and `require_checks` raises `ValueError` listing the failed ones, so the run stops before the staging folder, fingerprints or processing. On the 140 real files: all 5 True, 4.3 s.
- **Ran:** `pixi run python -c "...check_source_files(files['path'])..."` on the 140 files from `select_source_files(load_config('prepare'))`: 5/5 True in 4.3 s. Read `check_source_files`, `require_checks`, `RBPKIT_COLUMNS`. No code changed.

### 2026-12-03 17:22 · Question
- **Q:** "and what does it do with each of these" (`files` and `issues` from `select_source_files(cfg)` in `prepare_sequences`).
- **A:** `issues`: each row becomes one `log.warning` line ("discovery: unexpected rep2_test.parquet in eCLIP_HepG2/AGGF1: ..."), nothing else; the run never stops on them. They are not written to their own file: they end up in `prepare_sequences.log` (copied next to the outputs when the script passes `log_file`, which `scripts/prepare_sequences.py` does) and in the returned `PreparedSequences.issues`. `files`: raises if empty; logs the RBP count per cell line; then only `files["path"]` is used, in five places: (1) `check_source_files` reads each Parquet footer (exists, opens, exactly the rbpkit columns, has rows) and stops the run before any processing if one fails; (2) `file_fingerprints` (size, mtime, SHA-256) -> `sources.csv`; (3) `write_site_tables` processes the files one at a time in table order, appends each file's sites to `sequences.parquet` as one row group, collects `excluded.parquet` and one `summary.csv` row per file; (4) `file_fingerprints` again after processing, compared by `check_files_unchanged` (part of the final validation); (5) nothing is moved into `paths.sequence_set_dir` unless all checks pass. The other columns (`cell_line`, `rbp`, `replicate`, `split`, `dataset`) are used only for the log line; `process_file` re-reads the same metadata from each path with `parse_split_path`.
- **Ran:** read `src/data/prepare.py` 186-240, `src/data/validation.py` `check_source_files`, `src/data/pipeline.py` `write_site_tables` and `file_fingerprints`, `src/data/checks.py` `check_files_unchanged`, grep of `scripts/prepare_sequences.py` for `log_file`. No code changed.

### 2026-12-03 17:19 · Question
- **Q:** "so what does it return" (`select_source_files(cfg)`).
- **A:** A tuple of two pandas DataFrames. `files` (140 x 6 with the current defaults): one row per file the run will process, columns `cell_line`, `rbp`, `replicate`, `split`, `dataset`, `path` (absolute `Path` to `rep1_test.parquet`), e.g. `HepG2, AGGF1, 1, test, eCLIP_HepG2, .../eCLIP_HepG2/AGGF1/rep1_test.parquet`. `issues` (418 x 5): `kind`, `dataset`, `rbp`, `item`, `detail`; all 418 are "unexpected": 1 `iCLIP` folder ("folder not in configured datasets") and 417 rep2 files ("replicate or split not configured"). No "missing" rows.
- **Ran:** `pixi run python -c "...select_source_files(load_config('prepare'))..."` on the real `clip_dir`: shapes and first rows as above. No code changed.

### 2026-12-03 17:17 · Question
- **Q:** "what does this do: files, issues = select_source_files(cfg)" (`src/data/prepare.py:186`).
- **A:** It works out which rbpkit split files the run will process, from paths only (no file is opened). Steps: `dataset_dirs` builds the folder names `eCLIP_HepG2`, `eCLIP_K562`; `discover_split_files` walks `<clip_dir>/<dataset>/<RBP>/rep<N>_<split>.parquet`, keeps the files whose replicate and split are configured, and records gaps and extras; `select_files` keeps only `data.split` and, if `preprocessing.files` is set, the files that match a selector; `preprocessing.max_files` then cuts the list. `files` has one row per file (`cell_line`, `rbp`, `replicate`, `split`, `dataset`, `path`); `issues` has one row per "missing" or "unexpected" item (`kind`, `dataset`, `rbp`, `item`, `detail`). `prepare_sequences` logs the issues as warnings without stopping, raises if `files` is empty, and from then on uses `files["path"]`. With the current defaults this gives 140 files and 418 "unexpected" issues (rep2 files and the `iCLIP/` folder), the numbers measured at 15:59. It is its own function so tests and notebooks can list a run's files without running it.
- **Ran:** read `src/data/prepare.py`, `src/data/discover.py`, `conf/data/default.yaml`, `conf/prepare.yaml`. No code changed.

### 2026-12-03 17:15 · Question
- **Q:** "did you run" unit / integration / end-to-end tests (table: `window_radius(101)` returns 50; `select_source_files()` discovers and filters the right files; `prepare_sequences()` makes a correct, usable dataset); "in the sense did you run these different tests".
- **A:** Unit: yes. `pytest` (244 passed, 17:01) includes `tests/test_windows.py::test_window_radius` with `(101, 50)` among its cases, plus the other step-level tests. Integration: yes, twice. On synthetic files in `pytest` (`test_select_source_files_matches_the_run`, `test_file_selection`, `test_discovers_every_train_file`, ...). On the real `clip_dir` at 15:59 (dry selection: 140 test rep1 files, HepG2 63 RBPs, K562 77). End-to-end: partly. On synthetic data in `pytest` (`test_writes_validated_outputs`, the CLI single run and multirun). On real data: a 2-file run of `scripts/prepare_sequences.py` (HepG2 AGGF1 and AUH rep1 test, L=201) with all built-in checks passing, plus the independent spot check (522/522 rows match the source). Now also `check_sequence_set` on that output (31/31 passed) and `load_sequence_set` (loads). Not done: the full 140-file run, and no model or downstream code has used a set yet.
- **Ran:** grep of `tests/` for the tests at each level; `check_sequence_set(<scratch>/L201/test, <2 source paths>, 201)` 31/31; `load_sequence_set` on the same folder. No code changed.

### 2026-12-03 17:11 · Question
- **Q:** "this is only for testing right. DATA_OVERRIDES = ["data.split=train", "data.replicates=[1,2]"]"
- **A:** Yes. It is defined in `tests/helpers.py` and used only by `tests/test_prepare_sequences.py` and `tests/test_validation.py`, to match the synthetic files the tests write. Nothing in `src/`, `scripts/`, `conf/` or the sbatch jobs imports from `tests/`. Real runs still take `data.split` and `data.replicates` from `conf/data/default.yaml` (now `test`, `[1]`) or from command-line overrides.
- **Ran:** grep for `DATA_OVERRIDES` (only `tests/`), and for imports of `tests` in `src/`, `scripts/`, `conf/` (none). No code changed.

### 2026-12-03 17:02 · Question
- **Q:** pasted the output of `python scripts/prepare_sequences.py --cfg job` (the composed prepare config, `${...}` unresolved), no words of the user's own. Read as "check this config".
- **A:** The paste matches `conf/prepare.yaml` + `conf/data/default.yaml` + `conf/paths/default.yaml` exactly. With it, a run would build the **test** set at **L=201** from eCLIP HepG2 + K562, **rep1 only**: 140 files (HepG2 63, K562 77), 3.86 GB of sources, written to `<root>/sequences/L201/test`. That folder does not exist yet, so `overwrite: false` will not block the run. Discovery reports 418 "unexpected" files (the rep2 files and `iCLIP/`), which is expected with `replicates: [1]`. Keys in the paste that this run does not read: `data.cell_line`/`rbp`/`replicate`/`dir` (the notebook example file), `paths.protein_*`, `hf_cache_dir`, `prediction_dir`, `results_dir`, `checkpoint_dir`, and `preprocessing.integration_files` (read only when passed via `preprocessing.files`). `paths.output_dir` shows `${hydra:runtime.output_dir}` (`null` with `--resolve`), because `--cfg` prints before a run directory exists. One problem: `integration_files` holds 2 rep2 selectors (HepG2 AUH rep2, K562 AUH rep2), so `preprocessing.files='${preprocessing.integration_files}'` fails with `replicates: [1]` (already an open question). Its comment in `prepare.yaml` still says "replicates 1 and 2".
- **Changes:** `docs/HANDOFF.md` (changed): this entry. The integration-subset open question said "3 of its 5 selectors are rep2"; corrected to 2 of 5. Why: recounted from the paste.
- **Ran:** `pixi run python scripts/prepare_sequences.py --cfg job --resolve` (resolved paths as above). `select_source_files(load_config("prepare"))`: 140 files, 3.86 GB, issues `{'unexpected': 418}`. Same with `preprocessing.files='${preprocessing.integration_files}'`: `ValueError: No file matches {'cell_line': 'HepG2', 'rbp': 'AUH', 'replicate': 2}`. `ls` of `<root>/sequences/`: only `L101/`. Grep of `src/` and `scripts/` for which config keys are read. No code or config changed.
- **Not done:** did not change `integration_files` or the defaults; offered.

### 2026-12-03 17:01 · Question
- **Q:** "files, issues = select_source_files(cfg)" (follow-up to "what does this return").
- **A:** Explained the two DataFrames and showed them on the current config (`split: test`, `replicates: [1]`). `files` is one row per selected split file, columns `cell_line`, `rbp`, `replicate`, `split`, `dataset`, `path` (a `pathlib.Path`), sorted by cell line, RBP, replicate, split, index `0..n-1`. Current config: 140 rows (HepG2 63, K562 77). Discovery only reads folder and file names; it opens no file. `issues` is one row per problem from discovery, columns `kind` (`missing`/`unexpected`), `dataset`, `rbp`, `item`, `detail`. Current config: 418 rows, all `unexpected`: 1 `iCLIP` folder, 417 rep2 files. Nothing is `missing`. `issues` is computed before `data.split`, `preprocessing.files` and `preprocessing.max_files` apply, so it describes all of `data.splits`, not only the selected files. `prepare_sequences` only logs it as warnings; a missing file does not stop the run.
- **Ran:** read `discover_split_files` and `select_files` in `src/data/discover.py`. Ran `select_source_files(load_config("prepare"))` in the pixi env (folder listing only, no data read). No code changed.

### 2026-12-03 17:01 · Change
- **Q:** pasted terminal output, no words of the user's own: `git pull` ("Already up to date"; new remote branches `misaac/reproducible-inputs`, `vhohenesche/prott5-embedding`), then `pixi run pytest tests/test_prepare_sequences.py tests/test_pipeline.py`: 9 failed, 25 passed.
- **A:** All 9 failures (plus 10 failures and 7 errors in `test_validation.py` and 2 in `test_config.py`) came from the tests taking `data.split` and `data.replicates` from `conf/data/default.yaml`. The synthetic files are written for `train` and replicates 1 and 2; the defaults are now `test` and `[1]`. The tests now pin those two values themselves, so the defaults can change freely. No pipeline code changed. Resolves the open question "Tests depend on the defaults". Nothing committed.
- **Changes:**
  - `tests/helpers.py` (changed): new `DATA_OVERRIDES = ["data.split=train", "data.replicates=[1,2]"]`. Why: one place for the settings the synthetic files assume, shared by two test files.
  - `tests/test_prepare_sequences.py` (changed): `config()` passes `DATA_OVERRIDES` (before the test's own overrides); `run_cli` appends them after the CLI args. Why: every pipeline and CLI test.
  - `tests/test_validation.py` (changed): new `config(root, *overrides)` helper (with `DATA_OVERRIDES`), used by the module fixture, `train_paths` and the two tests that called `load_config` directly; `from omegaconf import DictConfig`.
  - `tests/test_config.py` (changed): `test_prepare_config_composes` checks `sequence_set_dir == <root>/sequences/L<data.length>/<data.split>` instead of the literal `L101/train`. `test_prepare_settings` checks the defaults are valid (split in `splits`, length positive and odd, replicates within {1, 2}) instead of equal to `("train", 101)`. Why: those two tests are about the default config, so they cannot pin overrides; they now test the rule, not today's values.
- **Choices:** pinned only `data.split` and `data.replicates`. `data.length` was already set by every pipeline test, and `protocol`/`cell_lines`/`splits` are unchanged and still checked by `test_prepare_settings`. In `run_cli` the overrides go after the test's args, not before, so `-m` stays in front of all overrides. Kept the user's defaults (`test`, 201, `[1]`) rather than restoring the old ones (the alternative in the open question), since the user set them twice.
- **Ran:** `ruff check .` (pass), `ruff format --check .` (43 files formatted). `pytest`: 244 passed with the current defaults (was 31 failed, 7 errors). Also 244 passed on a scratch copy of `conf/ src/ scripts/ tests/` with the old defaults (`train`, 101, `[1, 2]`, `PYTHONPATH` set to the copy, `src.__file__` confirmed in the copy), so the tests no longer depend on either set.
- **Not done:** did not merge or look at the two new remote branches (the paste only fetched them). The integration-subset open question (rep2 selectors with `replicates: [1]`) stays open.

### 2026-12-03 17:00 · Question
- **Q:** "what does this return" (with `src/data/prepare.py` open, no selection).
- **A:** Answered for `prepare_sequences(cfg, log_file=None)`: a frozen dataclass `PreparedSequences` with `out_dir` (`paths.sequence_set_dir`), `summary` (per-file DataFrame, also saved as `summary.csv`: path, cell_line, rbp, replicate, split, step counts, `checks passed`/`checks`, `seconds`, `peak_gb`), `checks` (dict of check name to bool from `check_sequences_file` plus "source files: ..." entries, all True on return), `issues` (discovery DataFrame, columns `kind`, `dataset`, `rbp`, `item`, `detail`) and `seconds` (wall-clock), plus the property `.sequences` = `out_dir / "sequences.parquet"`. The data itself is not returned; it is on disk. On any failure it raises (`ValueError`, `FileExistsError`) instead of returning. Also named the two helpers: `select_source_files` returns `(files, issues)` DataFrames; `resolved_config_yaml` returns the config as a YAML string.
- **Ran:** read `src/data/prepare.py`, `summary_row` in `src/data/pipeline.py`, `ISSUE_COLUMNS` in `src/data/discover.py` and the `check_sequences_file` docstring in `src/data/checks.py`. No code changed.

### 2026-12-03 16:57 · Question
- **Q:** "where is this written: pixi run python scripts/prepare_sequences.py --cfg job"
- **A:** That exact line is written nowhere. It combines two things. `--cfg job` is a Hydra flag: `@hydra.main` in `scripts/prepare_sequences.py` provides it, not repo code. It prints the composed config (without Hydra's own settings) and exits without calling `prepare_sequences`. `--resolve` also fills in `${...}` values such as `paths.sequence_set_dir`. The `pixi run` prefix runs the command in the pixi env. The repo mentions it in four places: the docstring of `scripts/prepare_sequences.py` (line 8, with `data.length=201`), `README.md` line 64 (with `--resolve`), `CLAUDE.md` line 23 (check before a long job), and `scripts/slurm/smoke_test.sbatch` line 24 (a smoke-test step). The `pixi run` prefix is only in `README.md` lines 159-160 ("With pixi instead of conda, prefix commands with `pixi run`").
- **Ran:** grep for `--cfg job` and `pixi run python` outside `.pixi/`, `.git/`, `outputs/`, notebooks and this log. No code changed.

### 2026-12-03 15:59 · Question
- **Q:** "how do I check if prepare_sequences.py works as I want"
- **A:** Gave a four-level check. (1) `pixi run pytest`: synthetic data, checks the code against its spec. (2) `python scripts/prepare_sequences.py --cfg job`: shows what a run would do. (3) A small real run (`preprocessing.max_files=2`) into a throwaway `paths.sequences_dir`, then read `prepare_sequences.log`, `summary.csv` and a few rows. (4) An independent spot check of output rows against the source file, which is what tests "as I want" rather than "as coded". Then the full run via `sbatch`. Ran levels 1-4 on the current defaults (`split: test`, `length: 201`, `replicates: [1]`). Results:
  - **pytest:** 31 failed, 7 errors, 206 passed, all because the tests assume the old defaults (`train`, `[1, 2]`). This is the known open question; with the old defaults 244 passed (15:15).
  - **Config:** the current defaults select 140 test files (HepG2 63 RBPs, K562 77), 3.86 GB, output `<root>/sequences/L201/test`. 418 discovery warnings ("unexpected", the rep2 files and `iCLIP/`). The integration subset fails with these defaults (new open question).
  - **Real run:** first 2 files (HepG2 AGGF1, AUH rep1 test) in 16 s, peak 1.3 GB. 56/56 step checks per file, all 18 dataset checks PASS; 14,566 sites (7,283 positives = negatives), 0 excluded, 34 shifted windows.
  - **Spot check:** 522 AUH rows (500 random + all 22 shifted) recomputed from the source with plain pandas, no `src/` code. Window = `seq_col[pos - clip_index : +201]`, centre base = site base, label = `is_crosslinked` and `start_col` unchanged in 522/522. Site count 7,898 = source.
- **Choices:** test run on the login node (`submit01`), since test files are ~28 MB and the run peaked at 1.3 GB. For train files (up to ~13 GB per file), the advice is SLURM (`--qos=job_debug`). Outputs went to the session scratchpad via `paths.sequences_dir=...` and `hydra.run.dir=...`, so the shared `sequences/` and repo `outputs/` were untouched.
- **Ran:** see A. No code changed; only this entry and the new open question. Scratch outputs in `/tmp/claude-150305/s/934129878218/scratchpad/try/` (temporary).
- **Not done:** did not change the tests to pin their own `data.*` overrides, or restore the defaults; offered.

### 2026-12-03 15:55 · Question
- **Q:** "what does this do" (with `src/data/prepare.py` open, right after "how does this work").
- **A:** Gave a short summary of what the module produces rather than the step-by-step flow (given in the entry before). It turns the rbpkit eCLIP split files of one split into a single table of fixed-length windows, one row per crosslink site or negative, labelled 1/0, at one sequence length. As the example I used the existing L=101 training set in `<root>/sequences/L101/train/`: 279 source files, 18,740,250 rows (9,370,125 positives, 9,370,125 negatives), 279 row groups, `sequences.parquet` 3.7 GB, plus `summary.csv`, `excluded.parquet`, `sources.csv`, `config.yaml`, `prepare_sequences.log`.
- **Ran:** `ls` of the L101/train folder; read the Parquet metadata, the first 2 rows and the `summary.csv` totals with pyarrow/pandas (pixi env). Read only; no code changed.

### 2026-12-03 15:18 · Question
- **Q:** "how does this work" (with `src/data/prepare.py` open).
- **A:** Walked through `prepare_sequences(cfg)` in chat. `scripts/prepare_sequences.py` composes `conf/prepare.yaml` and calls it. The function checks `data.length` (W = (L-1)//2) and refuses existing outputs unless `preprocessing.overwrite`. It then discovers and selects the split files (`select_source_files`), checks they are readable rbpkit files, and fingerprints them (size, mtime, SHA-256). In a staging folder next to `paths.sequence_set_dir` it streams each file through steps 1-7 (`write_site_tables` -> `process_file`, one Parquet row group per file, so only one file is in memory at a time). It validates the written file (`check_sequences_file`), confirms the sources are unchanged, writes the resolved config, moves the five files into place with `os.replace`, and always deletes the staging folder. Nothing reaches the output folder unless every check passes.
- **Ran:** read `src/data/prepare.py`, `scripts/prepare_sequences.py`, `conf/prepare.yaml`, `conf/data/default.yaml`, `conf/paths/default.yaml`, and `process_file`/`write_site_tables`/`file_fingerprints` in `src/data/pipeline.py`. No code changed.
- **Not done:** two limits noticed while reading, added to Open questions, src not changed.

### 2026-12-03 15:15 · Change
- **Q:** "remove inference cause for now we are not doing any inference"; "and remove inference.yaml and everything related to that"; "prepare_seqeunces.py should be a script in scripts/ not src".
- **A:** Inference is gone: its config, script, placeholder package and model group, plus every mention outside this log. The prepare entry point is now `scripts/prepare_sequences.py`, a thin Hydra wrapper (`config_name="prepare"`). The Hydra-free work function stayed in `src/` as `src/data/prepare.py` (`prepare_sequences(cfg)`, `select_source_files`, `PreparedSequences`), so no `prepare_sequences.py` is left in `src/`. Run with `python scripts/prepare_sequences.py [overrides]` (same overrides, same Hydra job name, log and output folder as before). Nothing committed.
- **Changes:**
  - `conf/inference.yaml`, `scripts/inference.py` (deleted, were untracked). Why: the request.
  - `src/inference/__init__.py` (deleted): empty placeholder package. Why: inference-only.
  - `conf/model/baseline.yaml` (deleted): a 2-line placeholder (`name: baseline`) read only by `inference.yaml`'s defaults. Why: "everything related" to inference.yaml; nothing else reads `cfg.model`.
  - `src/data/prepare_sequences.py` -> `src/data/prepare.py` (renamed with `mv`, index untouched): `main()`, the `__main__` block and the `CONF_DIR` import removed; docstring points to the script. Why: the user wants the entry point in `scripts/`; the function stays in `src/` because CLAUDE.md and the "pipeline code in src" rule require the work to be importable by tests and notebooks.
  - `scripts/prepare_sequences.py` (new): `@hydra.main(config_path=str(CONF_DIR), config_name="prepare")`, calls `prepare_sequences(cfg, <hydra run dir>/prepare_sequences.log)`. Why: the request; `import src` works because the pixi env installs the package editable (`pixi.toml`).
  - `src/data/__init__.py` (changed): exports `PreparedSequences`, `prepare_sequences`, `select_source_files`; module list names `prepare`. Why: the old reason for not importing it (runpy warning under `python -m`) is gone, and every other module is re-exported.
  - `src/data/sequence_set.py`, `src/config.py` (changed): docstrings name `src.data.prepare` / `scripts/prepare_sequences.py`; `load_config` no longer lists `"inference"`.
  - `tests/test_config.py` (changed): inference tests removed (`test_inference_settings`, `test_tasks_share_paths_and_data`, the inference case of `test_root_from_env`); `test_each_task_holds_only_its_settings` -> `test_prepare_holds_only_its_settings`. `tests/test_prepare_sequences.py`, `tests/test_validation.py` (changed): import from `src.data.prepare`; `run_cli` runs `scripts/prepare_sequences.py`; monkeypatch target `src.data.prepare.check_sequences_file`.
  - `scripts/slurm/prepare_sequences.sbatch` (changed): runs `python scripts/prepare_sequences.py`. `scripts/slurm/smoke_test.sbatch` (changed): config step uses the script; the "inference config resolves" and "experiment config resolves" steps removed (both called `scripts/inference.py`). `scripts/slurm/template.sbatch` (changed): `python scripts/<task>.py` placeholder instead of `scripts/inference.py`.
  - `conf/prepare.yaml` (changed): header comment names the script.
  - `CLAUDE.md` (changed): entry points are scripts in `scripts/`, never runnable modules in `src/`; a new task = config + function in `src/` + script; jobs only call `python scripts/<entry>.py`; `inference.yaml` dropped from the task list. Why: the user's request states a convention, and CLAUDE.md said the opposite (allowed `python -m src.<group>.<task>`).
  - `README.md` (changed): layout, task table, every command and the Usage block use `scripts/prepare_sequences.py`; inference row and commands removed; import example uses `from src.data import ... select_source_files`.
  - `notebooks/sequence_pipeline.ipynb`, `notebooks/sequence_analysis.ipynb` (untracked, changed): `from src.data.prepare import ...` and the markdown command text. Why: the old import would fail. Not re-executed; JSON still parses.
  - Open questions: the smoke-test/experiment item now describes only `template.sbatch`.
- **Choices:** library module named `src/data/prepare.py` after the task/config name (`prepare`), instead of keeping `src/data/prepare_sequences.py` (the user said "not src") or moving the function into `pipeline.py`/`sequence_set.py` (`validation.py` imports both, so that would make an import cycle). Script named `scripts/prepare_sequences.py` as the user wrote, which keeps Hydra's job name, so the log stays `prepare_sequences.log` and `outputs/prepare_sequences/...` is unchanged. In `smoke_test.sbatch` the experiment step was dropped, not pointed at the prepare script, because `conf/experiment/` does not exist and it would still fail.
- **Ran:** `ruff check .` (pass); `ruff format --check .` flagged README.md (a code block) and `tests/test_prepare_sequences.py` (a line now short enough to join), both from these edits, formatted with `ruff format`; then 43 files formatted. `pytest`: 244 passed (247 before; 3 inference config tests removed; the 3 CLI tests now run the script). `python scripts/prepare_sequences.py data.length=201 --cfg job` resolves. Grep: no `inference.yaml`, `scripts/inference`, `src.inference`, `src.data.prepare_sequences` or `conf/model` left outside this log.
- **Not done:** `paths.prediction_dir` (storage layout), the `conf/data/default.yaml` comment listing inference as a later stage, and the `pixi.toml` comment on PyTorch (training, inference) kept: they describe future plans and read nothing. `src/models/` kept (models are needed for embeddings too). Past log entries not rewritten.

### 2026-12-03 15:14 · Question
- **Q:** "when do you use checks.py"
- **A:** `src/data/checks.py` holds independent re-checks of each step (`check_*` returns `{name: passed}`, `require_checks` raises on any False). There are three uses. (1) Every pipeline run: `process_file` (`src/data/pipeline.py`) runs the step 1-7 checks on every file after each step when `preprocessing.validate: true` (the default) and raises before anything is written. Then `prepare_sequences` (`src/data/prepare.py`) always runs `check_sequences_file` and `check_files_unchanged` on the staged output, and only moves files into `paths.sequence_set_dir` if they pass. (2) Afterwards, on a written set: `src/data/validation.py` (`check_sequence_set`) reuses `check_sequences_file` and `check_files_unchanged`. (3) Notebooks and tests: `sequence_pipeline.ipynb` calls each check by hand after each step. `check_processed_files`, `check_ids_across_windows` and `check_same_sites` are used only there and in `tests/test_checks.py`, not in the pipeline.
- **Ran:** grep for callers in `src/`, `scripts/`, `tests/`, `notebooks/`; read `src/data/prepare.py` lines 150-250. No code changed.

### 2026-12-03 15:08 · Question
- **Q:** "explain everything inside src/data/"
- **A:** Explained all 15 modules of `src/data/` in chat. Covered: the problem (rbpkit gene-level list files become fixed-length site windows with labels and stable IDs) and the three layers (step functions `discover`/`clip`/`sites`/`windows`/`labels`/`metadata`/`identifiers`/`schema`; orchestration `pipeline`/`prepare_sequences`/`sequence_set`/`profiling`; validation `checks`/`validation`). Traced a toy file through steps 1-7 at L=5. Gave the window-start formula `s = min(max(p-W, 0), n-L)` with proofs that `window[clip_index]` is always the site and that shorter windows nest inside longer ones. Also covered the `site_id`/`seq_id` scheme, the staging and atomic-move flow, and the limitations.
- **Choices:** Followed the user's `explainer` skill (problem, example, formal part, limitations, questions at the end), but did not pause after the example, because the request asked for everything. Toy example at L=5 on a 10-nt gene, because by hand it shows the centred, near-start, near-end and no-window cases. A real L=101 file cannot be traced line by line.
- **Ran:** Read all modules in `src/data/`, `conf/prepare.yaml`, `conf/data/default.yaml`, `conf/paths/default.yaml` and `docs/DATA.md` (format, negatives). No code changed, no tests run.
- **Noted (not changed):** `prepare_sequences` moves the five outputs with one `os.replace` each. Each move is atomic but the set as a whole is not, so a kill between two moves with `overwrite=true` could mix new and old files (`check_sequence_set` would catch it). Shifted windows probably also break rbpkit's centre-base matching, because the base at index W is not the site base (inference, not measured).
- **Not done:** No doc saved (offered once in chat).

### 2026-12-03 15:06 · Change
- **Q:** "I dont really like how the conf is organized"; then "there should be different yaml files depending on what we will be doing aka either running inference or making data or other"; "call the one for making data prepare.yaml".
- **A:** `conf/` now has one config per task: `conf/prepare.yaml` (make data) and `conf/inference.yaml` (run inference, still a placeholder). Each one lists the shared groups `paths/` and `data/` in its defaults and holds only its own settings. The single `conf/config.yaml` is gone. `load_config` now takes the task name: `load_config("prepare")`, `load_config("prepare", ["data.length=201"])`. Config keys are unchanged (`cfg.paths.*`, `cfg.data.*`, `cfg.preprocessing.*`), so no pipeline code changed. Nothing committed.
- **Changes:**
  - `conf/prepare.yaml` (new): defaults `paths`, `data`; the former `conf/preprocessing/default.yaml` as a `preprocessing:` block; the Hydra run/sweep dirs. Why: the user's request and file name.
  - `conf/inference.yaml` (new): defaults `paths`, `data`, `model: baseline`; `seed`, `device`; the Hydra run/sweep dirs. Why: the inference task the user named; it takes over what `conf/config.yaml` held, apart from preprocessing and evaluation.
  - `conf/config.yaml`, `conf/preprocessing/default.yaml` (deleted): replaced by the two task configs.
  - `conf/evaluation/default.yaml` (deleted): an empty placeholder (`name: default`) that nothing read. Why: under one config per task, evaluation becomes its own task config (`conf/evaluate.yaml`) once metrics exist, rather than a group inside inference.
  - `scripts/run.py` -> `scripts/inference.py` (renamed): `config_name="inference"`, docstring and TODO name the inference task. Why: a file called `run.py` loading `inference.yaml` would hide which task it runs.
  - `src/config.py` (changed): `load_config(config_name, overrides=None)`. The task name now comes first and is required (it was `load_config(overrides=None, config_name="config")`). Why: there is no default task anymore, and a call should say which task it loads.
  - `src/data/prepare_sequences.py` (changed): `@hydra.main(config_name="prepare")`; the docstring names `conf/prepare.yaml`.
  - `tests/test_config.py` (rewritten): both tasks compose; each holds only its keys (`prepare`: paths, data, preprocessing; `inference`: paths, data, model, seed, device); both share identical `paths` and `data`; the env root check runs on both. `tests/test_validation.py`, `tests/test_prepare_sequences.py` (changed): `load_config("prepare", [...])`.
  - `scripts/slurm/smoke_test.sbatch` (changed): the "default config resolves" step becomes two steps, `python -m src.data.prepare_sequences --cfg job` and `python scripts/inference.py --cfg job`; the experiment step calls `scripts/inference.py`. `scripts/slurm/template.sbatch` (changed): calls `scripts/inference.py`.
  - `README.md` (changed): layout lines, the Configuration section (a table of task configs and a table of shared groups), notebook and usage examples, how to add a task. `CLAUDE.md` (changed): the conventions for configs, entry points, extensions and `--cfg job` checks now describe task configs.
  - `notebooks/*.ipynb` (local, untracked, changed): every `load_config(...)` now passes `"prepare"`; the `sequence_pipeline.ipynb` intro names `conf/prepare.yaml`.
- **Choices:** task configs sit at the top of `conf/`, not in `conf/task/`. Why: Hydra resolves a primary config's defaults relative to its folder, so a subfolder would need `/paths: default` everywhere. `paths/` and `data/` stay groups, because every task needs both. The key stays `preprocessing` inside `prepare.yaml` and was not renamed to `prepare`. Why: `src/` and notebooks read `cfg.preprocessing.*`. The Hydra output-dir block is repeated in each task config (5 lines) instead of a shared file. Why: each file stays complete on its own, with no Hydra package tricks; revisit if many tasks appear. `seed`/`device` moved into `inference.yaml`, because data preparation uses neither.
- **Ran:** `ruff check .` (pass), `ruff format --check .` (44 files formatted), `pytest`: 247 passed (243 before; the config tests went from 5 to 9). `python -m src.data.prepare_sequences --cfg job` and `python scripts/inference.py --cfg job` both resolve. Edited notebook code cells parse (`ast`); notebooks not re-executed. Grep found no remaining `load_config()`, `config_name="config"`, `scripts/run.py`, `conf/config.yaml` or `preprocessing/default` outside this log. The existing `sequences/L101/train/config.yaml` still lists `model`, `evaluation`, `seed`, `device` from the old config; `check_sequence_set` reads only `data.length` from it, so the set stays valid.
- **Dropped:** a dialog asking which parts of `conf/` the user disliked and offering three layouts (tidy groups, one flat file, one config per stage). The user declined it and described the layout directly.
- **Not done:** no other cleanups of `conf/data/default.yaml` (e.g. the look-alike example-file keys `cell_line`/`rbp`/`replicate` next to `cell_lines`/`replicates`) and no `conf/experiment/`. Neither was asked. Smoke test not submitted (its conda env does not exist, see Open questions).

### 2026-12-03 12:24 · Change
- **Q:** "do not replace the 8 proteins, keep it as the 111, remove the scripts for the ESM-2 embedding previously included in the commit, then add the new one now that embeds using the LoRA adapter ESM-2."
- **A:** Retained the fixed 111-protein selection and its preflight. Removed only the generic mean-pooled `embed_esm2.py` implementation and its generic dependency file. Added a thin wrapper that invokes CORAL's canonical cache script, which merges CORAL's LoRA adapter into ESM-2 and writes token-level states for cross-attention.
- **Changes:** `scripts/misaac/protein_embedding/embed_esm2.py` and `requirements.txt` (deleted): obsolete generic mean-pooled workflow. `cache_coral_lora_states.py` (new): explicit wrapper around a checked-out CORAL cache script. `docs/INPUT_REGISTRY.md` and `scripts/misaac/protein_embedding/README.md` (changed): document raw selected FASTA -> CORAL LoRA cache, not generic vectors. `tests/test_misaac_protein_registry.py` (changed): adds the wrapper-command test while retaining the 111-protein preflight test.
- **Choices:** Kept `filter_esm2_inputs.py` and the 111-record metadata file because the user chose that fixed cohort; it is a selection/provenance step, not the generic embedding implementation. The CORAL wrapper delegates rather than copying CORAL's model code, so the LoRA merge, token-state schema and model dependency remain canonical in the CORAL repository.
- **Ran:** registry checker: PASS. Wrapper `--dry-run` against the local CORAL checkout: PASS; it resolves `coral/scripts/cache_finetuned_protein_embeddings.py` and does not load a model. Focused tests: 4 passed. `py_compile`, `ruff check`, `ruff format --check`, and `git diff --check`: PASS.
- **Not done:** no CORAL cache was created, no model downloaded, no GPU or Slurm job used, and no shared configuration/data/result file changed. The corrected script commit remains local until a push is requested.

### 2026-12-03 12:10 · Change
- **Q:** "continue to test the other scripts, only those that are necessary. The repo is meant to be submitted such that the examiners can check what i have done."
- **A:** Added the examiner-facing protein-input scripts, their isolated requirements file, an offline registry checker and three focused tests. The resolver and ESM-2 preflight are now inspectable and testable in this repository without adding their heavyweight dependencies to the default benchmark environment.
- **Changes:** `scripts/misaac/protein_embedding/{prepare_rbp_proteins.py,filter_esm2_inputs.py,embed_esm2.py}` (new): provenance resolver, explicit ESM-2 length preflight and embedding writer. `requirements.txt` (new): optional dependencies for the separate protein environment. `self_check_registry.py` (new): standard-library check of the committed registry. `README.md` (new): safe rerun instructions that write only below `RNA_BENCHMARK_ROOT`. `tests/test_misaac_protein_registry.py` (new): offline unit tests. `docs/INPUT_REGISTRY.md` (changed): links the registry to these scripts and states that they are opt-in, not part of the default benchmark run.
- **Choices:** Included the three protein scripts because they explain the 126-manifest-label -> 125-resolved-protein -> 111-ESM-2-eligible chain used by the submitted registry. Did not include the RBPKit Slurm jobs or custom RBPKit configs: they embed personal Ubelix locations and produce upstream intermediate outputs that need a separately verified adapter before they can safely feed `clip_processed`. Did not run ESM-2 embedding inference: it requires `transformers`, a model download and a GPU; compilation and the preflight/metadata path are tested offline instead.
- **Ran:** `python -m py_compile` on all three scripts: PASS. Manifest parser against the local RBPKit manifests: PASS (360 rows). ESM-2 preflight against the recorded inputs: PASS (125 examined, 111 eligible, 14 over-limit exclusions; FASTA and metadata match the provenance snapshot). `bash -n` on the existing RBPKit/protein Slurm scripts: PASS. iCLIP array/config alignment: PASS (20 labels, array 0-19). `python -m pytest tests/test_misaac_protein_registry.py`: 3 passed. `ruff check` and `ruff format --check` on the new scripts/tests: PASS. `git diff --check`: PASS.
- **Not done:** the full repository test suite remains unable to collect in this Mac's global Python because of the pre-existing OmegaConf mismatch. The optional protein environment has not been installed and no model, FASTA, embedding, output, shared storage, cluster job, shared code or shared Hydra configuration was changed. This commit is local only; no push has been requested for it.

### 2026-12-03 12:00 · Decision
- **Q:** "yes, go ahead" after the pre-commit checklist for the RBP registry addition.
- **A:** Proceeding with a metadata/docs-only commit on `misaac/reproducible-inputs` and a push of that branch only. `main` will not be changed directly.
- **Choices:** Did not install Pixi on this Mac. Why: this project pins only Linux platforms in `pixi.toml`, so a macOS installation would not run the locked project environment and would not validate the change. The alternative is to run the full pinned suite on a Linux/Ubelix checkout before a future code-bearing change.
- **Ran:** confirmed Git identity, branch and origin; repeated `git diff --check` and the semantic CSV integrity check. The existing full suite remains blocked in the Mac's global environment by the incompatible OmegaConf import recorded in the prior entry.
- **Not done:** no shared source/config, Slurm job, dataset, FASTA, embedding, result, or output file is staged.

### 2026-12-03 11:54 · Change
- **Q:** "go ahead" after asking how to add RBPKit/protein-embedding reproducibility files without changing the shared benchmark setup.
- **A:** Started a separate local branch, `misaac/reproducible-inputs`, and added only a versioned RBP metadata registry plus its provenance documentation. The existing `src/`, `conf/`, default Hydra composition, SLURM jobs and storage layout are unchanged. No data generation, job submission, commit or push was performed.
- **Changes:** `metadata/rbp_registry/{rbp_manifest_availability,rbp_proteins_metadata,rbp_proteins_esm2_input_metadata,rbp_proteins_unresolved}.csv` (new): versioned small provenance tables for the RBP selection. `docs/INPUT_REGISTRY.md` (new): defines the 111-RBP ESM-2-eligible registry, its provenance files, integrity hashes and the boundary between Git metadata and storage-root data. Why: lets collaborators reproduce the selection without committing datasets, FASTAs, embeddings or results.
- **Choices:** Kept the registry outside `conf/` and made no new Hydra config group. Why: no current benchmark module consumes the protein-selection list; an unused setting would complicate the shared configuration. The alternative—editing `conf/data/default.yaml`—would alter the eCLIP preprocessing defaults and was not taken.
- **Ran:** inspected the shared Hydra config, paths and data defaults; counted registry rows and unique labels (360 manifest rows / 126 labels, 125 resolved rows, 111 eligible rows / 111 labels, 15 unresolved rows); calculated SHA-256 checksums. Parsed all four repository CSVs and compared every field/row to the local provenance source: PASS. `git diff --check`: PASS. Shared-code guard: PASS (no `src/`, `conf/`, `scripts/run.py`, or existing `scripts/slurm/` file changed). Repository cloned at commit `9b1d2d8` and branch created cleanly. `python -m pytest`: stopped during collection with 2 pre-existing environment errors: the Mac's global OmegaConf does not export `InterpolationResolutionError`, unlike the pinned Pixi environment. `pixi` is not installed locally, so the repository's pinned test environment could not be started.
- **Dropped:** an anonymous clone attempt could not resolve github.com in the sandbox; retried with approved network access and succeeded. No content was changed in the upstream repository.
- **Not done:** the RBPKit adapter and protein-embedding scripts have not yet been added; first verify the adapter can produce the exact `clip_processed` layout documented in `docs/DATA.md` without touching shared storage. No push, per repository convention.

### 2026-12-02 15:40 · Question
- **Q:** "did you push"
- **A:** No. The push of 15:36 failed (no GitHub credentials on this node), and `git ls-remote origin` is still empty. Commit `9b1d2d8` exists only locally. Next step for the user: set up an SSH key or a token, then `git push -u origin main`.
- **Ran:** `git status -sb` (`origin/main [gone]`), `git ls-remote origin` (no refs). Nothing pushed; this entry is not committed.

### 2026-12-02 15:36 · Change
- **Q:** "ok git commit everything and push everything"
- **A:** Committed the whole working tree (Steps 1-10 of the sequence pipeline, config groups, pixi env, docs) as one commit on `main`. This entry is in that commit: `git log -1 -- docs/HANDOFF.md` gives the hash. **Push failed:** `origin` (`https://github.com/MishkaNastia/rna-rbp-benchmark.git`) is reachable but empty (no branches; the two earlier commits were never pushed either), and this node has no GitHub credentials: HTTPS asks for a username (no credential helper, no `~/.git-credentials`), and SSH is refused (`~/.ssh` has only `id_ed25519_ubelix_internal`, not registered on GitHub). The user needs to set up a token or an SSH key, then run `git push -u origin main`. Resolves the open question "Commit: the Step 10 code is not committed": lengths generated from now on log a commit that contains the pipeline. The L=101 train set keeps `commit=6f0b12c` in its log.
- **Changes:**
  - `conf/data/default.yaml` (changed): defaults back to `replicates: [1, 2]`, `split: train`, `length: 101`. They had been edited at 11:38 (no log entry) to `[1]`, `test`, `201`, which made pytest fail (31 failed, 7 errors). Why: the user chose "Restore defaults" when asked; CLAUDE.md requires passing checks before a commit. For a rep1 test set at L=201, pass the overrides instead: `data.split=test data.length=201 'preprocessing.files=[{replicate:1}]'` (see 11:33).
  - `docs/HANDOFF.md` (changed): this entry; the open question about committing replaced by one about tests depending on the config defaults.
- **Choices:** committed on `main` rather than a feature branch. Why: the repo's history is on `main`, and the remote has no branch yet. Committed only code, configs, tests and docs (554 KB of new files): data, notebooks, logs, `outputs/`, `.pixi/`, `.vscode/` and caches stay ignored (checked with `git status --ignored`). `pixi.lock` (208 KB) is committed, because it pins the environment.
- **Ran:** `git push -u origin main`: failed (no credentials, see above); `git ls-remote origin`: empty; `ssh -T git@github.com`: permission denied. `pixi run ruff check .` (pass), `pixi run ruff format --check .` (44 files formatted), `pixi run pytest`: 31 failed + 7 errors with the edited defaults; 243 passed on a scratch copy with the old defaults (confirms the defaults are the only cause); 243 passed in the repo after restoring them. No job used the edited defaults (`sequences/` holds only `L101/train`; `sacct` shows no job today). Secret scan (grep for key/token/password assignments) found nothing. The conda env named in CLAUDE.md still does not exist; checks ran through pixi.
- **Not done:** did not change the tests to stop depending on the defaults (added to Open questions).

### 2026-12-02 11:33 · Question
- **Q:** "ok and what if i only want to have rep 1 and test"
- **A:** No code change needed: `python -m src.data.prepare_sequences data.split=test 'preprocessing.files=[{replicate:1}]'` (same overrides after `sbatch scripts/slurm/prepare_sequences.sbatch`). Selects 140 files (HepG2 63 RBPs, K562 77). The output folder `paths.sequence_set_dir` is `L<length>/<split>` and does not name the replicate, so this would land in `L101/test/`, the folder a later rep1+rep2 test set would need; suggested adding `'paths.sequence_set_dir=${paths.sequences_dir}/L${data.length}/test_rep1'` unless rep1-only is the test set for good.
- **Choices:** recommended the `preprocessing.files` selector over `data.replicates=[1]`. Why: both select the same 140 files, but `data.replicates=[1]` logs 417 "replicate or split not configured" warnings (every rep2 file) and changes the dataset definition shared by later stages; the selector is a per-run choice and keeps the gap report (2 issues: K562 HNRNPU without rep2, the `iCLIP` folder).
- **Ran:** `select_source_files(load_config(...))` with both override sets against the real `clip_dir` (directory listing only, no file processed): 140 files, replicate 1 only, split test in both. `python -m src.data.prepare_sequences ... --cfg job --resolve`: `sequence_set_dir` resolves to `<root>/sequences/L101/test_rep1`. `ls <root>/sequences/L101/`: only `train` exists. No job submitted, no code changed.

### 2026-12-02 11:28 · Question
- **Q:** "explain what this does in detail" (`src/data/prepare_sequences.py`, open in the IDE)
- **A:** Walked through the module: CLI forms (single length, override, `-m` multirun over lengths); `prepare_sequences(cfg)` in order: length -> radius W, refuse existing outputs unless `preprocessing.overwrite`, discovery + selection (`select_source_files`: protocol x cell lines, `data.split`, `preprocessing.files`, `max_files`), discovery issues logged as warnings, Parquet-footer source checks, staging folder next to the output, SHA-256 fingerprints, `write_site_tables` (steps 1-7 per file via `process_file`, one Parquet row group per file, non-nullable schema), `summary.csv`, `check_sequences_file` + unchanged-source check, `config.yaml`, `os.replace` into `paths.sequence_set_dir`, staging always removed, log copied. Also `resolved_config_yaml` (null `paths.output_dir` outside Hydra), the `PreparedSequences` result and the Hydra `main()` wrapper. Pointed out one gap: with `overwrite=true` and no `log_file` (notebook call), an old `prepare_sequences.log` from an earlier CLI run stays next to the new outputs (added to Open questions).
- **Ran:** read `src/data/prepare_sequences.py`, `pipeline.py`, `windows.py`, `sites.py`, `labels.py`, `metadata.py`, `identifiers.py`, `schema.py`, `sequence_set.py`, `checks.py` (final checks), `validation.py` (`check_source_files`), `discover.py`, `clip.py`, `profiling.py`, the configs and `scripts/slurm/prepare_sequences.sbatch`. No code changed; only this entry and one Open question.

### 2026-12-02 11:26 · Question
- **Q:** "ok what is the next step"
- **A:** Step 10 is done (L=101 generated and validated). Proposed Step 11: generate the other six lengths (21, 51, 201, 301, 601, 1001) and run `check_sequence_set` on each and `check_across_lengths` on all seven with real data. Before submitting: (1) commit Steps 1-10 so the job logs name the exact code (needs the user's OK); (2) fix the profiler unit in `src/data/profiling.py`; (3) confirm the "store everything, filter later" policy for the content questions (DNA `T` vs RNA `U`, shifted windows, identical windows with opposite labels), because changing any of them after generation means regenerating all seven sets. Recommended keeping `T` and all sites in the stored sets and deciding conversion and filtering in the embedding/training stage. Optional: lower the sbatch request to 1 CPU (only 1 of 4 was used). After Step 11: embeddings (protein ESM-2 embeddings already exist for all 98 RBPs).
- **Ran:** read HANDOFF, README and `docs/DATA.md` (planned lengths: 21, 51, 101, 201, 301, 601, 1001); `ls <root>/sequences` shows only `L101`; `squeue --me` shows no running jobs. Nothing changed apart from this entry.

### 2026-12-02 11:24 · Question
- **Q:** "ok now can you explain everything that you did?"
- **A:** Explained the three config steps of 2026-12-01 11:47-11:54: (1) storage path added to `paths` (first as `data_root` / `RRB_DATA_ROOT`), (2) `conf/data/default.yaml` created, (3) centralized `conf/paths/default.yaml` with `RNA_BENCHMARK_ROOT`, `src/config.py` `load_config()`, placeholder `model/` and `evaluation/` configs, notebook switched to `cfg`, tests rewritten, CLAUDE.md/README updated. Also pointed out what later work changed in those files (`preprocessed_dir` -> `sequences_dir` + `sequence_set_dir`, `conf/data/` now protocol/cell_lines/split/length, new `conf/preprocessing/`, more tests) and that none of it is committed.
- **Ran:** read-only checks (`git status`, current `conf/` files). No files changed apart from this entry.

### 2026-12-02 11:22 · Change
- **Q:** "put notebooks in gitignore"
- **A:** All files in `notebooks/` are now ignored; the folder stays in the repo via `notebooks/.gitkeep`. `git status` no longer lists the 3 untracked notebooks, and `data_exploration.ipynb` stays ignored. Nothing committed.
- **Changes:**
  - `.gitignore` (changed): replaced the single line `notebooks/data_exploration.ipynb` ("Personal notebooks") with `notebooks/*` and `!notebooks/.gitkeep`. Why: the request.
  - `CLAUDE.md` (changed): added `notebooks/` to the list of untracked folders. Why: the convention should match `.gitignore`.
  - `README.md` (changed): layout line now reads "Exploratory notebooks (not tracked)". Why: the same.
- **Choices:** Ignored the folder contents and kept `.gitkeep`, the same pattern as `outputs/`, `logs/` and `results/`. The other option was `*.ipynb` repo-wide, which would also hide notebooks elsewhere, or `notebooks/` as a whole, which would drop the folder from a fresh clone.
- **Ran:** `git check-ignore -v`: all 4 notebooks ignored by `notebooks/*`, `.gitkeep` not ignored and still tracked.
- **Not done:** Left the README and `docs/DATA.md` references to `notebooks/sequence_pipeline.ipynb`, `sequence_analysis.ipynb` and `train_file_exploration.ipynb` unchanged (added to Open questions).

### 2026-12-01 19:55 · Change
- **Q:** Step 10: "Implement Step 10 — complete dataset generation and validation. First, verify that the existing Hydra-based execution script is ready to process all training files. Prepare a SLURM submission script for UBELIX that executes `python -m src.data.prepare_sequences` with a configurable `data.length` override. Reuse the existing cluster configuration and do not hardcode sequence lengths or storage paths. Initially, generate only the complete dataset for length=101. Implement reusable dataset validation functions in `src/data/`, with automated tests in `tests/`. Validate: coverage of all available training files; correct schema and data types; sequence lengths and clip_index bounds; label validity; identifier uniqueness; metadata preservation; summary statistics and exclusion counts; preservation of the original source files. Create a separate notebook, `notebooks/sequence_analysis.ipynb`, that loads and explores the generated dataset using the shared Hydra configuration: sample counts per RBP, cell line and replicate; positive and negative label distributions; RNA region distributions; nucleotide composition and ambiguous nucleotides; crosslink positions within the extracted windows; exclusion counts; identical sequences with conflicting labels. Implement reusable cross-length validation functions to verify site_id consistency, seq_id uniqueness, label consistency, metadata consistency, nested sequences and sample retention; test these on small datasets for now. Do not duplicate reusable functions inside notebooks. Report runtime, peak memory consumption, dataset size, number of processed files and all validation results. Stop after generating and validating the complete length=101 dataset. Do not generate the remaining lengths or begin embedding generation yet."
- **A:** Done; stopped after L=101 (no other lengths, no embeddings, nothing committed). The set (job 24227220, Job entry below) holds 18,740,250 sites from all 279 eCLIP training files, 9,370,125 positives = negatives, 3.73 GB. Every check passed: 5/5 source checks, 56/56 step checks in each file, 18/18 at the end of the job, and 31/31 `check_sequence_set` afterwards (strict uniqueness, sources re-hashed). An independent verification with its own code (not `src`) found 0 differences: it recomputed every reported number, re-hashed all 18,740,250 site_ids, reconciled all 279 files with their sources, rebuilt 4 files row by row (19 columns) and matched 67,126 windows to GRCh38. The cross-length checks are tested on synthetic sets (L=3, 5, 7) only, since only L=101 exists. Analysis results: see **Ran**.
- **Changes:**
  - `scripts/slurm/prepare_sequences.sbatch` (new): runs `python -m src.data.prepare_sequences "hydra.run.dir=<repo>/outputs/slurm/<job name>-<job id>" "$@"` (lengths only as overrides); gratis, epyc2, 4 CPUs, 32G, 4 h; logs `logs/%x-%j.{out,err}`; activates the pixi env with `set +u` around it. Why: the request; the conda env named in CLAUDE.md does not exist (Open questions), and pixi activation reads unset variables (job 24227204 failed on that).
  - `src/data/validation.py` (new):
    - `check_source_files` checks the Parquet footers: each file exists, opens, has the rbpkit columns and has rows.
    - `check_sequence_set` checks: coverage of the expected files; no file processed twice; summary metadata matches the path; the streaming checks of `check_sequences_file`, prefixed `dataset: ...`; step checks ran in every file; the summary identities; positives = negatives per file; the excluded counts; `sources.csv`; the sources unchanged, including SHA-256; the config length.
    - `check_across_lengths` checks that seq_id is unique over all lengths, and for each pair of lengths: same site_id gives the same observation, label and metadata; the shorter window lies inside the longer one; every site of the longer length is in the shorter one; sites lost = sites newly excluded.
    - Why: the request's validation items and cross-length functions, reusable for each length.
  - `src/data/sequence_set.py` (new): the file names of a set, `SequenceSet` and `load_sequence_set`. Why: one definition, shared by the writer, the validation and the notebook.
  - `src/data/prepare_sequences.py` (changed):
    - checks every source file before writing (required);
    - writes `sources.csv` (size, mtime and SHA-256 of each source) and requires the sources unchanged after writing;
    - logs discovery warnings with dataset and RBP;
    - adds `select_source_files(cfg)` (16:39, after the job had started; same selection).
    - Why: coverage and source preservation are validated, and the notebook must select the same files as the run (the dry run compared a 5-file set with all 279 files and failed coverage).
  - `src/data/checks.py` (changed): uniqueness checks strict again (16:43; see the correction in the Step 7 entry). The pre-run review fixes in this file, `src/data/identifiers.py` and `src/data/pipeline.py` are logged in the Step 7 entry.
  - `src/analysis/sequences.py` (new), `src/analysis/__init__.py` (changed): the notebook's tables: counts per file and RBP, labels, regions, composition, N, clip positions, exclusions, and identical sequences via `find_identical_windows`. Why: the notebook defines no functions.
  - `src/data/__init__.py` (changed): exports the new functions.
  - `notebooks/sequence_analysis.ipynb` (new): `load_config()`, run facts, `check_sequence_set` on the files `select_source_files` returns, then the seven analyses. Executed on the full L=101 set.
  - `notebooks/sequence_pipeline.ipynb` (changed): step 7 cells after the review; rerun.
  - `tests/test_validation.py`, `tests/test_analysis.py` (new); `tests/test_prepare_sequences.py`, `tests/test_identifiers.py`, `tests/test_pipeline.py`, `tests/test_checks.py` (changed): tests of the above.
  - `README.md` (changed): the full-dataset job, validation and analysis. The validation example now builds the expected file list with `select_source_files`; before, it used an undefined `expected_paths`.
  - After the run, from the independent audit (19:09-19:50):
    - `src/data/sequence_set.py`: `load_sequence_set(columns=None)` raised TypeError although `None` is documented.
    - `src/data/validation.py`: new check "summary: per-file step checks ran in every file". "dataset: per-file step checks: none failed" also passes when no step check ran (`preprocessing.validate=false`). The new check is only in `check_sequence_set`, so `validate=false` runs can still finish.
    - `tests/test_checks.py`, `tests/test_validation.py`: 21 tests or cases added, so that each named check fails a test when it is broken (mutation sweep in **Ran**). Two agents wrote them, one per file, and a second agent reviewed each file. The reviewers rewrote one unrealistic case, widened one, and added one.
- **Choices:**
  - Job size: 4 CPUs, 32 GiB and 4 h, sized from the 5-file integration run (at most 10.5 GB and about 20 s per file). Measured: 13.1 GB, 1 h 25 min, 1 CPU used. Lowering the request is in Open questions.
  - SHA-256 of every source before and after the run (+130 s, and about +2 min at the end), not size and mtime only, because the request asks to show the sources are unchanged.
  - The written file is validated in batches of 250,000 rows, keeping only `site_id` in memory, instead of loading 18.7 M rows.
  - `check_sequence_set` compares with the files the configuration selects (`select_source_files`), not every file on storage. So iCLIP, outside `data.protocol`, does not count as missing; the discovery warnings name it.
  - Identical sequences are compared within a file, within an RBP and cell line, within an RBP, and over the whole table. Only the first three can be label noise, because a label belongs to one RBP.
  - The analysis notebook ran on the login node (peak 14.7-15.3 GB, under the 26 GB per-user cap), not as a job: CLAUDE.md lets jobs call only `scripts/` or `python -m src...` entry points.
  - The set was also checked by agents with their own code, not only by `src`'s validation, so that a bug shared by the pipeline and its checks would show.
  - The test gaps were closed with tests only. Checks that crash on malformed input were left as they are (Open questions).
- **Ran:**
  - Job 24227220 (Job entry below).
  - `check_sequence_set` after the job: 30/30 at 18:01, and 31/31 with the new check at 19:49 (notebook rerun).
  - `notebooks/sequence_analysis.ipynb` on the full set: 13 cells, 8 min 47 s, peak 14.7 GB (18:01); rerun 19:49-19:58 with the final code: 13 cells, 9 min 6 s, peak 15.3 GB, no errors. Results:
    - Sites per file: 32,072 (K562 YBX3 rep2) to 103,586 (K562 NSUN2 rep1), median 67,164. Most sites per RBP: HNRNPM, 384,072.
    - Labels: 50% positives in every file.
    - Regions: identical in both classes: intron 90.3%, CDS 5.9%, 3' UTR 2.8%, 5' UTR 1.0% (HepG2 91.6% intron, K562 89.2%).
    - Composition: positives have G 24.9% vs 21.5%, GC 46.4% vs 42.5%.
    - N: 146 windows (5 positive, 141 negative; 1,371 letters), never at the site.
    - Crosslink position: window centred for 99.94% of positives and 99.67% of negatives (shifted: 5,613 vs 31,289).
    - Exclusions: 1,431,582 of 5,493,160 gene rows had no site; 0 sites without a window.
    - Identical windows with conflicting labels: 22 sequences within a file, 46 within an RBP and cell line, 337 within an RBP, 77,639 over the whole table. 82,361 rows are genomic sites shared by overlapping genes (0 conflicting). 0 exact duplicates.
  - Independent verification (workflow `wf_46a2401d-f76`: 5 agents and 1 skeptic, own code, read-only):
    - dataset invariants 14/14: every reported number recomputed; all site_ids re-hashed, 0 mismatches;
    - source reconciliation 18/18: rows, sites and positives of all 279 files; 4 files rebuilt row by row, 0 differences; size and mtime of 10 sources and SHA-256 of 3 unchanged;
    - genome 10/10: 67,126 windows (30,132 random, all 36,902 shifted, all 146 with N), 0 mismatches against GRCh38.p14; a 1-bp shift is caught;
    - deliverables audit: found the `load_sequence_set` bug, the untested checks, the vacuous step-check pass and the missing HANDOFF entries;
    - report fact-check: 11 corrections, applied.
  - Mutation sweep: each named check of `src/data/checks.py` and `src/data/validation.py` forced to pass in turn, then the full test suite run (plugin and runner in the session scratchpad). Before: 73 of 119 caught. After: 118 of 119 (workflow `wf_063241ef-7a8`). The one left cannot fail (Open questions).
  - ruff clean; pytest 243 passed (was 222).
- **Dropped:**
  - The "unique apart from reported duplicates" relaxation: refuted by the review's skeptics and reverted (see the Step 7 entry).
  - The first submission, 24227204: failed after 6 s (Issue entry).
- **Not done:**
  - The other six lengths and embeddings, as asked.
  - No commit (Open questions).
  - Listed in Open questions and not changed: the profiler unit, the sbatch CPU request, a post-hoc check against the sources, and the five checks that crash on malformed input.

### 2026-12-01 19:55 · Job
- **What:** job **24227220** finished.
  - Command: `sbatch scripts/slurm/prepare_sequences.sbatch data.length=101` (gratis, epyc2, 4 CPUs, 32 GiB, 4 h; node bnode024).
  - COMPLETED, exit 0. Ran 16:32:48 to 17:57:37, 1 h 24 min 49 s. CPU time 1 h 20 min 38 s, so one of the 4 CPUs did the work.
  - `logs/rrb-prepare-sequences-24227220.err` holds only a pixi cache warning. Hydra folder: `outputs/slurm/rrb-prepare-sequences-24227220/`.
- **Files:** 279 eCLIP training files: HepG2 126 files (63 RBPs) and K562 153 files (77 RBPs), 98 distinct RBPs, 60.5 GB. Two discovery warnings: `clip_processed/iCLIP` is not a configured dataset (20 training files, not processed), and K562 HNRNPU has no rep2.
- **Time inside `prepare_sequences` (5,058 s):**
  - 8 s discovery and source checks;
  - 130 s SHA-256 of the 279 sources;
  - 79 min 24 s processing (per-file times sum to 4,730 s; median 17.0 s, range 11.7-24.8 s);
  - 2 min 36 s final checks and moving the files into place.
- **Memory:**
  - Per-file peak 13.1 GB (HepG2 HNRNPM rep2). The log says 12.8 because of the profiler unit (Open questions).
  - Median per-file peak 9.3 GB. SLURM's sampled MaxRSS: 8.8 GB (8,582,363 KiB).
  - Much of each peak comes from the source format. Every source file stores `seq_col` as one dictionary page of 0.63-1.06 GB (written by Polars, one row group, ZSTD), and pyarrow holds about twice that while reading.
- **Output** `<root>/sequences/L101/train/`:
  - `sequences.parquet`: 3,730,440,531 B; 18,740,250 rows x 19 columns, 279 row groups, Snappy. site_id and seq_id take 65% of the file, seq 24%. All seven lengths would take about 40 GB.
  - `summary.csv`, `excluded.parquet` (0 rows), `sources.csv`, `config.yaml`, `prepare_sequences.log`.
- **Checks in the job:**
  - 5/5 source checks; 56/56 step checks in each of the 279 files (15,624 in total); 18/18 final checks.
  - The job loaded its code before uniqueness was made strict again (16:43). Its log therefore names the check "site_id unique (apart from reported duplicates)". With 0 duplicates reported this equals the strict check, which passed afterwards.
- **Storage:** `df -h` on the storage root showed 2.0 TiB free of 60 TiB (97%) at 16:30, and 23 TiB free of 80 TiB (72%) at 18:50: the lab quota was raised. This resolves the storage item, which was removed from Open questions.

### 2026-12-01 17:47 · Question
- **Q:** "where is the best place to save all the rbps that we will be working with"
- **A:** Keep two things apart. (1) The choice of RBPs: `conf/data/default.yaml`, e.g. `rbps: null` (null = every RBP discovered in `data.cell_lines`) or a list of names, plus named subsets in `conf/experiment/`. It goes in `data/` because embedding, inference and evaluation all use the same set, not only preprocessing. (2) Per-RBP facts (gene symbol, UniProt, length, cell lines, embedding row): not copied into the repo. They already exist in `protein_embedding/data/rbp_proteins_metadata.csv`, `rbp_proteins_unresolved.csv` and `esm2_t33_650M/embedding_metadata.csv`. If a single benchmark table is wanted, build it from discovery + `embedding_metadata.csv` with a function in `src/data/` and write it to a new `paths.rbp_table` under the storage root. Offered to implement; nothing changed yet.
- **Ran:** checked storage: 63 HepG2 + 77 K562 folders = 98 distinct eCLIP RBPs; every one has a row in `esm2_t33_650M/embedding_metadata.csv` (0 missing).
- **Not done:** no config or code change, because the user asked where, not to implement.

### 2026-12-01 16:33 · Change
- **Q:** Step 9: "Implement Step 9 using a modular Hydra configuration structure that is extensible to the entire RNA benchmark project ... shared conf/config.yaml with groups paths/, data/ (dataset definition, cell lines, split and sequence length), preprocessing/ ... later model/, embedding/, inference/, evaluation/, experiment/ ... data.length shared ... Hydra interpolation for shared paths ... entry point `python -m src.data.prepare_sequences [data.length=101 | -m data.length=21,...,1001]` ... process files individually and write incrementally to Parquet; one sequences.parquet and summary.csv per length; validate before finalizing; save resolved config and logs; tests and an integration test on a subset in a temporary output directory; README and HANDOFF. Do not launch full generation."
- **A:**
  - Config: `conf/config.yaml` documents the groups; `conf/data/default.yaml` = `protocol`, `cell_lines`, `replicates`, `splits`, `split: train`, `length: 101` + the example file (`cell_line`, `rbp`, `replicate`, `dir` by interpolation); new `conf/preprocessing/default.yaml` (`drop_columns`, `validate`, `overwrite`, `files`, `max_files`, `integration_files`) replaces `conf/sequences/`; `conf/paths/default.yaml` adds `sequence_set_dir: ${paths.sequences_dir}/L${data.length}/${data.split}`; Hydra run dirs under `outputs/<job name>/...`. `model/` and `evaluation/` remain the scaffold placeholders.
  - Code: `window_radius(length)` (odd positive int -> W), `dataset_dirs(protocol, cell_lines)`, `arrow_schema()` (non-nullable fields: a missing value cannot be written), `summary_row`, `write_site_tables` (one row group per file), `check_sequences_file` (validates the written file in batches), `src/data/prepare_sequences.py` (`prepare_sequences(cfg)` Hydra-free; writes to a staging folder, validates, then moves files into place; `main()` = `@hydra.main` wrapper). Not imported by `src.data` (avoids a runpy warning).
  - Tests: `tests/test_prepare_sequences.py` (14: outputs, equivalence with `process_files`, exclusions, resolved config, invalid lengths, no overwrite, file selection, failed validation leaves nothing, discovery issues, CLI single run, CLI multirun, CLI even length) + config, window_radius, dataset_dirs, schema, writer and file-validation tests. Fixed while testing: sweep subfolder named by overrides created nested folders (back to `${hydra.job.num}`); my fixture lacked test-split files.
  - Real-data integration test (5 files, temp output, CLI): L=101 single run 386,554 sites, 76 s, 14/14 checks, Hydra folder and copied log; multirun L=21 and L=1001: 386,554 and 386,550 sites (4 sites in 2 short K562 AUH genes excluded at L=1001), 169 s. Memory: per-file peak 8.8-10.2 GB follows file size (no leak: RSS before each file stays 0.6-1.1 GB).
  - Docs: README (Configuration, Sequence preparation), CLAUDE.md (entry points may be `python -m src.<group>.<task>`; storage keys; SLURM jobs may call `python -m`).

### 2026-12-01 16:33 · Change
- **Q:** Step 8: "Create `process_file(path, window)` combining all previous functions ... iterate over the discovered training files of eCLIP_HepG2 and eCLIP_K562 ... process files individually ... integration test on a small subset (multiple proteins, both cell lines, different replicates), window = 50 ... tests for equivalence, discovery, schemas, row counts, metadata and labels, unique identifiers, sequence lengths and clip_index, exclusion accounting, order independence, unchanged inputs ... report statistics per file, time and peak memory."
- **A:** `src/data/pipeline.py`: `process_file` (steps 1-7 with every step's checks, 56 per file, raises on failure; returns sites, excluded sites with metadata, exclusion counts), `iter_process_files` (one file at a time, time/memory via `profile`), `process_files`, `file_fingerprints`; `src/data/schema.py` (`FINAL_DTYPES`, 19 columns); `select_files` in discover.py; checks `check_processed_files`, `check_same_sites`, `check_files_unchanged`. 16 pipeline tests + checker tests. Notebook step 8 on 5 files (HepG2 AUH rep1/rep2, HepG2 QKI rep1, K562 AUH rep2, K562 HNRNPU rep1): `process_file` equals the step-by-step result; 386,554 sites, 79 s, every check passed; reversed file order gives identical rows; input files unchanged (size, mtime, SHA-256). Asked about "21 agreed columns" (19 exist; Open questions).

### 2026-12-01 16:33 · Change
- **Q:** Step 7: "stable site and sequence identifiers: site_id = deterministic hash (SHA-256) of gene_id, pos_col, chrom_col, start_col, end_col, strand_col, RBP, cell_line, replicate, split; seq_id = {site_id}_L{length}; independent of index, order and length; tests ...; demonstrate same site_id / different seq_id for two window sizes; investigate and report duplicates without removing them."
- **A:** `src/data/identifiers.py`: `site_id` = SHA-256 hex of `json.dumps(["site_id/v1", *values], separators=(",", ":"), ensure_ascii=True)` (ints for positions and replicate, strict types), `seq_id`; `add_identifiers` (never overwrites, raises on missing columns/values or wrong types); duplicate reports `find_duplicate_observations`, `find_shared_genomic_sites` (several genes only), `find_identical_windows`, `duplicate_summary`. Checks `check_identifiers` (recomputes site_id with an independent reference implementation) and `check_ids_across_windows` (incl. coverage). Real data (AUH rep1 train): 0 duplicate observations, 64 genomic sites shared by two overlapping genes (128 rows, positives, identical windows); W=50 vs W=25: same 69,082 site_ids, different seq_ids.
  - Independent review (workflow: 4 lenses, each finding checked by a skeptic). Fixed: docstring/notebook gave the hashed text without the compact separators (ID-1, confirmed); exact duplicates were also counted as shared genomic sites (HS-4/DUP-1/PE-2); `check_identifiers` did not recompute the hash independently (HS-3/PE-3); cross-file/dataset uniqueness checks would fail on duplicates that step 7 keeps and reports (PE-1/DUP-5: now "unique apart from reported duplicates", using the new per-file count `duplicate observations (site_ids)`); `check_ids_across_windows` needed coverage (DUP-3/PE-5/HS-5); identical windows under different site_ids were not reported (DUP-2); per-file counts extended (DUP-4); notebook example selected by identity fields (DUP-6); tests HS-1, HS-2, PE-4. Refuted and not changed: ID-2, ID-3. site_id values are unchanged by all fixes.
  - **Correction (2026-12-01 19:14):** this entry was written before all skeptic verdicts were in (workflow `wf_cc67f3d6-191`, journal in the session folder). Confirmed: ID-1, DUP-1, HS-1, HS-2, HS-3, HS-4, PE-2, PE-3, PE-4. Refuted: ID-2, ID-3, DUP-2 to DUP-6, HS-5, PE-1, PE-5. For PE-1/DUP-5 the skeptics found that strict uniqueness fails loudly, removes nothing and matches the Step 8 request for unique identifiers, and that allowing duplicates is a policy choice for the user. So the "unique apart from reported duplicates" relaxation was reverted at 16:43: `site_id`/`seq_id` uniqueness is strict again (`src/data/checks.py`), and the policy is in Open questions. The changes made for the other refuted findings (identical windows DUP-2, coverage check DUP-3/PE-5/HS-5, extra counts DUP-4, notebook example DUP-6) were kept as additions that change no result.

### 2026-12-01 16:32 · Issue
- **What:** Job 24227204 failed after 6 s (exit 1), before processing anything (nothing written): `pixi shell-hook` sources activation scripts that read unset variables (`hwloc` bash completion: `ZSH_VERSION: unbound variable`), and the sbatch uses `set -u`. Fix in `scripts/slurm/prepare_sequences.sbatch`: `set +u` around the `eval "$(pixi shell-hook ...)"`. Reproduced and verified the fix under `set -euo pipefail` with a clean environment. Resubmitted the same command -> job **24227220**.

### 2026-12-01 16:30 · Job
- **Q:** Step 10: "generate only the complete dataset for length=101".
- **A:** Submitted `sbatch scripts/slurm/prepare_sequences.sbatch data.length=101` -> job **24227204** (gratis, epyc2, 4 CPUs, 32G, 4 h). Runs `python -m src.data.prepare_sequences` on all 279 training files (HepG2 126, K562 153; 60.5 GB) into `<root>/sequences/L101/train/` (did not exist). Pre-flight: config resolved with `--cfg job`, all 279 source files pass `check_source_files`, 2.0 TB free on /storage (97% used). Environment: pixi env via `pixi shell-hook` (no conda env exists). Code is the uncommitted working tree (git HEAD 6f0b12c does not contain it); provenance in the run's config.yaml and log.

### 2026-12-01 16:10 · Decision
- **Q:** "In Handoff I would like you to also document everything that Claude does, modifies and why it does what."
- **A:** From now on every entry records what Claude did and why, not only the result. Added the rule to `CLAUDE.md` and to **How to use**, with an entry template.
- **Changes:**
  - `CLAUDE.md` (changed): new bullet under the HANDOFF rules listing what each entry must record (files with reasons, unrequested choices with reason and the option not taken, what was run, what was dropped, what was left out). Why: `CLAUDE.md` is loaded into every Claude session, so the rule applies in future sessions, not only this one.
  - `docs/HANDOFF.md` (changed): one bullet in **How to use** and an entry template with **Changes / Choices / Ran / Dropped / Not done** lines. Why: a fixed template makes the "why" hard to skip and keeps entries comparable.
- **Choices:** The template replaces the old **Files:** line with **Changes:** (one line per file with its reason). Why: a bare file list says what was touched but not why. Quick questions still need only **Q** and **A**, so the log does not fill with empty headings.
- **Not done:** Older entries were not rewritten to the new format. Why: they already list the files and most choices; filling in reasons afterwards would mean guessing what an earlier session was thinking.

### 2026-12-01 15:49 · Question
- **Q:** Step 7 request (stable site_id/seq_id) pasted again while Step 7 was in progress.
- **A:** Step 7 is implemented (`src/data/identifiers.py`, checks, 132 passing tests) and the notebook runs from the start with step 7 outputs. An independent review (4 lenses, each finding checked by a skeptic) is still running; its confirmed findings will be fixed, tests and notebook rerun, and the full Step 7 entry logged before stopping for review.

### 2026-12-01 15:32 · Change
- **Q:** "Implement Step 6 — adding experimental metadata. Extract the metadata from the source file path (e.g. clip_processed/eCLIP_HepG2/AUH/rep2_train.parquet). Add cell_line, replicate, split to the site-level DataFrame. Extract the protein name from the directory and validate that it matches the existing RBP column; do not overwrite it. Reuse existing discovery/metadata functions. Functions in src/data/, exported, used in the notebook. Tests for correct extraction, invalid paths, RBP mismatches, missing values, data types, unchanged row counts, preservation of existing columns. Show source path, extracted metadata, resulting DataFrame and validation results. Run all tests, update HANDOFF. Stop for review; no identifiers or Parquet files."
- **A:** Step 6 done.
  - `src/data/discover.py`: `SplitFileInfo` (dataset, cell_line, rbp, replicate, split, path) and `parse_split_path(path, splits=None)`, built on the same `SPLIT_FILE_RE` and `cell_line_of` as `discover_split_files` (discovery itself unchanged). `ValueError` for a bad file name, missing `<dataset>/<RBP>/` folders, a dataset folder not `<protocol>_<cell_line>` (e.g. `iCLIP`), or a split not in `splits`.
  - `src/data/metadata.py` (new): `METADATA_DTYPES`, `add_experiment_metadata(sites, source)` (path or `SplitFileInfo`): adds `cell_line` (str), `replicate` (int64), `split` (str); `ValueError` if `RBP` has missing values or differs from the protein folder, or a metadata column already exists (never overwrites). Input not modified.
  - `src/data/checks.py`: `check_experiment_metadata(before, after, info)` (9 checks).
  - Tests: `test_discover.py` (+12: example paths incl. rep2_train, 7 invalid paths, configured splits, agreement with `discover_split_files`), `tests/test_metadata.py` (new, 10: values, path or parsed info, dtypes, no missing values, rows and existing columns unchanged, empty table, RBP mismatch, missing RBP, invalid path, no overwrite), `test_checks.py` (+1 with 4 broken cases). **86 tests pass**, ruff clean.
  - Notebook: step 6 cells (source path, parsed metadata vs the step-1 discovery row, result, dtypes, checks); executed from a fresh kernel (26 code cells, no errors, 80 s, no functions defined). AUH rep1 train: (69,082, 14) -> (69,082, 17); all sites HepG2 / 1 / train / AUH; 9/9 checks pass; step time < 0.01 s.
- Stopped after step 6 for review. No identifiers or files written. Not committed.
- **Files:** `src/data/discover.py`, `src/data/metadata.py` (new), `src/data/checks.py`, `src/data/__init__.py`, `tests/test_discover.py`, `tests/test_metadata.py` (new), `tests/test_checks.py`, `notebooks/sequence_pipeline.ipynb`.

### 2026-12-01 15:15 · Change
- **Q:** (two messages) "For all previous and future steps, implement the actual functions outside the notebook in src/data/, and import and use those functions within notebooks/sequence_pipeline.ipynb. The notebook should only demonstrate, execute, inspect and validate each step on real data. Do not define preprocessing functions or duplicate implementation logic inside the notebook. For each function, implement automated tests and execute them." Then: "Review all previously implemented steps (1 discovery and loading, 2 cleaning, 3 windowing at gene level, 4 exploding, 5 binary labels: add `label`, True -> 1, False -> 0) ... Review the previous memory-sharing implementation ... Avoid unnecessary refactoring ... Run all tests and execute the notebook from the beginning. Update docs/HANDOFF.md. Do not proceed beyond Step 5."
- **A:** Review found in the notebook: `show_tree` and `memory_gb` defined inline; inline validation logic in steps 2-4 (filter re-implemented, window loop, expected-site loop, lambda for shifted windows); loading listed under step 2; no step 5. The memory-sharing workaround (`share_values`) was already removed and nothing references it; `explode_sites` stays (used by `explode_windows`). Windowing runs before exploding.
  - New in `src/data/`: `discover.py` `format_tree`, `summarize_split_files`, `rbp_overlap`; `clip.py` `RBPKIT_COLUMNS`; `windows.py` `mark_site`, `window_summary`, `shifted_window_rows`; `labels.py` (new) `add_binary_label` (int64, keeps `is_crosslinked`, `ValueError` if not boolean); `checks.py` (new) `check_input_rows`, `check_clean_rows`, `check_windows`, `check_window_sites`, `check_labels`, `require_checks` (each returns `{check: passed}`, recomputed independently); `profiling.py` (new) `profile`, `StepStats`, `memory_gb`, `reset_peak_memory`. All exported from `src.data`. Existing step functions unchanged.
  - Tests: `tests/helpers.py` (shared synthetic rbpkit rows, moved out of `test_explode_windows.py`; `tests/__init__.py` added so it imports), new `test_checks.py`, `test_labels.py`, `test_profiling.py`, additions to `test_discover.py`, `test_windows.py`. Two of my new test expectations were wrong at first (swapped two positive labels; wrong list of failing checks for a wrong radius); fixed the tests, not the code. **63 tests pass**, ruff clean.
  - `notebooks/sequence_pipeline.ipynb` rebuilt as steps 1-5 + time/memory table + pytest run; no functions defined in it. Executed from a fresh kernel twice (23 code cells, no errors, ~68 s). Every check table passes. AUH rep1 train: 837 files found; load (20,246, 15) -> clean (14,478, 10) -> windows (14,478, 14) -> sites (69,082, 13), 0 invalid -> labels 34,541 x 1 / 34,541 x 0. Per step (notebook process): load 3.9 s, clean 0.9 s, windows 0.3 s, explode 0.9 s, labels <0.01 s; peak 5.2 GB (from loading).
  - Not changed: `train_file_exploration.ipynb` (still defines its own FASTA reader; not one of the five steps) and `data_exploration.ipynb`.
- Stopped after step 5 for review. Not committed.
- **Files:** `src/data/{discover,clip,windows,labels,checks,profiling,__init__}.py`, `tests/{__init__,helpers,test_checks,test_labels,test_profiling,test_discover,test_windows,test_explode_windows}.py`, `notebooks/sequence_pipeline.ipynb`.

### 2026-12-01 15:05 · Question
- **Q:** Same step-4 request as 14:45 pasted again ("validate that all ten site-specific list columns have equal lengths ... drop seq_col ... explode ... record and remove invalid windows ... tests ... regression test ... execution time and peak memory ... stop after this step for my review").
- **A:** Already done at 14:45; nothing changed since (`src/data/__init__.py` is the 14:43 version with the step-4 exports). Reran: ruff clean, 45 tests pass; notebook 19/19 code cells with outputs, no errors, all 13 real-data checks PASS. Repeated the summary; still waiting for review and the open decisions.

### 2026-12-01 14:46 · Change
- **Q:** "Proceed to the next step in notebooks/sequence_pipeline.ipynb: 1. validate that all ten site-specific list columns have equal lengths within each row; 2. drop seq_col before exploding; 3. explode [pos_col, chrom_col, start_col, end_col, strand_col, region_col, RBP, is_crosslinked, seq, clip_index] simultaneously; 4. record and remove observations where extraction was impossible (gene shorter than the requested length); 5. reset the index and restore scalar dtypes. Preserve remaining metadata. Implement and execute tests for list alignment, row counts, scalar values, metadata preservation, position-sequence correspondence, label preservation, invalid window accounting, sequence lengths, clip_index bounds; regression test window-then-explode vs explode-then-window on synthetic data. Report execution time and peak memory. Show representative gene rows and their site rows. No labels, identifiers or Parquet files yet. Stop for review."
- **A:** Step 4 of the sequence pipeline.
  - `src/data/windows.py`: `WINDOW_LIST_COLS` (8 site lists + `seq`, `clip_index`); `explode_windows(rows)` -> `WindowSites(sites, invalid)`: checks alignment of the 10 lists, drops `seq_col`, explodes via `explode_sites`, splits sites with `seq is None` into `invalid` (raises if `seq` and `clip_index` disagree), resets index, dtypes int64 (`pos_col`, `start_col`, `end_col`, `clip_index`, `window`, `length`), bool (`is_crosslinked`), str (others).
  - `tests/test_explode_windows.py` (new, 10 tests on a synthetic set: shifted/centred windows, a 5-nt gene with no window, an empty row, an extra metadata column): misaligned lists and seq/clip_index disagreement raise; row counts; scalars and dtypes; metadata preserved and `seq_col` dropped; seq[clip_index] = seq_col[pos] and window = slice; labels; invalid accounting; lengths and clip_index bounds; regression window-then-explode == explode-then-window (`assert_frame_equal`). Checked that the regression test fails on a deliberately off-by-one window. All 45 tests pass, ruff clean.
  - Notebook step 4 executed (step 3 now also times `add_windows`). AUH rep1 train: (14,478, 14) gene rows -> (69,082, 13) sites + 0 invalid; 13 checks on the real data all PASS (expected records built with plain loops); 34,541 positives / 34,541 negatives; site table 16 MB. Examples: gene ENSG00000116731.23 positive row (4 sites) and negative row (4 sites), and row 374 with a shifted window (clip_index 6).
  - Time and memory (separate run, one train file): load 4.8 s (cached; ~50 s cold), clean 0.9 s, add_windows 0.3 s, explode_windows 0.9 s; peak RSS 5.2 GB for the whole process, set by loading/cleaning; explode adds no measurable peak.
- Stopped for review. No labels, identifiers or files written.
- **Files:** `src/data/windows.py`, `src/data/__init__.py`, `tests/test_explode_windows.py` (new), `notebooks/sequence_pipeline.ipynb`. Not committed.

### 2026-12-01 14:35 · Question
- **Q:** Same windowing request as 14:32 pasted again ("change the order of operations ... windowing directly on the cleaned gene-level DataFrame ... Do not explode the DataFrame yet. Show me the resulting DataFrame and execute the validation tests").
- **A:** Already done at 14:32; nothing changed since. Reran checks: ruff clean, 35 tests pass; notebook step 3 outputs intact (15/15 code cells, no errors; all 69,082 sites validated). Repeated the summary and the three open decisions (W, DNA vs RNA letters, shifted windows).

### 2026-12-01 14:33 · Change
- **Q:** "Change the order of operations to avoid duplicating full gene sequences altogether. Perform windowing directly on the cleaned gene-level DataFrame: for each row iterate over pos_col and extract RNA windows from seq_col. New aligned list columns `seq` (windows) and `clip_index` (position of the CLIP nucleotide in its window); scalar columns `window` (W) and `length` (2W + 1). Shift the window if one side lacks context; None placeholder if the gene is too short. Implement only the windowing function, apply it in notebooks/sequence_pipeline.ipynb, adjust the previous pipeline. Do not explode yet. Show the resulting DataFrame and run the validation tests."
- **A:** Step 3 is now windowing (explode moves to a later step, after dropping `seq_col`).
  - `src/data/windows.py` (new): `extract_window(seq, pos, radius)` -> `(window, clip_index)`; start = `pos - W` clamped to `[0, len(seq) - L]`, so the window shifts inwards at gene ends; `(None, None)` if `len(seq) < L`; `ValueError` for negative W or pos outside seq. `add_windows(rows, radius)` adds `seq`, `clip_index` (lists aligned with `pos_col`), `window`, `length`; input not modified.
  - `conf/sequences/default.yaml`: `window: 50` (placeholder, see Open questions).
  - Removed the step-3 sharing workaround (`share_values`, `explode_sites(shared_cols=...)` and its test); `explode_sites` docstring now says to drop `seq_col` first. `sites.py` docstring gives the new order.
  - `tests/test_windows.py` (new, 18 tests: centred, shifted at both ends, exact length, too short, W=0, window[clip_index] = seq[pos] for every position, invalid input, DataFrame alignment and unchanged input). One test of mine used W=5 on a 10-nt sequence (expects None) and failed; fixed the test values. All 35 tests pass; ruff clean.
  - Notebook: old explode cells replaced by step 3 windowing + validation, executed. AUH rep1 train, W=50: (14,478, 10) -> (14,478, 14); all 69,082 sites pass (aligned lists, length 101, `seq[clip_index] == seq_col[pos]`, window = slice of `seq_col`); no None (no site in a gene < 101 nt); no window contains N. Centred: 34,530 positive / 34,457 negative; near gene start: 10 / 52; near gene end: 1 / 32.
- **Files:** `src/data/windows.py` (new), `src/data/sites.py`, `src/data/__init__.py`, `conf/sequences/default.yaml`, `tests/test_windows.py` (new), `tests/test_data.py`, `notebooks/sequence_pipeline.ipynb`. Not committed.

### 2026-12-01 14:14 · Question
- **Q:** "explain what you just changed and did"
- **A:** Explained step 3: plain `explode` on Arrow-backed `seq_col` copied each gene sequence once per site (14.65 G chars, killed at 13.5 GB); `share_values` converts `seq_col` to Python strings with one object per distinct sequence, so `explode` copies only references; `explode_sites` calls it before exploding, then casts `pos_col`/`start_col`/`end_col` to int64 and `is_crosslinked` to bool. Also the new test, the notebook cells and checks. No code changes.

### 2026-12-01 14:14 · Change
- **Q:** "Explode the following eight aligned list columns simultaneously using pandas [pos_col, chrom_col, start_col, end_col, strand_col, region_col, RBP, is_crosslinked]. Each resulting row must correspond to one CLIP or control position. Duplicate the gene-level metadata and full RNA sequence across the resulting rows. Reset the index. Validate that the number of rows equals the sum of the original position-list lengths after filtering. Show one original gene row and all corresponding exploded rows."
- **A:** Step 3 of the sequence pipeline, using `explode_sites` (`src/data/sites.py`).
  - **Issue found:** in pandas 3, `seq_col` is Arrow-backed `str`, so `explode` copied the full gene sequence per site: 14.65 G characters for AUH rep1 train (69,082 sites) vs 0.71 G unique; the process was killed at 13.5 GB. Fix: new `share_values()` converts `seq_col` to `object` with one Python string per distinct sequence, and `explode_sites(..., shared_cols=("seq_col",))` uses it, so every site row holds the full sequence but points to the shared object. Now 1.4 s, no extra memory, 7,239 sequence objects for 7,239 genes. `seq_col` dtype in the site table is `object`.
  - Result: (14,478, 10) gene rows -> (69,082, 10) site rows = sum of `pos_col` lengths (asserted); RangeIndex 0..69,081; 34,541 positives, 34,541 negatives; `pos_col`/`start_col`/`end_col` int64, `is_crosslinked` bool.
  - Check on gene row 2 (ENSG00000116731.23, positive, 4 sites, 124,892 nt): site rows 2-5 equal list entries 0-3 in all eight columns; `gene_id` and full `seq_col` repeated; `start_col - pos_col` = 13,700,187 (gene start) on every row.
  - `tests/test_data.py`: sharing test (18 pass). Notebook `sequence_pipeline.ipynb` step 3, executed.
- **Note for later steps:** do not write `seq_col` per site to disk (would materialise ~15 GB per train file); cut windows first.
- **Files:** `src/data/sites.py`, `src/data/__init__.py`, `tests/test_data.py`, `notebooks/sequence_pipeline.ipynb`. Not committed.

### 2026-12-01 14:10 · Change
- **Q:** "Starting from the loaded DataFrame: 1. Verify that the site-specific lists are aligned within each row. 2. Drop rows where pos_col is an empty list. 3. Drop exactly these five columns [utr3_coordinates, utr5_coordinates, exon_coordinates, intron_coordinates, full_coordinates]. Keep all other columns unchanged. Show shape before and after, number of removed rows, remaining columns, first rows. Do not explode the data yet."
- **A:** Step 2 of the sequence pipeline.
  - `src/data/sites.py`: new `check_sites_aligned(rows)` (returns sites per row, raises `ValueError` on misaligned lists), `drop_rows_without_sites(rows)` (index reset), `clean_gene_rows(rows, drop_columns)` (both + drop columns; `KeyError` if a column is missing). `explode_sites` now reuses them (error message: "N rows have site lists of different lengths"). Exported from `src.data`.
  - `conf/sequences/default.yaml`: `drop_columns` with the five columns.
  - `tests/test_data.py`: 5 new tests (17 total pass).
  - `notebooks/sequence_pipeline.ipynb`: step 2 cells, executed (outputs saved). The exploration notebook stays untransformed.
  - Result (eCLIP_HepG2/AUH/rep1 train): all 20,246 rows aligned over 8 list columns; shape (20,246, 15) -> (14,478, 10); 5,768 rows removed; remaining columns `gene_id, seq_col, pos_col, chrom_col, start_col, end_col, strand_col, region_col, RBP, is_crosslinked`, values and dtypes identical to the kept rows (`assert_frame_equal`). 14,478 rows = 7,239 genes x 2 (positive and negative row).
- **Files:** `src/data/sites.py`, `src/data/__init__.py`, `conf/sequences/default.yaml`, `tests/test_data.py`, `notebooks/sequence_pipeline.ipynb`. Not committed.

### 2026-12-01 14:04 · Question
- **Q:** Same request as 14:01 pasted again ("Create a data exploration notebook and load one representative rep{x}_train.parquet ... Do not transform the data yet.").
- **A:** Already done at 14:01. Checked: `notebooks/train_file_exploration.ipynb` intact, 18/18 code cells with saved outputs, no errors; `src/data/` unchanged since 13:18. Pointed to the notebook and repeated the summary; asked whether something should differ.

### 2026-12-01 14:01 · Change
- **Q:** "Create a data exploration notebook and load one representative rep{x}_train.parquet file using the configured paths. Show shape and columns, dtypes, first rows, the full RNA sequence column and its length, the site-specific list columns, rows with empty position lists, the distribution of list lengths. Verify from the RBPKit implementation whether pos_col is a zero-based index into the stored RNA sequence and whether the sequence is already strand-oriented. Do not transform the data yet."
- **A:** New `notebooks/train_file_exploration.ipynb`, executed with the pixi kernel (outputs saved, ~70 s, ~5 GB peak). File from config: `cfg.data` = eCLIP_HepG2/AUH/rep1 train, 213 MB, 42nd percentile of the 279 train files. Results: shape (20,246, 15), 1.5 GB in pandas; 2 rows per gene (10,123 genes); seq length 63 nt to 2.47 Mb (median 36.7 kb); alphabet A/C/G/T/N, no lowercase, N in 13 genes, no site on N; 5,768 empty rows (28.5%, 2,884 genes with both rows empty); site list columns aligned in every row; sites per non-empty row median 2, max 162; positive and negative rows of a gene equal length.
- rbpkit code (`temp/misaac/code/rbpkit`, the copy the prepare job ran; not a git repo): `RBP.py` 3-12 and 247-274 (`pos = s - gene_start` on +, `(gene_end - 1) - s` on −), 292-294 (reverse complement on −), 296-299 (no upper-casing / U conversion in this run); `kit.py` 1812-1815 (negatives, same formulas). Verified on the file: all 69,082 sites follow the formula and lie in the sequence; base = oriented genome base 300/300; 100/100 genes = genome (+) or its reverse complement (−). **`pos_col` is 0-based into `seq_col`; `seq_col` is already strand-oriented (DNA alphabet).**
- **Files:** `notebooks/train_file_exploration.ipynb` (new), `docs/DATA.md` (N, rbpkit code location). Checks pass. Not committed.

### 2026-12-01 13:35 · Question
- **Q:** Same request as 13:19 pasted again ("Explore the configured clip_processed/ directory ... Do not process the Parquet files yet.").
- **A:** Already done in the previous turn. Reran `discover_split_files`: unchanged (837 split files; HepG2 63 RBPs / 126 train files, K562 77 RBPs / 153 train files; issues: `iCLIP/` unexpected, K562 HNRNPU rep2 missing). Notebook not yet run (no outputs). Asked whether something should differ (e.g. train files only).

### 2026-12-01 13:20 · Change
- **Q:** "Explore the configured clip_processed/ directory. It should contain eCLIP_HepG2/ and eCLIP_K562/, with subdirectories per protein, files rep{x}_train.parquet. Dynamically discover these files and extract cell_line, RBP, replicate, split from their paths. Show the directory structure, number of proteins per cell line, number of replicate files, and any missing or unexpected files. Do not process the Parquet files yet."
- **A:** Step 1 of the sequence pipeline (path discovery only, no file opened):
  - New config group `conf/sequences/default.yaml` (`datasets: [eCLIP_HepG2, eCLIP_K562]`, `replicates: [1, 2]`, `splits: ${data.splits}`), added to `conf/config.yaml` defaults.
  - `src/data/discover.py`: `discover_split_files(clip_dir, datasets, splits, replicates)` -> `SplitFiles(files, issues)`; `files` has `cell_line, rbp, replicate, split, dataset, path`; `issues` lists missing (dataset, replicate, split file, RBP without files) and unexpected (unconfigured folders, unknown files, unconfigured replicate/split). `cell_line_of("eCLIP_HepG2") == "HepG2"`. `rep*_report.json` and `gtfs/` are known extras.
  - `tests/test_discover.py` (4 tests, synthetic folders). `notebooks/sequence_pipeline.ipynb` (was empty): step 1 cells.
  - Result: 837 split files. HepG2 63 RBPs, 126 RBP-replicates, 378 files; K562 77 RBPs, 153 RBP-replicates, 459 files; 42 RBPs in both, 98 distinct. Issues: `iCLIP/` unexpected (not configured), K562 HNRNPU rep2 missing. No other missing or unknown files.
- Checks: ruff + pytest (12) pass. Not committed.
- **Files:** `conf/sequences/default.yaml` (new), `conf/config.yaml`, `src/data/discover.py` (new), `src/data/__init__.py`, `tests/test_discover.py` (new), `notebooks/sequence_pipeline.ipynb`

### 2026-12-01 13:11 · Change
- **Q:** "We are going to implement the RNA sequence preparation pipeline step by step. Do not implement future steps until I explicitly ask. First, verify the existing Hydra configuration and ensure that all storage paths are centralized. Root `/storage/research/dbmr_luisierlab/projects/rna_benchmark`, input `clip_processed/`, output `sequences/`. Use the existing configuration structure where possible. Avoid hardcoding paths in scripts and notebooks. Show me the configuration changes before proceeding."
- **A:** Verified: the only absolute path is `paths.root` in `conf/paths/default.yaml` (env override `RNA_BENCHMARK_ROOT`); all other paths derive from it; `conf/data/default.yaml` uses `paths.clip_dir`; scripts, sbatch files and the notebook use `cfg` only (the test keeps the default root as the expected value). `preprocessed_dir` was unused. Changes:
  - `conf/paths/default.yaml`: `preprocessed_dir` replaced by `sequences_dir: ${paths.root}/sequences`.
  - `tests/test_config.py`: asserts `clip_dir` and `sequences_dir` defaults; env-override test now covers every storage key.
  - `README.md`, `CLAUDE.md`: `preprocessed` -> `sequences`.
- Checked: `python scripts/run.py --cfg job --resolve --package paths` resolves `sequences_dir` to `<root>/sequences`; root is writable; `sequences/` does not exist yet (created on first write). ruff + pytest pass (8). Not committed. Found: smoke test references missing `conf/experiment/example.yaml` (Open questions).
- **Files:** `conf/paths/default.yaml`, `tests/test_config.py`, `README.md`, `CLAUDE.md`

### 2026-12-01 12:49 · Question
- **Q:** "to access the nucleotide of cross linking what do we use"
- **A:** `seq_col[pos_col]` (0-based index into the gene sequence, already strand-oriented). On the site table: `sites["xl_base"] = [seq[p] for seq, p in zip(sites["seq_col"], sites["pos_col"])]`, positives = `sites[sites["is_crosslinked"]]`. Same base from the genome: FASTA[`chrom_col`][`start_col`:`end_col`], reverse complement on −. Verified 300/300 on AUH rep1 val.

### 2026-12-01 12:48 · Question
- **Q:** "Let's build the data preparation pipeline step by step. Do not implement the entire pipeline yet. First, explore the existing RBPKit-processed eCLIP data using the configured storage paths. Identify the available files, RBPs, cell lines, columns, coordinate conventions and how positive and negative sites are represented. Show me the findings before proceeding."
- **A:** Explored all of `paths.clip_dir`; full write-up in `docs/DATA.md`. Main points:
  - 3 datasets: eCLIP_HepG2 63 RBPs (rep1+2), eCLIP_K562 77 (rep1+2, HNRNPU rep1 only), iCLIP 20 (1 merged replicate, HeLa/Flp-In 293/Cal51). 897 parquet files, one schema; 299 reports, identical rbpkit parameters. GRCh38.p14 + GENCODE v44.
  - **Correction:** split files have two rows per gene (one all-positive, one all-negative row; both empty if no site kept), not one row per gene as logged earlier. `explode_sites` is still correct; earlier "770 genes without sites" = 770 rows = 385 genes. Fixed docstrings in `src/data/clip.py` and `src/data/sites.py`.
  - Coordinates checked against the genome FASTA (AUH, HNRNPU K562, FUS iCLIP): `seq_col` = gene span, uppercase, reverse complement on −; `start_col/end_col` 0-based half-open 1 nt; `pos_col` rule holds for all sites; base at `pos_col` = genome base.
  - Labels: 1:1 positives:negatives per gene and region, same center base, negatives ≥ 513 nt from positives. Unmatched positives dropped, so ~93% intronic. 19.7k–70.1k positives per RBP and replicate.
  - Splits gene-disjoint and identical across replicates. Homologs cross splits. Duplicate sites from overlapping genes. Negatives near gene ends more often than positives (padding would leak).
  - All 111 RBP names match `rbp_label` in the ESM2 embedding metadata; CGI99→NUDT21 mapping questionable (Open questions).
- **Files:** `docs/DATA.md` (new), `src/data/clip.py`, `src/data/sites.py` (docstrings). Checks pass (8 tests). Exploration scripts stayed in the session scratchpad.

### 2026-12-01 12:32 · Change
- **Q:** "I would like to process my data so maybe in src we should have a folder data/ where we have the different scripts"
- **A:** `src/data/` already existed (empty). Added one module per processing step, functions only (runnable entry points go in `scripts/` and call these):
  - `src/data/clip.py`: `split_path(data_dir, rbp, replicate, split)`, `load_split(..., columns=None)` (gene-level table, clear `FileNotFoundError`).
  - `src/data/sites.py`: `SITE_LIST_COLS`, `explode_sites(genes)` (checks list lengths, drops empty genes, explodes together, index 0..n-1, int64/bool dtypes).
  - `src/data/__init__.py` re-exports them: `from src.data import load_split, explode_sites`.
  - `tests/test_data.py`: 5 tests on a tiny synthetic table (no real data).
  - Pinned `pandas>=2.1` in `pyproject.toml` and `environment.yml` (needs `DataFrame.map`).
- Checks: `ruff check`, `ruff format --check`, `pytest` (8 passed). On AUH rep1 val: 2,632 genes -> 8,550 sites (4,275 positives). Not committed.
- **Next:** which processing steps to add (e.g. sequence windows around sites, merging splits/replicates, writing processed files) and whether to add a `scripts/prepare_data.py` entry point.
- **Files:** `src/data/__init__.py`, `src/data/clip.py` (new), `src/data/sites.py` (new), `tests/test_data.py` (new), `pyproject.toml`, `environment.yml`

### 2026-12-01 12:26 · Question
- **Q:** "How do I transform the gene-level DataFrame into a site-level DataFrame using pandas.explode()? Explode all aligned list columns (pos_col, chrom_col, start_col, end_col, strand_col, region_col, RBP, is_crosslinked) simultaneously ... preserve gene-level metadata, remove rows with empty site lists, reset the index, validate that all aligned lists have the same length before exploding."
- **A:** Gave an `explode_sites(genes)` function for the notebook: per-row list lengths via `DataFrame.map` (missing value = 0), raise `ValueError` if lengths differ within a gene, drop genes with 0 sites, `explode(list_cols, ignore_index=True)`, cast `pos_col`/`start_col`/`end_col` to int64 and `is_crosslinked` to bool. Tested on AUH rep1 val: 2,632 genes -> 8,550 sites (= sum of list lengths), 770 empty genes dropped, index 0..n-1; a mismatched-length input and an all-None row behave as intended. Not yet in `src/` (offered to move it to `src/data/` with a test).

### 2026-12-01 12:21 · Question
- **Q:** "how is it [pos_col] different from start_col"
- **A:** `start_col` = position on the chromosome (genome coordinates, 0-based, always counted on the + strand); `pos_col` = position inside this gene's `seq_col` (counted from the gene's 5′ end, strand-aware). Gene bounds are in `full_coordinates` (`chr:start:end:strand`, 0-based start). + strand: `pos = start_col - gene_start` (ENSG00000237491: 779886 - 778746 = 1140). − strand: `pos = gene_end - end_col` (ENSG00000230021: 827796 - 825728 = 2068). Use `pos_col` to cut sequence windows from `seq_col`, `start_col` to compare with other genomic data (GTF, BED, conservation tracks).

### 2026-12-01 12:20 · Question
- **Q:** "what does pos_col represent"
- **A:** One entry per sampled site in the gene: the 0-based index of that nucleotide in `seq_col` (gene sequence, transcript orientation), so `seq_col[pos_col]` is the base at the site. For positives (`is_crosslinked=True`) it is the eCLIP crosslink nucleotide; for negatives a matched control nucleotide in the same gene and region type, with the same base. Genomic version: `start_col`/`end_col` (0-based half-open, 1 nt; `end_col - start_col == 1` for all 8,550 AUH rep1 val sites). `pos_col = start_col - gene_start` on +, `gene_end - end_col` on −. Checked on AUH rep1 val: all `pos_col` inside the sequence; base counts identical for positives and negatives (A 675, C 644, G 849, T 2107), from `match_center_base: True`.

### 2026-12-01 12:18 · Question
- **Q:** "how can I find all those that have is crosslinked false"
- **A:** Use the per-site table `sites` (one row per sampled position): `neg = sites[~sites["is_crosslinked"]]`. On the per-gene `genes` table `is_crosslinked` is a list, so filter `sites` instead. AUH rep1 val: 4,275 negatives of 8,550 sites, in 931 genes. No gene has only negatives: every gene with a negative also has a positive (negatives are matched to positives within the gene).

### 2026-12-01 12:17 · Question
- **Q:** "how do i check the min length of a gene in genes"
- **A:** In `data_exploration.ipynb`, `genes` already has `gene_len = seq_col.str.len()`: use `genes["gene_len"].min()`, or `genes.nsmallest(5, "gene_len")[["gene_id", "gene_len", "n_pos"]]` to see which genes. `genes[["gene_len", "n_pos"]].describe()` (cell 16) also shows it in the `min` row. AUH rep1 val (2,632 genes): min 65 nt; the shortest genes have no sampled positions.

### 2026-12-01 12:14 · Question
- **Q:** "is it the python 3.12.16"
- **A:** Yes. Pixi env = Python 3.12.16; the system `/usr/bin/python3.12` (no ipykernel) is 3.12.15. Jupyter log at 12:14 shows `data_exploration.ipynb` now starts its kernel from `.pixi/envs/default/bin/python` (3.12.16). VS Code also wrote `"python-envs.defaultEnvManager": "ms-python.python:system"` into `.vscode/settings.json`; harmless.

### 2026-12-01 12:07 · Issue
- **Q:** "can you please look cause i cant find it" (the pixi kernel in the VS Code kernel picker)
- **A:** VS Code logs show the notebook kernel started at 11:59 with the system Python `/usr/bin/python3.12`, which has no `ipykernel`, so it died ("No module named ipykernel_launcher"). The Python Environments extension also tries to resolve a Mac interpreter (`/Users/.../anaconda3/envs/Bio-210/bin/python`) from synced user settings. Added `.vscode/settings.json` (git-ignored, local only) with `python.defaultInterpreterPath = ${workspaceFolder}/.pixi/envs/default/bin/python`. User steps: Reload Window, "Python: Select Interpreter" > pixi path, then Select Kernel > Python Environments > that entry.
- **Files:** `.vscode/settings.json` (new, untracked)

### 2026-12-01 12:06 · Question
- **Q:** "I dont see this: Choose Python (rna-rbp-benchmark)"
- **A:** The kernelspec is installed correctly, and the Python and Jupyter VS Code extensions are on the server. The Jupyter extension often hides kernelspecs that point to a Python interpreter and lists them under "Python Environments" instead. Use: Select Another Kernel... > Python Environments... > the `.pixi/envs/default/bin/python` entry, or "+ Enter interpreter path..." with `/storage/research/dbmr_luisierlab/temp/aganshof/rna-rbp-benchmark/.pixi/envs/default/bin/python`.

### 2026-12-01 12:05 · Question
- **Q:** "do i put select another kernel"
- **A:** Yes: "Select Another Kernel..." > "Jupyter Kernel..." > "Python (rna-rbp-benchmark)". Alternative: "Python Environments..." > `.pixi/envs/default/bin/python` (or "Enter interpreter path"). Reload Window if the kernel is not listed.

### 2026-12-01 12:00 · Change
- **Q:** "how do I run the notebooks"
- **A:** Registered the pixi `default` env as a Jupyter kernel "Python (rna-rbp-benchmark)" (`~/.local/share/jupyter/kernels/rna-rbp-benchmark/kernel.json`, points to `.pixi/envs/default/bin/python`). The imports in `notebooks/data_exploration.ipynb` work in it. In VS Code: open the notebook, click "Select Kernel" (top right), go to "Jupyter Kernel...", pick "Python (rna-rbp-benchmark)". The notebook metadata still names the generic `python3` kernel and switches once it is saved with the new one. VS Code is on login node `submit01`, so keep notebook work light; heavier analysis goes to a compute node or a SLURM job.
- **Files:** none in the repo (user-level kernelspec only).

### 2026-12-01 11:54 · Change
- **Q:** (pasted request) Create a centralized Hydra config `conf/paths/default.yaml` with `/storage/research/dbmr_luisierlab/projects/rna_benchmark` as root, configurable with env var `RNA_BENCHMARK_ROOT`. Use it for all data loading, exploration, preprocessing, embeddings, predictions and results. Dataset parameters stay in `conf/data/`. No hard-coded absolute paths in scripts and notebooks. Inspect the storage first; keep it portable for the public GitHub repo.
- **Storage found:** `clip_processed/{eCLIP_HepG2 (63 RBPs), eCLIP_K562 (77), iCLIP (20)}/<RBP>/rep<N>_{train,val,test}.parquet` + `gtfs/`, about 86 GB; `protein_embedding/{data (FASTA, metadata), esm2_t33_650M (embeddings.npz, 111 proteins x 1280), huggingface_cache}`, about 2.5 GB. Root is writable. No output folders existed yet.
- **A:**
  - New `conf/paths/default.yaml` (`# @package paths`): `root` = `${oc.env:RNA_BENCHMARK_ROOT,<that path>}`. Inputs: `clip_dir`, `protein_embedding_dir`, `protein_data_dir`, `hf_cache_dir`. Outputs under the root (created on first write): `preprocessed_dir`, `prediction_dir`, `results_dir`, `checkpoint_dir`. Plus `output_dir` (Hydra run dir). The `paths:` block was removed from `config.yaml`, which now loads `paths: default` first. The earlier `RRB_DATA_ROOT` / `data_root` / repo-local `data_dir` are gone.
  - `src/config.py`: `load_config(overrides)` loads the full Hydra config without `@hydra.main` (for notebooks).
  - Added placeholders `conf/model/baseline.yaml` and `conf/evaluation/default.yaml` (just `name`). Hydra cannot drop a missing default, and the full config is needed in notebooks. This closes the open question about missing group configs; `scripts/run.py --cfg job` now works.
  - `notebooks/data_exploration.ipynb`: uses `load_config()`. Dataset dir, RBP and replicate come from `cfg.data` (no more `rep1`/`AUH`/`eCLIP_HepG2` in code). All cells run. Saved outputs of cells 1-2 are stale until re-run.
  - `tests/test_config.py`: rewritten. The old tests checked `batch_size`/`hidden_dim`/`experiment/example`, which never existed. New tests cover default root, env override and CLI override. `ruff check`, `ruff format --check`, `pytest` (3 passed) all pass, run through pixi.
  - `CLAUDE.md` and `README.md` describe the storage layout and `RNA_BENCHMARK_ROOT`.
- **Decision:** Outputs (predictions, results, checkpoints) go to the shared storage root, not the repo. The repo's `data/`, `results/`, `checkpoints/` folders are now unused. The UBELIX path stays the default value in the public repo; other users set `RNA_BENCHMARK_ROOT`.
- **Files:** `conf/paths/default.yaml` (new), `conf/config.yaml`, `conf/model/baseline.yaml` (new), `conf/evaluation/default.yaml` (new), `src/config.py` (new), `tests/test_config.py`, `CLAUDE.md`, `README.md`, `notebooks/data_exploration.ipynb` (untracked)

### 2026-12-01 11:53 · Question
- **Q:** "so is this a python environment"
- **A:** Yes. Pixi makes a conda-style environment in `.pixi/envs/default/` with its own Python 3.12.16 (`.pixi/envs/default/bin/python`) and all packages from `pixi.toml`. Use it with `pixi run <cmd>` or `pixi shell`. For the notebook, pick that interpreter as the VS Code kernel, or run `pixi run kernel-install` to register it as "Python (rna-rbp-benchmark)" (not registered yet).

### 2026-12-01 11:52 · Question
- **Q:** Ran `pixi run python -c "import numpy, pandas, hydra, src"`, got only a WARN about the repodata cache on a network filesystem.
- **A:** The `default` env is now complete (220 packages); `numpy 2.5.5`, `pandas 3.1.2`, `pyarrow`, `hydra`, `sklearn`, `src` all import. The WARN is harmless: pixi saw that `~/.cache/rattler` is on NFS and used `/tmp/pixi-cache-ag26j014` for that run instead. To silence it, set `PIXI_CACHE_DIR` or `[cache.repodata]` in `~/.pixi/config.toml`. The `gpu` env is still not installed.

### 2026-12-01 11:50 · Change
- **Q:** "maybe in conf there should be another folder data/ no?"
- **A:** Yes. `config.yaml` already lists `data: default` in its defaults, but the file was missing. Added `conf/data/default.yaml`: which dataset to use (`name`, `dir: ${paths.clip_dir}/eCLIP_HepG2`, `rbp: AUH`, `replicate: 1`, `splits`). The split: `paths` says where folders are, `conf/data/` says which dataset to load. `model/` and `evaluation/` are still missing.
- **Files:** `conf/data/default.yaml` (new)

### 2026-12-01 11:47 · Change
- **Q:** "should I add the path to where all the data is stored somewhere? /storage/research/dbmr_luisierlab/projects/rna_benchmark"
- **A:** Yes, in `paths` in `conf/config.yaml` (CLAUDE.md: paths come from `cfg.paths`). Added `paths.data_root` (default is that path, can be overridden with env var `RRB_DATA_ROOT`). `clip_dir` and the new `protein_embedding_dir` are now built from it. Repo-local `paths.data_dir` (`data/`, untracked) stays for derived files.
- **Files:** `conf/config.yaml`. Checked with `pixi run` + OmegaConf: all three paths resolve correctly.

### 2026-12-01 11:49 · Question
- **Q:** "is there a pixi environment done"
- **A:** Not finished yet. `pixi.toml` + `pixi.lock` exist (envs `default` = CPU, `gpu` = PyTorch CUDA 12), both uncommitted. `.pixi/envs/default` was being installed at 11:49 by a running `pixi run` (72 packages so far; `import numpy` still failed on a missing `libcblas.so.3`). The `gpu` env is not installed. Check again once that `pixi run` exits: `pixi run python -c "import numpy, pandas, hydra, src"`.

### 2026-12-01 10:53 · Issue
- **What:** Hydra compose fails with `Could not find 'evaluation/default'`: `conf/data/`, `conf/model/`, `conf/evaluation/` are missing. Workaround in the notebook only (OmegaConf load). Not fixed in `conf/` yet, see Open questions.

### 2026-12-01 10:53 · Change
- **Q:** "in the new data_exploration.ipynb open /storage/research/dbmr_luisierlab/projects/rna_benchmark/clip_processed/eCLIP_HepG2 and explore for one protein the files inside"
- **A:** Added cells exploring AUH (63 RBPs in eCLIP_HepG2). Per replicate: `repN_{train,val,test}.parquet`, `repN_report.json`, `gtfs/repN_{split}.gtf`, plus `gtfs/AUH.gtf`. Findings:
  - Parquet: one row per gene, `seq_col` = full gene sequence in transcript orientation (uppercase DNA). List columns hold one entry per sampled position; `pos_col` is a 0-based offset into `seq_col` (`start - gene_start` on +, `gene_end - end` on −; checked with an assert). `is_crosslinked` marks positives vs matched negatives.
  - Positives:negatives are 1:1 per region; the base at the site is matched exactly (`match_center_base`). Split by gene 80/10/10 (rep1: 34,541 / 4,275 / 3,949 positives). About 29% of genes in val have no sampled positions.
  - ~95% of positives are intronic. Negative matching drops most CDS/UTR positives (e.g. CDS: 1,216 kept, 8,919 dropped).
  - Replicates agree poorly on raw sites (Jaccard 0.03).
  - 3,397 homology links cross splits (726/2,457 test genes have a homolog in train): possible leakage.
  - Split GTFs hold the same positions as the parquet files (1-based GTF `start` = parquet `end_col`). `AUH.gtf` = all sampled positions of both replicates.
- **Files:** `notebooks/data_exploration.ipynb` (untracked), `conf/config.yaml` (new `paths.clip_dir`), `environment.yml` (added `pyarrow`)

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
