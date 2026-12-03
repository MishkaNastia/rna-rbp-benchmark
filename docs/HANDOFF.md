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

- Notebooks are now untracked (2026-12-02), but `README.md` (lines 75, 136) and `docs/DATA.md` (line 68) still name `notebooks/sequence_pipeline.ipynb`, `sequence_analysis.ipynb` and `train_file_exploration.ipynb`, which a fresh clone will not have. Leave as is, reword them as local notebooks, or force-add selected notebooks (`git add -f`)?
- Step 8 asked for "all 21 agreed columns"; steps 4-7 define 19 (`src/data/schema.py`: 13 after exploding + `label` + `cell_line`, `replicate`, `split` + `site_id`, `seq_id`). Which 2 columns are missing, if any?
- SLURM environment: the conda env `rna-rbp-benchmark` does not exist (only `base`); everything was tested with the pixi env. `scripts/slurm/prepare_sequences.sbatch` activates pixi (`pixi shell-hook`, with `set +u`). `template.sbatch`, `smoke_test.sbatch` and CLAUDE.md still say conda: switch them to pixi, or create the conda env?
- Windows keep the DNA letters of `seq_col` (`T`). Convert to RNA (`U`) at some step (e.g. for RNA language models)?
- Shifted windows (site within W nt of a gene end, `clip_index != W`) are 5.6x more frequent in negatives: L=101 training set 5,613 positives vs 31,289 negatives (0.06% vs 0.33% of 9,370,125 each). Keep them, drop them, or hide `clip_index` from models?
- Identical windows with opposite labels (L=101 training set, `notebooks/sequence_analysis.ipynb`): 22 sequences within a source file (44 sites), 46 within an RBP and cell line (93), 337 within an RBP (680); over the whole table 77,639 (166,709 sites), mostly across RBPs, where the labels belong to different RBPs. Repeats within a file are mostly overlapping genes: 82,361 rows are genomic sites shared by 2+ genes (0 with conflicting labels). Across the two replicates of an RBP and cell line 95,072 sequences repeat (195,032 sites), which matters if replicates are pooled or used as train and test. Reported, not removed: keep, deduplicate, or drop for training/evaluation?
- Exact duplicate observations (same identity fields, same site_id): none in any of the 279 training files. Step 7 keeps and reports them; the uniqueness checks of steps 8-10 are strict (as requested), so a file with one would stop the run before anything is written. If such files appear: deduplicate them, or allow reported duplicates in the checks?
- `scripts/slurm/smoke_test.sbatch` runs `+experiment=example`, but `conf/experiment/` does not exist, so that step fails. Add `conf/experiment/example.yaml` or drop the step?
- Data pipeline scope still open: iCLIP (not included: `clip_processed/iCLIP` has 20 training files, 20 RBPs, 5.1 GB, skipped because `data.protocol=eCLIP`), replicates separate (current) or pooled, homology-aware splits (rbpkit split by gene; homologs cross splits). K562 HNRNPU has no rep2 at the source. See `docs/DATA.md`.
- Tests depend on the defaults in `conf/data/default.yaml`: setting `split: test`, `length: 201`, `replicates: [1]` there makes 31 tests fail and 7 error (`test_config.py`, `test_prepare_sequences.py`, `test_validation.py`). Make the tests pin their own `data.*` overrides, so the defaults can change without breaking them?
- `src/data/profiling.py` `memory_gb` divides the `/proc` value in kB (KiB) by 10^6, so logged peaks are 2.3% low (L=101 maximum: 12.8 logged = 13.1 GB). Fix it before the other lengths? The L=101 `summary.csv` `peak_gb` would stay in the old unit.
- SLURM sizing for the other lengths: job 24227220 used 1 of its 4 CPUs (CPU time 1 h 20 min in 1 h 25 min) and peaked at 13.1 GB of 32 GiB. Lower to `--cpus-per-task=1` (and `--mem=24G`)?
- GC content differs between the classes (L=101): positives 46.4% GC, negatives 42.5% (G 24.9% vs 21.5%), so composition alone carries signal. Add a GC or k-mer baseline to the evaluation, or match negatives on GC?
- `check_sequence_set` cannot detect a change to site-level columns (gene_id, coordinates, region) made after the file was written: metadata preservation rests on the in-run step checks (56/56 in every file) and, for L=101, on the independent reconciliation with the sources. Add a post-hoc check against the sources (re-hash every site_id, compare the site lists)?
- Five checks raise an exception on malformed input instead of returning a failed check (found while closing the test gaps; src not changed): `check_windows` "seq and clip_index aligned with pos_col" (the per-site `zip(..., strict=True)` raises first, so this check can never be False; it is the one mutant no test can catch); `check_input_rows` with a missing `seq_col` (TypeError); `check_window_sites` "seq[clip_index] = seq_col[pos_col]" with `clip_index >= length` (IndexError); `check_sequences_file` on a file with `large_string` columns, e.g. written by pandas (ArrowNotImplementedError); `check_sequence_set` with a summary path outside the `<dataset>/<RBP>/rep<N>_<split>.parquet` layout (ValueError). Each stops the run loudly and none passes silently; the pipeline never produces these inputs. Make them return a failed check instead?
- `CGI99` (iCLIP) is mapped to NUDT21 (CFIm25, O43809) in the protein metadata via the iCLIP manifest alias. CGI-99 is usually an alias of RTRAF (C14orf166). Check which protein the CLIPZ sample is.
- `prepare_sequences` with `preprocessing.overwrite=true` and no `log_file` (notebook call) moves the five new files into place but leaves an older `prepare_sequences.log` from a previous CLI run, which then describes a different run. Delete the old log on overwrite?
- Outputs now go to the storage root (`paths.*_dir`). Remove the unused repo folders `data/`, `results/`, `checkpoints/` (and their `.gitkeep`/`.gitignore` lines)?

## Log

### 2026-12-03 12:51 · Change · Vincent du Fresne (branch `vhohenesche/prott5-embedding`)
- **Q:** "oui mets les embeddings dans projects" — publish the ProtT5 embeddings to the shared lab folder.
- **A:** The 111 embeddings (230 MB) are now in `projects/rna_benchmark/protein_embedding_prott5/prot_t5_xl_uniref50/`: `embeddings/<p_id>_protein_features.npz`, `rbp_sequences.tsv`, `embedding_metadata.csv`, `run.json`. **This is the first write by this branch into the shared `projects/` tree**, on Vincent's explicit request; everything else so far stayed in `temp/vhohenesche`. Files are `-rw-r--r--` group `dbmr`, so Isaac and Anastasia can read them.
- **Changes:** `docs/DATA.md` (changed): the protein-embedding bullet named `protein_embedding/esm2_t33_650M/`, a folder that no longer exists (it is `protein_embedding_esm2raw/`); fixed, and a bullet added for the ProtT5 set with its layout, shape, size, the TARDBP/U2AF2 duplicate pairs and the two commands. `conf/paths/default.yaml` (changed, 1 comment): `protein_prott5_dir` now documents the `<model>/embeddings/<p_id>_protein_features.npz` layout.
- **Choices:** the extra `prot_t5_xl_uniref50/` level, instead of putting the files straight under `protein_embedding_prott5/`. Why: it matches Isaac's `protein_embedding_esm2raw/esm2_t33_650M/` and the layout already documented for `protein_embedding_dir` (`<model>/...`), and leaves room for a second ProtT5 variant or the model cache. Consumers therefore read `${paths.protein_prott5_dir}/prot_t5_xl_uniref50`. `conf/embedding/prott5.yaml` `output_dir` was **left** pointing at `temp/vhohenesche/results/prott5_music`: a re-run should not overwrite the shared copy by accident; publishing stays an explicit copy (`PROTT5_OUTPUT_DIR` overrides it). Copied with `cp -rp` (timestamps kept) rather than moved, so the working copy in `temp` stays as a backup.
- **Ran:** `md5sum` of all 114 files in source and destination: identical, 111 `.npz` + 3 tables, 228.3 MB of payload. `python scripts/run.py +embedding=prott5 --cfg job --resolve`: every path resolves. `scripts/peek_prott5.py --dir <the shared copy>`: reads all 111 proteins from the new location.
- **Not done:** the 11 GB ProtT5 checkpoint is **not** copied to `projects/` — Vincent only asked for the embeddings; it is still in `temp/vhohenesche/models/prot_t5_xl_uniref50/`, and `run.json` plus `config.json` identify it well enough to re-download. No `prott5_model_dir` added to `conf/paths/default.yaml` for the same reason.

### 2026-12-03 12:41 · Issue · Vincent du Fresne (branch `vhohenesche/prott5-embedding`)
- **Q:** "ok push la branche. mais le handoff est encore avec le M en jaune pour modified dans mon git tree"
- **A:** The `M` was a stale VS Code Source Control panel: `docs/HANDOFF.md` on disk is byte-identical to the committed version (same md5 `b50fdeb…`, `git diff HEAD` empty), since the commits were made from an external terminal. Refreshing the panel clears it. The push itself **failed**: `origin` was the HTTPS URL, which asks for a username/token, and there is no GitHub key on UBELIX — `~/.ssh` held only `id_ed25519_ubelix_internal` (intra-cluster), which GitHub rejects (`Permission denied (publickey)`); `gh` is not installed and no credential helper is configured. Vincent chose a new SSH key in the standard location.
- **Changes:** `~/.ssh/id_ed25519_github` + `.pub` (new, ed25519, no passphrase so batch jobs and scripts can push, comment `ubelix-rna-rbp-benchmark` with no personal detail in it); `~/.ssh/config` (new, mode 600): `github.com` → that key with `IdentitiesOnly yes`, so the intra-cluster key is never offered to GitHub. `origin` switched from `https://github.com/MishkaNastia/rna-rbp-benchmark.git` to `git@github.com:...` (repo-local config, not a tracked file).
- **Choices:** these two files are **outside `temp/vhohenesche`**, which the standing rule forbids; written only because Vincent explicitly picked that option over a key confined to `temp/vhohenesche/.ssh_github/` with `GIT_SSH_COMMAND`. Reason given for the standard location: it works for every repo and tool on the cluster, not just this one. Options not taken: a Personal Access Token (would have to be retyped at each push, or stored in clear text on lab storage), and pushing from the laptop (needs the branch transferred off the cluster first).
- **Ran:** Vincent added the public key at <https://github.com/settings/keys>, `ssh -T git@github.com` then answered `Hi Vincentdfvh!`, and `git push -u origin vhohenesche/prott5-embedding` created the remote branch at `435197a`. `origin` now has three branches: `main` (9b1d2d8), `misaac/reproducible-inputs` (c2661e4) and this one.
- **Not done:** no pull request opened — `main` is aganshof's branch and merging is a team decision. Create it at <https://github.com/MishkaNastia/rna-rbp-benchmark/pull/new/vhohenesche/prott5-embedding> when the team agrees.

### 2026-12-03 12:22 · Decision · Vincent du Fresne (branch `vhohenesche/prott5-embedding`)
- **Q:** "supprime pas encore le modèle car je crois que je devrais le mettre dans projects/ comme misaac a fait" and "tu peux commit les changements, mais stp fait pas un énorme commit, essaye de séparer pour qu'on s'y retrouve mieux".
- **A:** The 11 GB ProtT5 checkpoint in `temp/vhohenesche/models/prot_t5_xl_uniref50/` is kept (candidate for `projects/rna_benchmark/`, as Isaac did with the ESM-2 HF cache). The ProtT5 work is committed as 5 commits, one concern each, plus this log entry:
  - `a5d84d2` paths: `conf/paths/default.yaml`
  - `53ab3b6` env: `pixi.toml`, `pixi.lock`
  - `f6bf4d4` stage: `conf/embedding/prott5.yaml`, `src/embedding/`, `tests/test_embedding.py`
  - `27610df` job: `scripts/slurm/embed_prott5.sbatch`
  - `e8f7c3b` tooling: `scripts/peek_prott5.py`
- **Choices:** one commit per concern instead of the single milestone commit CLAUDE.md asks for ("one commit per milestone"), because the user asked for a reviewable split; the order (paths → env → stage → job → tooling) makes each commit build on the previous one. `Co-Authored-By: Claude Opus 5` kept in every message, as in aganshof's commits; the author of all five is Vincent du Fresne.
- **Ran:** `ruff check .`, `ruff format --check .` (48 files), `pytest` 251 passed before the first commit.
- **Not done:** **not pushed** — `git push -u origin vhohenesche/prott5-embedding` is still to do, and needs the user's go-ahead. The embeddings are still only in `temp/vhohenesche/results/prott5_music/`, not in `paths.protein_prott5_dir`. The model is not moved to `projects/` yet.

### 2026-12-03 11:50 · Change · Vincent du Fresne (branch `vhohenesche/prott5-embedding`)
- **Q:** "mets le script dans mes scripts ouais" — move the terminal-inspection script for the ProtT5 embeddings into the repo.
- **A:** Added `scripts/peek_prott5.py`: a summary table (`p_id`, residues, dimensions, mean, std, min, max, plus a sparkline of the per-residue norms) and an ASCII heatmap of one protein's whole matrix. Flags: `--all`, `--map RBP`, `--dir PATH`.
- **Changes:** `scripts/peek_prott5.py` (new): reads the `.npz` files of the `embedding` stage and prints them as text, because `head`/`cat` cannot show a binary `(L_P, 1024)` float32 array. The path comes from `src.config.load_config(["+embedding=prott5"])` (`cfg.embedding.output_dir`), so nothing is hard-coded; the draft version used an absolute path and was fixed. Pure helpers (`scale`, `sparkline`, `downsample`) are separate from the printing, so the display logic stays testable.
- **Choices:** plain `argparse` flags instead of `@hydra.main`, unlike the other entry points. Why: this is an interactive inspection tool, and Hydra takes over `--help` and would need `+embedding=prott5` on every call; it still reads its paths from the Hydra config, as CLAUDE.md asks of scripts and notebooks. Option not taken: a `conf/peek/` group with `+peek.map=FUS` overrides. Heatmap defaults 64x24 characters (fits a terminal) with the colour scale clipped to the 2nd-98th percentile, since a few extreme values otherwise flatten the whole picture; residue blocks are averaged, so the labels are the first residue of each block.
- **Ran:** `ruff check .` and `ruff format --check .` clean (48 files; `ruff format` reformatted the new file once), `pytest` 251 passed. The script itself on the real output: the table lists all 111 proteins, `--map FUS` prints `HUMAN_FUS: 526 residues x 1024 dimensions`.
- **Not done:** no unit tests for the new helpers — `scripts/` is not an importable package, so testing them would mean moving `scale`/`sparkline`/`downsample` into `src/embedding/`; left out because they only format output. Still nothing committed on this branch.

### 2026-12-03 11:40 · Question · Vincent du Fresne (branch `vhohenesche/prott5-embedding`)
- **Q:** "comment visualiser ou voir rapidement les embeddings ? la fonction head affiche un truc incompréhensible" then "tu peux pas genre générer un tableau mais qui n'est pas une image, genre une suite de caractères dans un terminal ?"
- **A:** `head` shows the raw bytes of the zip container, so it is unreadable: an `.npz` must be opened with `numpy.load`, and each file here holds one `(n_residues, 1024)` float32 array under the key `p_id`. Gave one-liners (`python -c` with `np.load(...)` for shape, dtype, slices and norms) and then built a text-only view: a per-protein summary table with a block-character sparkline, and an ASCII heatmap of the matrix using the shades `·:-=+*#%@`. Moved into the repo in the entry above.
- **Not done:** no PNG or notebook figure — the request was explicitly for terminal text.

### 2026-12-03 11:25 · Question · Vincent du Fresne (branch `vhohenesche/prott5-embedding`)
- **Q:** "je peux voir mes jobs avec `squeue --me`, mais je veux voir plus de détails, le gpu, le temps estimé etc. je fais comment"
- **A:** `squeue --me -o "%.10i %.14j %.8T %.10M %.10l %.6D %.20R %b"` (`%b` = the GPU asked for, `%l` = time limit, `%M` = elapsed, `%R` = node or pending reason), `squeue --me --start` for the estimated start time, `scontrol show job <id>` for everything about one job, and `sacct -j <id> --format=JobID,JobName,State,Elapsed,MaxRSS,AllocTRES%40` after it finishes. Offered a shell alias for the long form; not set up, since that would change a file outside `temp/vhohenesche`.

### 2026-12-03 00:38 · Job · Vincent du Fresne (branch `vhohenesche/prott5-embedding`)
- **Q:** "vasy lance les embeddings. utilise le gpu que tu disais."
- **A:** Job **24351654** (`sbatch scripts/slurm/embed_prott5.sbatch`, submitted with `PIXI=/storage/research/dbmr_luisierlab/temp/vhohenesche/.pixi_home/bin/pixi`): COMPLETED on gnode33, rtx4090, **4 min 11 s**, MaxRSS 1.1 GB of the 48 GB asked. The 111 per-residue ProtT5 embeddings are in `temp/vhohenesche/results/prott5_music/` (239 MB): `embeddings/<p_id>_protein_features.npz`, `rbp_sequences.tsv`, `embedding_metadata.csv`, `run.json`.
- **Ran:** checked all 111 files: every array is `(sequence_length, 1024)` float32 with no NaN or inf, matching the metadata length. `TARDBP`/`TDP43` and `U2AF2`/`U2AF65` are bit-identical, as expected: 111 CLIP labels, 109 distinct UniProt accessions, those two proteins appearing under two names. Harmless `UNEXPECTED lm_head.weight` notice when `T5EncoderModel` drops the decoder head.
- **Choices:** sizing for the next run — 48 GB and 30 min were far too generous. `--mem=8G --time=00:15:00` would be enough (loading the 11.3 GB checkpoint dominates; a protein takes ~40 ms). Left as is for now so a cold GPFS read cannot fail the job.
- **Not done:** the results are not copied to `paths.protein_prott5_dir` (`projects/rna_benchmark/protein_embedding_prott5/`), and nothing is committed yet.

### 2026-12-02 15:54 · Change · Vincent du Fresne (branch `vhohenesche/prott5-embedding`)
- **Q:** "oui commence l'intégration du ProtT5" — add the ProtT5 protein embeddings MuSIC needs. Work done by Vincent du Fresne on branch `vhohenesche/prott5-embedding` (clone of this repo in `temp/vhohenesche`, merged with `origin/main` 9b1d2d8).
- **A:** New `embedding` stage producing per-residue ProtT5-XL-UniRef50 embeddings of the 111 RBPs in the format MuSIC reads: one `(L_P, 1024)` float32 `.npz` per protein, plus the `p_id`/`protein` TSV. Not run yet (no pixi on this account, see **Not done**).
- **Changes:**
  - `conf/embedding/prott5.yaml` (new): the stage's settings (inputs from `paths.protein_data_dir`, model dir, output dir, device, `dim: 1024`, `species_prefix: HUMAN`, `resume`). Why: first `conf/embedding/` group, as CLAUDE.md foresees.
  - `src/embedding/__init__.py`, `src/embedding/prott5.py` (new): `read_fasta`, `load_protein_list`, `write_music_table` and the Hydra-free `embed_proteins(cfg)`, plus a `python -m src.embedding.prott5` entry point. Why: mirrors `src/data/prepare_sequences.py`. `torch`/`transformers` are imported inside `embed_proteins`, so the module imports (and tests) without them.
  - `scripts/slurm/embed_prott5.sbatch` (new): GPU job `rrb-embed-prott5`, `gratis`, `gpu`, `rtx4090:1`, 48G, 30 min, activating the `gpu` pixi environment. Why: copied from `prepare_sequences.sbatch`, which already uses pixi rather than the missing conda env.
  - `tests/test_embedding.py` (new): 8 CPU tests of the pure functions (wrapped FASTA lines, duplicate label, empty file, metadata order, protein-set mismatch, length mismatch, TSV prefix, rare amino acids).
  - `conf/paths/default.yaml` (changed): `protein_embedding_dir` now points at `protein_embedding_esm2raw`; added `coral_dir` and the output `protein_prott5_dir`. Why: Isaac renamed `protein_embedding` to `protein_embedding_esm2raw` on 2026-12-01 and added `CORAL/`, so the old path no longer exists.
  - `pixi.toml` (changed): `transformers`, `sentencepiece` and `protobuf` added to `feature.gpu.dependencies`. Why: ProtT5 needs them. **`pixi.lock` is now stale, so `--frozen` will fail until someone runs `pixi install -e gpu`.**
- **Choices:**
  - Per-residue, not mean-pooled. Why: the paper (He et al., Nat Commun 17, 5764, 2026) and MuSIC's `RBP_embedding.py` both use an `(L_P, 1024)` matrix, read by cross-attention against the RNA. UniProt publishes ready-made ProtT5 vectors for the human proteome, but mean-pooled (and from the half-precision encoder), so they were downloaded, checked against the 111 accessions, then dropped.
  - float32 `Rostlab/prot_t5_xl_uniref50` (11.3 GB, SHA-256 verified), kept in `temp/vhohenesche/models/`. Why: MuSIC loads the full-precision encoder; the model is re-downloadable, so it is not a result and does not belong under `paths.root`.
  - `embedding.output_dir` defaults to `temp/vhohenesche/results/prott5_music`, not `paths.protein_prott5_dir`. Why: the lab rule is that only final results go to `projects/`. Set `PROTT5_OUTPUT_DIR` or override the key to write the shared copy.
  - `+embedding=prott5` on the command line instead of a line in `conf/config.yaml` defaults. Why: no other stage needs the group yet, and it keeps this branch off a file everyone edits. Add the default line when MuSIC is wired in.
  - The protein list is taken as is and the run stops if FASTA and metadata disagree. Why: the embeddings must cover exactly the 111 RBPs of the ESM-2 and CORAL runs, so a silently shorter run would be worse than a failure.
- **Ran:** `ruff check .` and `ruff format --check .`: clean. `pytest`: 251 passed. `python -m src.embedding.prott5 +embedding=prott5 --cfg job --resolve`: the group resolves to the expected paths. `load_protein_list` on the real files: 111 proteins, longest 1009 residues, no mismatch. In the `gpu` environment: torch 2.14.1 (CUDA 12.9), transformers 5.24.1, sentencepiece 0.2.1 import, and the ProtT5 tokenizer loads and returns 9 tokens for an 8-residue protein, confirming that dropping the trailing `</s>` leaves one row per residue.
- **Dropped:** MuSIC's `tokenizer.batch_encode_plus(...)` call, removed in transformers 5 (`AttributeError`). Replaced with `tokenizer(...)`, its documented replacement, which gives the same ids on 4.x and 5.x; pinning `transformers<5` was the option not taken, to stay on the version the rest of the env resolves to.
- **Not done:** the job itself is not submitted, so no `.npz` exists yet. `pixi` was missing on this account and was installed with `PIXI_HOME=/storage/research/dbmr_luisierlab/temp/vhohenesche/.pixi_home` (its installer also appended that `bin` to `~/.bashrc`); `pixi install -e gpu` then refreshed `pixi.lock` (+514 lines) for the three new dependencies.
- **Issue:** the `gpu` install failed three times on `transformers` with `Not a directory (os error 20)`. The extracted package in `~/.cache/rattler/cache/pkgs/transformers-5.24.1-pyh5ded981_0` was corrupt on GPFS (`ls -ld` reported directories that could not be opened or deleted). `rm -rf` could not remove it; renaming it to `.corrupt-transformers-1796250619` in the same folder worked, and the re-download then installed cleanly. That unreadable folder (67 MB) is still in the home cache and may need UBELIX support to clear.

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
