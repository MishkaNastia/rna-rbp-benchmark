# Known issues

Problems found while auditing the code for release. **None of them is fixed here**: a fix would
change results, and the published numbers were produced by the code as it is. Each entry says
where the problem is, when it bites, and whether any reported result is affected.

Methodological points that are properties of the data rather than bugs are in
[REPRODUCIBILITY.md](REPRODUCIBILITY.md).

## Affecting a reported number

**Memory figures are about 2.4 % low.** `src/data/profiling.py:55` divides the KiB from
`/proc/self/status` by `1e6`, treating a KiB as 1000 bytes. `peak_gb` in `summary.csv` and in
the log lines is therefore 2.4 % below the true value. Nothing scientific depends on it.

**`rms_signal` reports 0.0 where it should be NaN.** `baseline_combine.py:814` uses
`max(0.0, float(np.nanmean(centred)))`, and Python's `max` returns its first argument when the
second is NaN. A run and metric with no finite per-RBP value gets `rms_signal` 0.0 while its
interval is NaN.

**Two bootstrap intervals ignore `baseline.confidence`.** `similarity_combine.py:114` and
`:209` are fixed at the 2.5th and 97.5th percentiles, while the t-intervals in the same tables
follow `baseline.confidence`. The reported runs used 0.95, so the two agree there; with any
other confidence they would not.

**Reports hard-code "95 %".** `baseline_combine.py:1687` and `appendix/report.py:1050`
("within 201 nt") write literals where the value comes from the config. True for the reported
runs, wrong if the config changes.

**The heterogeneity analysis never produced its last stage's results.** `logs/09_master.log`
under `<root>/results/heterogeneity/` is empty and neither `T12_partial_correlations.csv` nor
`MASTER_TABLE_hypotheses.csv` exists, although the original `README.md` named the master table
and a `REPORT.md` as the things to read first. The ranking of hypotheses and the
confounder-adjusted partial correlations therefore do not exist as saved results, and no
`REPORT.md` was ever written. `python scripts/heterogeneity.py heterogeneity.stage=hypotheses` would produce the two
tables; it has not been run (`docs/HETEROGENEITY.md`).

**`T8_confounding_survival.csv` picks the two levels it compares from the data it tests.**
`src/heterogeneity/confounding.py` takes the best and the worst level of a variable inside each
level of its confounder by `idxmax`/`idxmin` of the same per-RBP means it then tests, so the
contrast is positive by construction and the permutation p-value is anti-conservative. The
table still carries BH q-values computed from those p-values.
`T8b_confounder_survival_prespecified.csv` repeats every contrast with the levels fixed in
advance and supersedes it; `T8` is kept because it is what the run produced.

**The two categorical rows of the heterogeneity master table record a constant sample size.**
`src/heterogeneity/hypotheses.py` writes `n_experiments` 140 for the RBD-family and
similarity-cluster hypotheses (`heterogeneity.hypotheses.categorical_n_experiments`), while
every continuous row counts it from the RBP-level table. Whether 140 is the number of
experiments behind those two tests was not established. The master table does not currently
exist (see above), so nothing reported depends on it.

## Crashes on inputs that did not occur

**`combine_pairs` crashes when an experiment has no within-cell pairs** (reproduced). The early
return of `analyse_pairs_experiment` (`pairs.py:577-588`) writes a summary without
`two_site_pairs` and `shared_mismatches`; `pandas` then fills NaN, and `pairs_combine.py:1217`
calls `.items()` on it. If every experiment of an RBP is empty, `stage8.parquet` is written
with no columns and loading raises `KeyError: 'replicate'`.

**An experiment with no sites in the population crashes P2.** `baseline.py:431-483` takes the
cell lines from every site of an RBP rather than from the population, so a cell line whose
sites are all invalid in one run yields an `Experiment` with zero sites, and
`metrics.weighted_auroc` raises a bare `IndexError`.

**`write_report` raises `IndexError`** (`features_combine.py:516`) when none of the
`baseline.figures` runs is present in the strata table.

**`class_changes` fails on all-NaN deltas** (`figures.py:598`): `nanmax(...) * 1.05 or 1`
guards an exact zero but not NaN, and `set_xlim(NaN)` then fails.

**A uniform motif gives NaN everywhere** (`site_features.py:173-180`): a PWM whose columns are
all equal makes `high == low`, so the track is 0/0, and `motif_max`, the hit count and the
distance all become NaN for that RBP.

**`check_sequence_set` raises instead of failing a check**: with `check_sources=True` a missing
source file raises `FileNotFoundError` from `file_fingerprints`
(`src/data/validation.py:201-208`), where `src/verify/rebuild.py` reports the same case as a
failed check.

**One slow UniProt response aborts the whole protein step.** `src/proteins/registry.py:152-168`
retries only `HTTPError` and `URLError`; a read timeout (`TimeoutError`) or invalid JSON
escapes `search_uniprot`, and `resolve_proteins` catches only `RuntimeError`, so one bad
response stops the step instead of marking that RBP unresolved. Inherited unchanged from the
script this was ported from.

## Resume and provenance

**A crash mid-write can leave results under an old marker.** `features.py:533-556` rewrites an
RBP's files in place and writes `settings.json` last, without removing the old one first. A run
that dies in between leaves new files stamped with the old settings, and a later run skips that
RBP. `baseline_rbp` and `pairs_rbp` avoid this with a staging folder and `os.replace`.

**Two code hashes are taken too late.** `features.py:350` and `pairs.py:225` hash their own file
when called, not at import. With `step=all`, an edit made on disk while the loop runs stamps
later RBPs with the new hash although they ran the old code. `appendix/failure_analysis/__init__.py`
fixes exactly this for P2 by hashing at import.

**Stale outputs are not noticed.** The `rbps` step of `site_features` skips any existing parquet
whatever the settings (`site_features.py:857`), and `features.provider_inputs` fingerprints only
size and mtime, so changing `motif_threshold`, `kmer` or the composition settings without
`overwrite=true` keeps the old files and nothing downstream notices.

**Staging folders survive a crash.** `unify_rbp`, `unify.combine` and `baseline_rbp` leave
`.<name>.staging-<pid>` behind when they fail, unlike `pairs_rbp`. After a `SIGKILL` or a
time-out, `src/verify/rebuild.py:346-352` then keeps telling the reader that "a prepare run is
still writing this set" when the run should be repeated instead.

**Re-running the embedding step with `--resume` on a finished run overwrites its manifest**
(`src/probing/embed.py:151-164`). `progress.json` is never removed, so the "already finished"
guard does not fire; the run encodes zero rows and the manifest is rewritten with zeroed
statistics, losing the original difference, speed and alignment figures. For RNA-FM and
RiNALMo the next line then raises `KeyError`, after the manifest has already been overwritten.
The re-run commands in [PROBING.md](PROBING.md) use `--resume`.

**The HydraRNA bfloat16 fallback casts back to float16** (`src/probing/embed_hydra_rna.py:77`):
a window re-encoded because of an overflow is checked in bfloat16 and then cast back, so a value
above 65504 becomes infinite again. The finiteness check downstream stops the run, so nothing is
silently wrong, and no finished run hit it.

**`RNAStateWriter` writes its manifest even after an exception**
(`src/coral_pipeline/hydra_rna.py`), against its own docstring, so a crashed run leaves a store
that looks complete. The context experiments guard against it by requiring the manifest's
`encoding` summary; the writer is unchanged.

- Two different GENCODE v44 files are in play. rbpkit labelled every site's region from
  `gencode.v44.chr_patch_hapl_scaff.annotation.gtf` (via the region BEDs built from it), while
  `conf/paths/default.yaml`'s `gencode_gtf`, which the failure analysis reads for its transcript
  models, is the primary-assembly `gencode.v44.annotation.gtf.gz`. The two annotate patch and
  scaffold contigs differently. Whether any site is affected was not established; nothing was
  changed. See `docs/DATA.md`.

## Smaller

- `report.weighted_auroc` returns a 0-d array when `bootstrap.resamples == 1`, against its
  docstring (`appendix/report.py:179`). Nothing downstream breaks.
- `summarise` raises "No objects to concatenate" when no probe has predictions
  (`appendix/report.py:776`), although the module says missing probes are tolerated.
- A leakage table row is malformed when `split_overlaps.csv` has no row for an RBP
  (`appendix/report.py:1069-1084`).
- `src/probing/sites.py` has no `OSError` guard around `git`, unlike `selection.py`, so on a node
  without git the site table is built and then fails at the last step.
- `exonic_share` (`pairs_combine.py:490`) is computed as one minus the intron share, so a missing
  region would count as exonic. Whether `region` can be missing was not established.
- `comparison_table`'s docstring (`baseline_combine.py:444`) says only thresholded metrics go
  untested in a collapsed run, but the code also gates `predicted_positive`, which
  `interval_table` does test. One of the two is unintended; which was not established.
- `rbp_index` is not range-checked in `site_features.py:854`, so `-1` silently processes the last
  RBP, and `step=all` with an index runs the prepare step plus one RBP where every other stage
  refuses the combination.
- The BLAST chunk fingerprint (`similarity.py:780`) drops every argument equal to the thread
  count, not only `-num_threads`, so a change to another argument with the same value would go
  unnoticed on resume.
- `training.write_training` decides to skip from the CSV checksums alone, so adding an arm that
  shares an existing training set leaves `manifest.json`'s `sets.<name>.arms` stale. Nothing
  reads that field.
- `similarity_sites.similarity_sites` picks `names[rbp_index]` before checking the range
  (`similarity_sites.py:572-574`), so its own `IndexError` message is unreachable and `-1`
  silently processes the last RBP, as in `site_features.py:854`.
- The crosslink read-count quantiles of the heterogeneity analysis are capped at the open bin of
  the histogram: `src/heterogeneity/metadata.py` reads a label like `"10+"` as 10, so
  `score_q90` is 10 for any experiment whose 90th percentile falls in that bin. The docstring
  says so; `score_frac_gt1`, which the hypotheses use, is unaffected.
