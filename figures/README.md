# Figures

The four figures of the paper, the CSVs behind them, and the small inputs figure 1 is built
from. Everything here is tracked.

```bash
python scripts/make_figures.py                      # collect, then plot
python scripts/make_figures.py figures.stage=plot   # CSVs -> PNGs only
python scripts/make_figures.py figures.stage=check  # every CSV against its source table
python scripts/make_figures.py figures.only=[2]     # one figure
```

`figures.stage=plot` needs nothing but this folder and the pixi environment: no cluster, no
`RNA_BENCHMARK_ROOT`, no GPU, a few seconds. `figures.stage=collect` re-reads the saved results
under `$RNA_BENCHMARK_ROOT` and rewrites the CSVs; it recomputes nothing except the
classification metrics of the released checkpoint, which were saved as per-pair scores.

`figures.stage=check` writes nothing. It reads each CSV here and each table it came from, joins
them on their keys and compares every cell, so a changed number, a dropped row or a duplicated
one is caught. Last run 2026-12-16: **38,588 values compared, 0 mismatches**.

| file | what |
|---|---|
| `fig1_coral_validation.{png,csv}` | validation metrics of the four CORAL heads, every epoch and both phases, plus the released checkpoint's metrics |
| `fig1_coral_validation_folds.csv` | how much of each evaluation fold the released checkpoint had already seen in training |
| `fig2_linear_probing.{png,csv}` | per-RBP test AUROC of the five feature sets, with bootstrap intervals and the leakage-controlled value |
| `fig2_linear_probing_vs_onehot.png` | each frozen embedding against one-hot, one panel per encoder, one dot per RBP; drawn from `fig2_linear_probing.csv` and the contrasts CSV |
| `fig2_linear_probing_summary.csv` | mean, sd, median, range and t-interval over the 63 RBPs |
| `fig2_linear_probing_contrasts.csv` | the paired contrasts: mean difference, t-interval, t and Wilcoxon p, Holm-adjusted p, RBPs favouring each side |
| `fig3_zero_shot_length.{png,csv}` | the eight zero-shot runs: 18 metrics × 3 groups, with intervals, Wilcoxon p and the run's training provenance |
| `fig3_zero_shot_length_per_rbp.csv` | the same metrics per RBP and cell line (1,120 rows) |
| `fig4_sequence_context.{png,csv}` | absolute AUROC of every context arm |
| `fig4_sequence_context_differences.csv` | the paired differences against the 201-nt control, by cell line, subset and stratum |
| `data/coral_validation/` | the four runs' `metrics.csv`, their `arguments.txt`, the released checkpoint's per-pair scores, the fold-overlap counts and `SHA256SUMS` over all of them |

The vendored `arguments_*.txt` are the original runs' argument dumps with one change: the absolute paths of the collaborator who produced the first three runs are written as `COLLAB_A/…` instead of that person's home directory, so no account name is tracked. Every hyperparameter is untouched.

---

## Figure 1 · CORAL validation and encoder replacement

**Panel A.** CORAL's cross-attention head trained on four frozen RNA/DNA encoders, scored on
**fold 256** of `componentwise_splits_60_80` (3,744 pairs, 1,872 positive). The four runs differ
only in the RNA backbone: same seed (42), learning rate (1e-5), ten epochs, 5 % warm-up, parent
batch size 1, window 1001 / stride 500 and the same frozen ESM-2 protein-state cache
(`arguments_*.txt` are vendored so this can be checked). Each bar is the metric at the epoch
with the highest validation MCC — epoch 3 for DNABERT-2 and HydraRNA, epoch 4 for RNA-FM and
RiNALMo-mega.

| encoder | epoch | accuracy | F1 | MCC |
|---|---:|---:|---:|---:|
| RNA-FM | 4 | 0.803 | 0.820 | 0.617 |
| DNABERT-2 | 3 | 0.788 | 0.803 | 0.582 |
| RiNALMo-mega | 4 | 0.768 | 0.770 | 0.536 |
| HydraRNA | 3 | 0.754 | 0.776 | 0.518 |

**Panel B.** The released CORAL checkpoint (`coral-epoch-9`) on **fold 2161**, the only
validation fold it was ever scored on: accuracy 0.909, F1 0.913, MCC 0.822 (also AUROC 0.958,
AUPRC 0.945, macro-F1 0.908, in the CSV). It is drawn as a separate panel, and must not be read
as "the released model is better than the retrained heads".

### Checkpoint selection, and the overlap between training and validation

- **The two panels are different folds.** Fold 256 and fold 2161 are different splits of CORAL's
  data with different pairs; no number in panel A is comparable with panel B.
- **The epoch is chosen on the same split it is reported on.** `val.csv` serves both as the
  selection set and as the reported set for all four runs in panel A, so these are
  selection-optimistic, not held-out estimates. There is no test split for this task.
- **Panel A's selected epoch for RNA-FM is a spike.** Its 0.617 MCC sits far above the other
  nine epochs of the same run (mean 0.464, sd 0.035), with both neighbouring epochs below that
  mean while the training loss falls smoothly. Every epoch is in
  `fig1_coral_validation.csv`; the choice is visible there.
- **The released checkpoint was trained on pairs that fold 2161 reuses.** It was trained on
  train **and** validation of `redundant_split/fold_1596` with nothing held out. Matching on
  `(RNA_id, Protein_id)`, **1,726 of fold 2161's 2,098 validation positives (82.3 %) are pairs
  that appear as positives in that training set**; 60.2 % of its RNAs and 76.3 % of its proteins
  also appear there. None of its negatives do. The same matching gives 1,320 of 1,872 (70.5 %)
  for fold 256, whose positives the released checkpoint saw but whose head was retrained from
  scratch in panel A.
  What this overlap is: a count of reused pairs, and a reason panel B cannot be read as
  generalisation. It is **not** a measurement of memorisation — separating memorisation from
  legitimate generalisation would need a model that had not seen those pairs, which does not
  exist here.
- **An earlier figure for fold 256 is superseded.** `appendix/research_audit/` reports fold-256
  overlap twice and inconsistently: 70.5 % under C06–C08, 99.8 % (1,869/1,872, with 987/987 RNAs)
  under C13. The counts in `fig1_coral_validation_folds.csv` were recomputed for this release
  under the criterion C13 itself states — a `(RNA_id, Protein_id)` pair that appears as a
  positive in `redundant_split/fold_1596` train **+** val. That criterion reproduces C13's fold
  2161 row exactly (1,726/2,098) and gives **70.5 %** for fold 256, matching C06–C08. It cannot
  produce C13's fold-256 row, whose companion count of 987/987 RNAs (100 %) contradicts the
  52.2 % RNA overlap the pair criterion gives; C13 is a prose-only, in-session computation with
  no surviving script, so which looser criterion produced 99.8 % could not be established. Use
  70.5 %.
- **The protein tower is shared and is not clean either.** All four panel-A runs reuse the
  ESM-2 state cache taken from the released adapter, which was fitted on fold 1596; so even
  panel A's encoders are not independent of CORAL's training data.
- **`f1` is the positive-class F1**, not macro F1, in both panels. Macro F1 is in the CSV for
  the released run only (the training loop never logged it).
- **n = 1 per encoder.** One run, one fold, one seed, no replicate: the figure has no error
  bars because there is no distribution to draw. The runs are also unseeded in practice —
  importing `multimolecule` resets torch's seed.
- **Source.** The three non-HydraRNA runs are a collaborator's; HydraRNA is ours
  (`docs/HYDRARNA.md`). The vendored `metrics.csv` copies are byte-identical to the originals
  under `$RNA_BENCHMARK_ROOT` (`data/coral_validation/SHA256SUMS`).

## Figure 2 · Linear probing

One L2 logistic regression per RBP, on frozen final-layer embeddings of the **target
nucleotide**, against a **positional one-hot** baseline (804-d); 63 HepG2 RBPs, 5,190,065
201-nt windows, exactly 50/50 classes in every RBP and split. `C` is chosen on validation
AUROC; the test split is scored once, with no refit.

| feature set | mean test AUROC | 95 % t-interval |
|---|---:|---|
| RNA-FM target | 0.790 | [0.778, 0.802] |
| RiNALMo-mega target | 0.786 | [0.774, 0.799] |
| HydraRNA target | 0.783 | [0.770, 0.795] |
| **positional one-hot** | **0.755** | [0.741, 0.769] |
| DNABERT-2 target | 0.742 | [0.729, 0.755] |

Paired over the same RBPs: RNA-FM **+0.0351**, RiNALMo **+0.0314**, HydraRNA **+0.0275** above
one-hot (better in 62/62/57 of 63 RBPs, Holm p ≤ 7e-13); DNABERT-2 is **−0.0129 below** it on
average and better in only 17 of 63 RBPs.

`fig2_linear_probing_vs_onehot.png` shows the same pairing RBP by RBP: one panel per encoder,
one-hot test AUROC on x, embedding test AUROC on y. A dot above the dashed diagonal is an RBP
whose embedding probe beats one-hot.

**Caveats.** The RNA encoders read one nucleotide's vector while DNABERT-2's BPE token spans a
mean of 5.74 nt, so its deficit is confounded with tokenisation. One-hot is window-aligned
while the embeddings are site-aligned (~0.4 % of windows shifted), slightly favouring the
embeddings. Positives are GC-richer than their matched negatives in 60 of 63 RBPs, and GC was
not matched, so part of the +0.035 may be composition (`appendix/motifs/`). There is no
untrained-encoder control. Only the final layer was probed. Near-duplicate leakage *was*
measured and is negligible: removing the 2.20 % of test windows that overlap a training window
of the same RBP changes the mean AUROC by −0.0002 to −0.0013 (`auroc_clean` in the CSV).

## Figure 3 · Zero-shot CORAL on eCLIP, and window length

All eight runs scored on the same 1,170,006 matched eCLIP test sites, 98 RBPs, 140
experiments. AUROC is computed per RBP and cell line, averaged over cell lines, then over RBPs.

**Panel A.** The released CORAL at five window widths over identical sites, and the frozen
RNA-FM head at the two widths it was scored at.

| length | 101 | 201 | 401 | 801 | 1001 |
|---|---:|---:|---:|---:|---:|
| CORAL (released) | 0.4722 | 0.4819 | 0.4793 | 0.4873 | 0.4962 |
| CORAL head, frozen RNA-FM | | 0.4733 | | | 0.4777 |

**Panel B.** At 1,001 nt: frozen DNABERT-2 0.4997, released CORAL 0.4962, frozen RNA-FM 0.4777,
frozen RiNALMo-mega 0.4732.

**How to read it.** Every arm sits at or below chance, and six of the eight are significantly
below it. Window length helps monotonically (+0.0240 from 101 to 1,001 nt, p < 1e-4, better in
65 of 98 RBPs) but only *towards* chance, and macro-F1 moves the other way. The fold-256
ranking of figure 1 (RNA-FM best) **inverts** here (RNA-FM worst of the frozen three). Longer
windows also contain more crosslinks of the same experiment, so part of the length gain may be
an annotation artefact rather than context.

RNA-FM's 201-nt point comes from the context experiment's control arm rather than from a
five-length ladder, which was never run for it; its 1,001-nt arm there reproduces the P2 value
to 6e-5. The `source` column of the CSV records which pipeline each row came from.

## Figure 4 · Extended sequence context

Does the encoder benefit from seeing more than the 201 nt it is asked about? In every arm the
**readout is the same 201-nt slice**; only the extent of the encoder's input changes.

| encoder | input | difference vs 201 nt | 95 % CI | p |
|---|---|---:|---|---:|
| RNA-FM | 1,001 nt | −0.00004 | [−0.0061, +0.0061] | 0.55 |
| HydraRNA (full-gene subset) | 1,001 nt | +0.0267 | [+0.0143, +0.0391] | 1.3e-5 |
| HydraRNA (full-gene subset) | whole pre-mRNA | +0.0079 | [−0.0057, +0.0216] | 0.27 |
| HydraRNA (to 10 kb subset) | 1,001 nt | −0.0023 | [−0.0090, +0.0044] | 0.75 |
| HydraRNA (to 10 kb subset) | 4,095 nt | −0.0042 | [−0.0110, +0.0025] | 0.35 |
| HydraRNA (to 10 kb subset) | 10,239 nt | −0.0036 | [−0.0108, +0.0037] | 0.63 |

**The subsets are not the same and the rows are not comparable with one another.** RNA-FM's row
is the full benchmark (1,170,020 sites). HydraRNA's full-gene rows are the 13,398 sites (1.15 %)
whose gene is 1,001–10,240 nt; its 10 kb rows are 99,960 sites in genes longer than 10,240 nt.
Each comparison is paired within its own subset, which is what makes it interpretable; across
rows it is not.

**How to read it.** RNA-FM's is a precise null: context changes the representation
substantially — the two arms correlate only ρ = 0.68, margins shift by −0.25 on average and
13–15 % of windows change predicted class — and contributes nothing to ranking. HydraRNA's
full-gene +0.0267 at 1,001 nt is the one arm whose interval excludes zero, and the same
experiment's whole-pre-mRNA arm is null and sign-unstable (it reverses to −0.002 when 33 small
files are dropped). Widening to 4 kb or 10 kb does not help. A real exon-specific effect hides
inside the 10 kb experiment: in CDS, 1,001 nt gains +0.0425 [+0.0219, +0.0630] and that gain is
destroyed at 10 kb (`fig4_sequence_context_differences.csv`, strata rows).

Both arms confound receptive field with the readout's **position** in the input (the slice sits
at 401–601 in the context arm and at 1–201 in the window arm) and no positional control exists.
And the question is being asked inside a head that does not rank: every absolute value here is
at or below chance.
