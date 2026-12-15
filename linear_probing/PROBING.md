# Linear probing, steps 2-5 and the extension to all 63 HepG2 RBPs

Do frozen encoder embeddings hold, in a linearly readable form, whether a nucleotide is an
eCLIP crosslink site? Four encoders (DNABERT-2, RNA-FM, RiNALMo-mega, HydraRNA) against two
sequence baselines, one L2 logistic regression per RBP and feature set. Step 1 (RBP selection,
site table) is in `README.md` and `selection.yaml`; this file covers what comes after.
`<root>` = `/storage/research/dbmr_luisierlab/projects/rna_benchmark`, `<scratch>` =
`/storage/scratch/dbmr_luisierlab/$USER` (deleted after 30 days).

## Steps and files

| step | code | settings | output |
|---|---|---|---|
| 2-3 embeddings | `embed.py`, `embed_hydra_rna.py`, `tokens.py`, `scripts/embed.py` | `embed.yaml` | `<scratch>/linear_probing/embeddings/<model>/{target,mean}.npy`, `manifest.json` |
| 4 probes | `baselines.py`, `leakage.py`, `probe.py`, `scripts/probe.py` | `probe.yaml` | `<root>/linear_probing/results/<RBP>/<feature set>/` |
| 5 evaluation | `report.py`, `scripts/report.py` | `probe.yaml` | `<root>/linear_probing/summary/` |
| extension | `extension.py`, `scripts/build_extension_sites.py` (+ `--group`, `--extension`, `--all63` flags above) | `extension.yaml` | `<root>/linear_probing/extension/`, `<scratch>/linear_probing/extension/`, `<root>/linear_probing/summary_all63/` |

Jobs are in `slurm/`; each file's header gives its usage.

## Protocol (the same for every RBP)

- **Samples:** the site table's 201-nt windows (positives: crosslink sites; negatives: same gene,
  region and centre letter, at least 512 nt from any crosslink; split by gene 80/10/10).
- **Features:** final-layer vector at the site's token (`target`; for DNABERT-2 the BPE token
  holding the site, 1-32 nt) and the mean over the window's nucleotide tokens (`mean`).
  Baselines: positional one-hot (804) and 4-mer frequencies (256).
- **Probe:** z-score on train; `LogisticRegression(penalty="l2", solver="lbfgs")`; C from
  `10^-5 … 10^2` by validation AUROC (ties: smaller C), a best C at an edge extended one decade
  at a time down to `10^-8` / up to `10^5`; a selected fit that did not converge is refitted with
  10,000 iterations, and test is scored only for a converged fit; test is scored once, no refit
  on train + val.
- **Evaluation:** per-RBP test AUROC with a 95 % CI from 1,000 resamples of whole test genes
  (seed `[42, CRC-32(RBP)]`, shared by the RBP's feature sets); mean over RBPs with a t-interval;
  paired contrasts over RBPs (mean − target; each embedding − one-hot; each embedding − 4-mer;
  exploratory: encoder vs encoder) with t-tests, Holm within each family and Wilcoxon checks.
- **Leakage sensitivity:** test AUROC again without the test windows within 201 nt of a train
  window of the same RBP and strand (overlapping genes put the same sequence in both splits).

## The extension

The 48 HepG2 RBPs not drawn in step 1 are built and run exactly as the first 15, in 4 groups of
12 (one site table and one embedding job per model and group). The first 15's files are reused
as they are. `summary_all63/` reports all 63 and, separately, the first 15 and the other 48 (an
independent replication of the first 15's conclusions).

## Re-running

```bash
sbatch --qos=job_gpu_preemptable --partition=gpu-invest --requeue --open-mode=append \
    linear_probing/slurm/embed_multimolecule.sbatch rna_fm --resume          # one model
sbatch --array=0-149 linear_probing/slurm/probe.sbatch                      # the 150 probes
sbatch linear_probing/slurm/report.sbatch                                   # summary/
sbatch --array=0-3 linear_probing/slurm/extension_sites.sbatch              # extension tables
sbatch ... linear_probing/slurm/embed_dnabert2.sbatch --group 0 --resume    # extension embeddings
sbatch --array=0-479 linear_probing/slurm/probe.sbatch --extension          # extension probes
sbatch linear_probing/slurm/report.sbatch --all63                           # summary_all63/
```

A finished probe (`metrics.json`) is skipped; an embedding run resumes from `progress.json`.

## Results (2026-12-14)

All 630 probes (63 RBPs × 10 feature sets) converged. Full tables and figures:
`<root>/linear_probing/summary_all63/report.md` (all 63, plus the first 15 and the other 48
separately); the first 15 alone: `<root>/linear_probing/summary/report.md`.

| feature set | mean test AUROC, 63 RBPs (95 % t-interval) | first 15 | other 48 |
|---|---|---|---|
| RNA-FM target | 0.790 (0.778–0.802) | 0.782 | 0.793 |
| RiNALMo-mega target | 0.786 (0.774–0.799) | 0.777 | 0.789 |
| HydraRNA target | 0.783 (0.770–0.795) | 0.774 | 0.785 |
| HydraRNA mean | 0.759 (0.745–0.773) | 0.752 | 0.761 |
| one-hot | 0.755 (0.741–0.769) | 0.738 | 0.760 |
| RNA-FM mean | 0.755 (0.740–0.769) | 0.748 | 0.757 |
| RiNALMo-mega mean | 0.754 (0.739–0.768) | 0.747 | 0.756 |
| DNABERT-2 target | 0.742 (0.729–0.755) | 0.731 | 0.746 |
| DNABERT-2 mean | 0.741 (0.726–0.755) | 0.734 | 0.743 |
| 4-mer | 0.722 (0.706–0.737) | 0.715 | 0.724 |

- The three RNA models' site vector beats the one-hot baseline by 0.028–0.035 (57–62 of 63
  RBPs); their window mean does not (−0.001 to +0.004). DNABERT-2 is below one-hot (−0.013,
  −0.014). Every embedding beats 4-mer frequencies.
- The first 15's conclusions replicate in the other 48; DNABERT-2 − one-hot becomes significant.
- Removing the test windows that share sequence with train changes mean AUROC by ≤ 0.0013.
- Differences between RBPs are larger than between feature sets: RBP explains about 82 % of
  the variance of the 630 AUROCs, feature set about 13 %.
- Not tested: homology between train and test genes (about 29 % of test genes have a train
  homologue); a nonlinear sequence baseline.

## Follow-up: 4-mer enrichment at the sites (exploratory, 2026-12-14)

`motifs.py`, `motifs.yaml`, `scripts/motifs.py`, `slurm/motifs.sbatch`; output
`<root>/linear_probing/motifs/` (`report.md`). Model-free: for each RBP, on train windows only,
log2 of each 4-mer's frequency in positives over negatives, in three zones (all; ±5 nt around
the crosslinked nucleotide; the rest), with CIs from resampling whole train genes and BH q-values;
the same minus its median over the other RBPs ("specific"); and each 4-mer's rate at every
offset from the site. The probes are not refitted and their results are not read.

- Positives are GC-richer than their matched negatives in 60 of 63 RBPs (+0.045 GC on average,
  up to +0.105), over the whole window, not only at the site: GGGG is enriched in 61 RBPs and
  UAUA depleted in all 63. Negatives are matched on gene, region and centre letter but not on
  local composition, so every probe can use this.
- Known motifs appear for several RBPs (e.g. QKI ACUAA, PTBP1 CU-rich, HNRNPC U-tracts,
  HNRNPK/PCBP2 C-rich, TRA2A GAA-rich, HNRNPA1 UAGG); for about 20 RBPs the top 4-mers are the
  shared GC-rich ones, and RBFOX2's GCAUG ranks below them. The comparison with independent motifs
  and the link to the probes' AUROC are the next step.
