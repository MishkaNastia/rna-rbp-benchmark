# MuSIC: joint multi-RBP prediction

MuSIC (He et al., 2026) is published as one model per RBP, trained for cross-species transfer.
We adapted it to a **single model shared across 63 HepG2 RBPs**, where each RBP enters only
through its protein embedding. Then we asked two questions: does the readout matter, and does
the model use the protein at all? This page describes the pipeline, the three reported models,
and how MuSIC differs from the other two approaches in the project.

## How it differs from CORAL and the linear probes

| | CORAL (frozen-encoder heads) | Linear probes | Joint MuSIC |
|---|---|---|---|
| Training data | CORAL's pair-level folds (24,100 RNA–protein pairs, fold 256); **no eCLIP data** | eCLIP HepG2 train split, one RBP at a time | eCLIP HepG2 train split, **all 63 RBPs in one model** |
| Label | does this RNA bind this protein (whole molecule) | is this nucleotide a crosslink site | is the centre nucleotide a crosslink site |
| Objective | BCE on a log-mean-exp margin over 1,001-nt windows (multiple-instance style) | L2 logistic regression | BCE (`BCEWithLogitsLoss`) on the centre-site label |
| RNA input | frozen DNABERT-2, RNA-FM, RiNALMo-mega or HydraRNA tokens | one frozen embedding at the target nucleotide, or positional one-hot (804 features) | frozen **RiNALMo-giga** per-nucleotide embeddings (1,280) + 2 RNAfold pairing channels |
| Protein input | token states of the released CORAL's LoRA ESM-2 150M | none (one probe per RBP) | ProtT5-XL-UniRef50 residue embeddings (1,024) |
| Trainable | projection, 2 cross-attention layers, classifier (≈40 M) | 1 weight vector per RBP | the whole MuSIC network (CNN, cross-attention, head) |
| Selection | max validation MCC on CORAL fold 256 | validation AUROC picks the L2 strength | max validation AUROC on the eCLIP val split |
| Evaluation | zero-shot on 1,170,006 eCLIP test sites, 98 RBPs, HepG2 + K562 | 515,370 HepG2 test sites, 63 RBPs | 515,398 HepG2 test windows, 63 RBPs |

So CORAL is evaluated **zero-shot** on a task it was never trained for. The probes and MuSIC are
trained **on** eCLIP, on the same gene-level splits. RBPs are not held out in either, so neither
tests generalisation to unseen proteins. The probe and MuSIC numbers are therefore not
comparable to CORAL's except as a reference for what supervised training on the right task
reaches.

**RiNALMo-mega vs RiNALMo-giga.** CORAL and the probes use RiNALMo-mega (about 150 M parameters,
640-d, the multimolecule Hugging Face port). MuSIC uses RiNALMo-giga (about 650 M parameters,
1,280-d, the authors' original checkpoint), because published MuSIC does.

## Pipeline

```text
clip_processed/eCLIP_HepG2/<RBP>/rep1_*.parquet                       (rbpkit, see DATA.md)
  └─ scripts/music/to_fasta.py      → <RBP>/{positive,negative}_data/{train,test,heldout}.fa
       CLIP train → train.fa · CLIP val → test.fa (early stopping) · CLIP test → heldout.fa
  └─ scripts/slurm/music/fold_rna.sbatch   RNAfold (ViennaRNA 2.7.2) dot-brackets
  └─ scripts/slurm/music/embed_rna.sbatch  RiNALMo-giga, 201 × 1280 per window, float16 HDF5
  └─ scripts/slurm/music/rechunk_h5.sbatch one chunk per window, for random access
src/embedding/prott5.py (scripts/slurm/embed_prott5.sbatch)    ProtT5 residues per RBP
  └─ scripts/music/train.py   (scripts/slurm/music/train.sbatch VARIANT=...)
  └─ scripts/music/score.py   (scripts/slurm/music/score.sbatch MODEL=...)  held-out, once
  └─ scripts/music/export_results.py   → figures/05_music_*.csv
```

| Piece | Location |
|---|---|
| Upstream model code (two patched files, diffs in `lab_changes/`) | [`external/music/`](../external/music), see [`MODIFIED_FROM_UPSTREAM.md`](../external/music/MODIFIED_FROM_UPSTREAM.md) |
| Joint dataset, loader, training loop, checkpointing | [`src/music/`](../src/music) |
| Entry points | [`scripts/music/`](../scripts/music) |
| Slurm jobs and their shared settings | [`scripts/slurm/music/`](../scripts/slurm/music) (`env.sh`) |
| The 63 RBPs | [`conf/music/rbps.txt`](../conf/music/rbps.txt), identical to the probe panel |
| Environment | [`envs/music.yml`](../envs/music.yml) (Python 3.11, torch 2.1.0+cu118, flash-attn 2.3.2, RiNALMo at `2c2c5c1`) |

**What changed from upstream, and what did not.** The CNN, cross-attention and head are
upstream's. We made these changes:

1. Added a `readout` argument. `gpool` is upstream's `AdaptiveAvgPool1d(1)`. `centre` keeps all
   201 positions through cross-attention and reads position 100.
2. Fixed a relative path so RNAfold's parser is found.
3. Replaced upstream's two-pass cross-species loop with one pass. Within one species
   (`smooth_rate = 1`) the second pass is identical to the first, so its loss reduces to plain BCE.

The optimiser is upstream's: Adam, β = (0.9, 0.999), weight decay 1e-6, gradient-norm clip 5.
Training uses bf16 autocast.

## The three reported models

All three share data, splits, proteins and the held-out panel. The arguments are those in
`scripts/slurm/music/train.sbatch`:

| `VARIANT` | Readout | Windows/class/RBP | Schedule | Epochs run | Selected | Best val AUROC | Wall-clock (sum of epochs) |
|---|---|---|---|---|---|---|---|
| `gpool_5k_pretrain` → `gpool_5k` | gpool | 5,000 | phase 1: upstream warm-up from 1e-3 (×8 target), early stop after epoch 47; phase 2: cosine from 1e-4 for 12 epochs, initialised from phase-1 epoch 26 | 47 + 12 | phase-2 epoch 9 | 0.6858 | ≈ 11.7 h |
| `centre_5k` | centre | 5,000 | cosine from 1e-3, 50 epochs planned | 16 (stopped at epoch 17, see below) | 11 | 0.7570 | ≈ 2.6 h |
| `centre_20k` | centre | ≤ 20,000 | cosine from 1e-3, 15 epochs | 15 | 14 | 0.7707 | ≈ 9.6 h |

The arguments of `gpool_5k` and `centre_20k` are recorded in their `run.json`. `centre_5k` has
no `run.json` (the crash below preceded the run's final write), so its arguments come from its
`train.log`, and `train.sbatch` reproduces them.

- **centre_5k stopped early.** At epoch 17 the run crashed with
  `ValueError: Input y_pred contains NaN` (training log `rrb-train-201b-25027127.out`).
  `model_best.pth` from epoch 11 had already been written, and it is the reported model.
- **The readout contrast is confounded by the schedule.** gpool-5k needed the two-phase schedule,
  so the held-out gpool-vs-centre contrast is not readout-only. A readout-only control exists on
  validation: the centre code with the gpool readout and the centre schedule reached 0.6678
  validation AUROC, against 0.7570 for centre (jobs 25027127 and 25027128; lab store
  `diagnostics/centre_code_gpool_control`). The manuscript does not report it.
- Per-epoch training and validation metrics:
  [`figures/05_music_training.csv`](../figures/05_music_training.csv).

## Evaluation

[`scripts/music/score.py`](../scripts/music/score.py) is the only code that reads `heldout.fa`.
It does one gradient-free pass at batch size 256 with bf16 autocast. With `--identity-control`
it also scores the same windows with protein embeddings permuted across RBPs (seed 0); with
`--calibrate` it reports balanced accuracy at a shared and a per-RBP threshold.

**Two AUROCs, and they are not interchangeable.** Every table reports both:

| Name in the JSON | Name in the CSV | What it is |
|---|---|---|
| `avg_auroc_over_rbps` | `auroc` | AUROC computed per RBP, then averaged over the 63 (equal weight per RBP). This is the headline number in the manuscript. |
| `auroc_pooled_all_windows` | `auroc_pooled` | one AUROC over all 515,398 windows at once (equal weight per window, so it also reflects how scores are calibrated between RBPs). |

The pooled value is the lower of the two for all three models, and it is what `--expect-auroc`
checks, because it is the single number that moves if anything in the scoring path changes.

- **Saved outputs** (lab store): `results/music/<model>/heldout_scores[_control].json` and
  `predictions/music/<model>/heldout_predictions.npz` (label, RBP index, real and permuted score
  per window).
- **Exported results** (this repository): `figures/05_music_{per_rbp,headline,calibration,training,regions}.csv`.
  `analysis/tables.py` then writes `figures/05_music_permutation.csv` and
  `figures/05_music_regions_summary.csv`.
- **Which window each prediction is.** The `npz` stores scores by position, without window IDs.
  [`scripts/music/align_predictions.py`](../scripts/music/align_predictions.py) recovers them
  without a GPU or the model. Scoring reads the cache in a fixed order: block shuffle with seed 0,
  one block per buffer, 16 workers, batch 256. `ScoringOrder` in `src/music/data.py` replays that
  order through the same DataLoader. The script stops unless three checks pass, and all three
  passed on 17 December 2026:
  1. The label and RBP match at all 515,398 positions of all three models.
  2. All 748 position pairs scored on identical inputs carry bit-identical scores, compared with
     3–5% within 1e-3 when another row of the same block is swapped in. These pairs are a
     sequence repeated within an RBP, or one shared by two RBPs linked through the control's
     protein permutation. This check settles the row order inside a block, which labels alone
     cannot.
  3. The cache's own `rna_names` resolve every position to exactly one HepG2 test site.

  It writes `predictions/music/heldout_windows.parquet` (lab store): position, RBP, label,
  `site_id`, gene, coordinates and transcript region. `export_results.py` turns it into the
  per-region AUROC of `05_music_regions.csv`, and `analysis/figures.py` draws
  `05_music_regions_auroc`. Negatives are region-matched, and an RBP enters a region with at
  least 20 positives there (`MIN_PER_CLASS` in `analysis/tables.py`).
- **Why 515,398 and not 872,088.** The 63 RBPs' `test.parquet` files hold 872,088 test sites:
  515,398 HepG2 and 356,690 K562. `to_fasta.py --cell-line HepG2` keeps the HepG2 sites, all of
  them (the held-out split is never subsampled). Nothing else is filtered: FASTA, annotation,
  cache rows and the site table agree row for row in all 126 files.
- **Determinism.** Re-scoring the centre models reproduces every printed digit; two independent
  rescorings of `centre_20k` both gave an average-over-RBPs AUROC of 0.7671346743. For gpool, the
  first scoring pass and the `--identity-control` pass differ by up to 1e-4 per metric; the
  reported numbers come from the control pass, which is the one the saved predictions belong to.
- **Pass the right readout.** `readout` adds no parameters, so a `gpool` checkpoint loads
  strictly into a `centre` model and vice versa. A mismatch is silent and shows up only as a
  wrong AUROC. `score.sbatch` derives the readout from the model name and, for the three
  published models, fails unless the pooled AUROC matches the value below within 1e-3:

| Model | Readout | Pooled AUROC (`--expect-auroc`) | Average AUROC over the 63 RBPs (headline) |
|---|---|---|---|
| `gpool_5k` | `gpool` | 0.680591 | 0.6809 |
| `centre_5k` | `centre` | 0.750436 | 0.7631 |
| `centre_20k` | `centre` | 0.765150 | 0.7671 |

## Reproduce

Level 1 (no GPU): `python analysis/reproduce.py` rebuilds Tables 3, 13–15 and the
`05_music_*` figures from the tracked CSVs.

Level 2 (checkpoints and cached inputs, one GPU):

```bash
python scripts/download_weights.py --experiment music
# Paths come from scripts/slurm/music/env.sh; override any of them with --export.
for m in gpool_5k centre_5k centre_20k; do
  sbatch --export=ALL,MODEL=$m scripts/slurm/music/score.sbatch   # readout = name prefix
done
```

Each job takes about 9 minutes on one GPU and writes
`$RNA_BENCHMARK_ROOT/rescored/music/<model>/heldout_scores.json`, leaving the
reported `results/music` alone. It fails on its own if the pooled AUROC has moved. Then:

```bash
python scripts/music/compare_rescored.py            # against the CSVs tracked here
python scripts/music/compare_rescored.py --reference results   # full precision, lab store only
```

That compares 514 values per model (both variants, the headline block and all 63 per-RBP
metrics), and with `--reference results` the per-window scores as well; it exits non-zero on any
difference beyond the tolerance. `scripts/music/export_results.py` regenerates the CSVs
themselves from the reported `results/music` tree, after `scripts/music/align_predictions.py`
has written the window index the regional CSV needs (CPU only, about a minute as a Slurm job).

Level 3 (from `clip_processed`): run `to_fasta.py`, then `fold_rna`, `embed_rna` and `rechunk_h5` per RBP
(array jobs over `conf/music/rbps.txt`), then `train.sbatch` (output in
`$RNA_BENCHMARK_ROOT/retrained/music`) with `VARIANT=gpool_5k_pretrain`, `gpool_5k`, `centre_5k`
and `centre_20k`, then score as above. `gpool_5k` is phase 2 and reads phase 1's
`model_best.pth`, so `gpool_5k_pretrain` has to finish first; the other two are independent.
Retrained checkpoints will not reproduce the reported numbers digit for digit, since the
published runs were preempted and resumed. In full:

```bash
sbatch scripts/slurm/embed_prott5.sbatch                      # protein embeddings
pixi run python scripts/music/to_fasta.py \
  --sequences-dir "$SEQUENCES_DIR" --out-dir "$MUSIC_DATA/within_species" \
  --rbp-list conf/music/rbps.txt --n-per-class 5000 --val-per-class 1250 \
  --splits train val test                                 # rbpkit splits -> MuSIC FASTA (repo env)
g++ -O2 -o external/music/data_gerenate/fold_str_annotion/parse_secondary_structure_v2 \
       external/music/data_gerenate/fold_str_annotion/parse_secondary_structure_v2.cpp
sbatch --array=0-62 scripts/slurm/music/fold_rna.sbatch       # RNAfold
sbatch --array=0-62 scripts/slurm/music/embed_rna.sbatch      # RiNALMo-giga window caches
sbatch --array=0-62 scripts/slurm/music/rechunk_h5.sbatch     # one chunk per window
for v in gpool_5k_pretrain gpool_5k centre_5k centre_20k; do
  sbatch --wait --export=ALL,VARIANT=$v scripts/slurm/music/train.sbatch
done
for m in gpool_5k centre_5k centre_20k; do sbatch --export=ALL,MODEL=$m scripts/slurm/music/score.sbatch; done
```

**Cluster settings.** The jobs carry the resources the reported runs used, including the GPU type
(`rtx4090` for scoring and embedding, `h100` for training, as in the original jobs and the
training logs). Some schedulers refuse a GPU request that names no type, so override with
`sbatch --gres=gpu:<type>:1` rather than removing it. `sbatch --test-only` accepts every job here
except `train.sbatch`, which asks for 16 CPUs for 23.5 h and so exceeds a free-tier
`MaxCpuRunMinsPerUser` allowance; that is an account limit, not a defect in the script.

### What the inputs are, and which of them still exist

Scoring and training read the RNA caches, not the FASTA files; only `fold_rna` and `embed_rna`
need the RiNALMo weights. The caches are large (627 GB at 5k, 1.29 TB at 20k) and were produced
on scratch storage under a 30-day purge, so what survives is what was copied off it.

| Input | What depends on it | State as of 17 December 2026 |
|---|---|---|
| Checkpoints, held-out scores, predictions, histories, logs, diagnostics | the reported numbers | on the lab store, permanent |
| Per-RBP `train.fa`, `test.fa`, `heldout.fa` and their `*_annotation.tsv` | re-embedding, both window caps | present, so RNAfold need not run again |
| Protein embeddings (111 × `(L_p, 1024)`) | training, scoring | on the lab store, permanent |
| Held-out RNA cache (126 files, 249 GB) | scoring | **copied to the lab store**; the original is on scratch, purge expected about 10 January 2027 |
| Validation RNA cache (126 files, 78 GB) | training's early stopping | **copied to the lab store**, under the 20k tree; same purge on scratch |
| Training RNA caches (5k and 20k) | training | **deleted**, regenerable |

Before the scratch purge, the caches that still existed were copied to
`$RNA_BENCHMARK_ROOT/music_cache/`, leaving the originals untouched. Verified contents:

| `music_cache/` subtree | Holds | Size |
|---|---|---|
| `music_data/within_species/` | the 126 `heldout_RiNALMo_rnaembedding.h5` files, plus every `*.fa` and `*_annotation.tsv` of the 5k tree | 249 GB |
| `music_data_20k/within_species/` | the 126 validation caches (`test_RiNALMo_rnaembedding.h5`), plus `train.fa` and `train_annotation.tsv` of the 20k tree | 78 GB |

`SHA256SUMS.fasta_and_annotations` in that directory covers the 1,260 text inputs. Point
`MUSIC_DATA` at `music_cache/music_data/within_species` to rescore without touching scratch.

Because the preserved tree is where the jobs now look by default (`MUSIC_DATA` in
[`env.sh`](../scripts/slurm/music/env.sh)), **scoring needs no regeneration at all**. Only
retraining does, since no training cache survives.

To regenerate one, run `embed_rna.sbatch` as a 63-task array over `conf/music/rbps.txt` with
`SPLITS` naming the splits you need, then `rechunk_h5.sbatch`; `fold_rna.sbatch` is only needed
where an `*_annotation.tsv` is missing, which is nowhere in the preserved tree. Write a
regenerated tree somewhere with room (scratch) and pass it as `MUSIC_DATA`, or `MUSIC_DATA_20K`
for the 20k runs. Regenerating the training cache took about 7 h as such an array job; it needs
the RiNALMo-giga weights, which scoring does not. Protein embeddings come from
`src/embedding/prott5.py` (`conf/embedding/prott5.yaml`, `scripts/slurm/embed_prott5.sbatch`).

## What has been verified, and what has not

Checked on 17 December 2026, after the pipeline was reorganised into this repository's layout.
The reported numbers come from the original runs of 14–16 December 2026; **the models were not
rerun during the reorganisation**, so nothing below claims a fresh end-to-end reproduction.

| Claim | How it was checked | Result |
|---|---|---|
| The three checkpoints are the ones the results came from | SHA-256 against `conf/checkpoints.json` | all three match |
| Both readouts build and load those checkpoints strictly | `tests/music/test_model.py` in an environment built from `envs/music.yml` | 6 passed |
| Every input scoring needs is present and readable | all 126 held-out cache files and all 63 protein embeddings opened | complete |
| The preserved cache is independent of scratch | not symlinks; size and first/last MB match the originals | confirmed |
| The exported CSVs match the saved JSON | `compare_rescored.py --reference figures` run on the reported outputs of all three models, 514 values each | agree; largest difference 5.0e-7, which is the CSVs' six-decimal rounding |
| `envs/music.yml` pins what actually ran | every version compared with the environment that produced the results | all match; the spec adds `pyarrow` and RNAfold, which that environment lacked |
| `envs/music.yml` builds, and the result works | built from the file, then imports, a parquet round-trip, `RNAfold --version` and `tests/music` | **builds and passes.** The build exposed one defect, now fixed: `pyarrow` was unpinned and resolved to a release needing NumPy 2, which cannot import against the pinned 1.26.4 and would have broken `to_fasta.py` |
| The jobs are submittable as written | `sbatch --test-only` on all five | all accepted except `train.sbatch`, refused on a free-tier CPU-minutes limit |
| **Held-out scoring reproduces the reported metrics** | — | **not rerun here.** The reported values come from the original scoring jobs; a rerun is one `score.sbatch` per model, about 9 GPU-minutes each |
| **Training reproduces the reported checkpoints** | — | **not rerun here**, and it cannot be without regenerating a training cache |

The determinism statements under Evaluation are the original runs' own repeat scorings, not
checks made during the reorganisation.

## Tests

`tests/music/test_model.py` checks that both readouts produce the right output shape, and that
the centre readout responds to a change at position 100. With `RNA_BENCHMARK_ROOT` set, it also
checks that all three published checkpoints load strictly. Run it in the MuSIC environment
(`envs/music.yml` includes `pytest`); it needs no GPU and takes a few seconds:

```bash
OPENBLAS_NUM_THREADS=1 python -m pytest tests/music -q
```
