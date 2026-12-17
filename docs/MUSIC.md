# MuSIC: implementation notes

How the joint multi-RBP adaptation of MuSIC is put together, and the details that matter when
rerunning it. The pipeline and its commands are in the README under "MuSIC"; the input data are
described in [DATA.md](DATA.md) and the weights in [CHECKPOINTS.md](CHECKPOINTS.md).

## Where the code lives

| Piece | Location |
|---|---|
| Upstream model code (two patched files, diffs in `lab_changes/`) | [`external/music/`](../external/music), see [`MODIFIED_FROM_UPSTREAM.md`](../external/music/MODIFIED_FROM_UPSTREAM.md) |
| Joint dataset, loader, training loop, checkpointing | [`src/music/`](../src/music) |
| Entry points | [`scripts/music/`](../scripts/music) |
| Slurm jobs and their shared settings | [`scripts/slurm/music/`](../scripts/slurm/music) (`env.sh`) |
| The 63 RBPs | [`conf/music/rbps.txt`](../conf/music/rbps.txt), identical to the probe panel |
| Environment | [`envs/music.yml`](../envs/music.yml) (Python 3.11, torch 2.1.0+cu118, flash-attn 2.3.2, RiNALMo at `2c2c5c1`) |

## What changed from upstream, and what did not

The CNN, cross-attention and head are upstream's, and so is the optimiser (Adam,
β = (0.9, 0.999), weight decay 1e-6, gradient-norm clip 5, bf16 autocast). Three changes were
made:

1. A `readout` argument. `gpool` is upstream's `AdaptiveAvgPool1d(1)`; `centre` keeps all 201
   positions through cross-attention and reads position 100.
2. A fixed relative path, so RNAfold's parser is found.
3. One training pass instead of upstream's two-pass cross-species loop. Within a single species
   (`smooth_rate = 1`) the second pass is identical to the first, so its loss reduces to plain
   BCE.

## The three reported models

All three share the data, splits, proteins and held-out panel; the arguments are those in
`scripts/slurm/music/train.sbatch`.

| `VARIANT` | Readout | Windows/class/RBP | Schedule | Epochs run | Selected | Best val AUROC |
|---|---|---|---|---|---|---|
| `gpool_5k_pretrain` → `gpool_5k` | gpool | 5,000 | phase 1: upstream warm-up from 1e-3 (×8 target), early stop after epoch 47; phase 2: cosine from 1e-4 for 12 epochs, initialised from phase-1 epoch 26 | 47 + 12 | phase-2 epoch 9 | 0.6858 |
| `centre_5k` | centre | 5,000 | cosine from 1e-3, 50 epochs planned | 16 | 11 | 0.7570 |
| `centre_20k` | centre | ≤ 20,000 | cosine from 1e-3, 15 epochs | 15 | 14 | 0.7707 |

`gpool_5k` and `centre_20k` record their arguments in `run.json`. `centre_5k` has none: at epoch
17 that run crashed with `ValueError: Input y_pred contains NaN`, before the run's final write.
`model_best.pth` from epoch 11 had already been written and is the reported model; its arguments
come from its `train.log`, and `train.sbatch` reproduces them.

The readout contrast is therefore confounded by the schedule, since gpool-5k needed the
two-phase one. A readout-only control exists on validation (the centre code with the gpool
readout and the centre schedule, lab store `diagnostics/centre_code_gpool_control`) but is not
part of the reported results. Per-epoch metrics for all runs are in
[`figures/05_music_training.csv`](../figures/05_music_training.csv).

## Evaluation

[`scripts/music/score.py`](../scripts/music/score.py) is the only code that reads `heldout.fa`.
It makes one gradient-free pass at batch size 256 with bf16 autocast.

**Two AUROCs, and they are not interchangeable.** Both are reported in every table:

| In the JSON | In the CSV | What it is |
|---|---|---|
| `avg_auroc_over_rbps` | `auroc` | AUROC per RBP, then averaged over the 63 (equal weight per RBP) |
| `auroc_pooled_all_windows` | `auroc_pooled` | one AUROC over all 515,398 windows (equal weight per window, so it also reflects cross-RBP calibration) |

The pooled value is the lower of the two for all three models, and it is what `--expect-auroc`
guards, because it is the single number that moves if anything in the scoring path changes.
`score.sbatch` derives the readout from the model name and refuses to proceed unless the pooled
AUROC matches within 1e-3:

| Model | Readout | Pooled AUROC |
|---|---|---|
| `gpool_5k` | `gpool` | 0.680591 |
| `centre_5k` | `centre` | 0.750436 |
| `centre_20k` | `centre` | 0.765150 |

**Pass the right readout.** `readout` adds no parameters, so a `gpool` checkpoint loads strictly
into a `centre` model and vice versa. A mismatch is silent and shows up only as a wrong AUROC.

**Determinism.** Rescoring the centre models reproduces every printed digit; two independent
rescorings of `centre_20k` both gave an average-over-RBPs AUROC of 0.7671346743. For gpool, the
first scoring pass and the `--identity-control` pass differ by up to 1e-4 per metric; the
reported numbers come from the control pass, which is the one the saved predictions belong to.
These are the original runs' own repeat scorings.

**Why 515,398 windows.** The 63 RBPs' `test.parquet` files hold 872,088 test sites: 515,398
HepG2 and 356,690 K562. `to_fasta.py --cell-line HepG2` keeps all of the HepG2 sites, since the
held-out split is never subsampled. Nothing else is filtered: FASTA, annotation, cache rows and
the site table agree row for row in all 126 files.

**Saved outputs.** `results/music/<model>/heldout_scores[_control].json` and
`predictions/music/<model>/heldout_predictions.npz` (label, RBP index, real and permuted score
per window) on the lab store;
`figures/05_music_{per_rbp,headline,calibration,training,regions}.csv` in this repository, from
which `analysis/tables.py` derives `05_music_permutation.csv` and `05_music_regions_summary.csv`.

## Recovering which window each prediction is

The `npz` files store scores by position, without window identifiers, so the per-region results
rest on a reconstructed mapping — unlike every other result here, which is recorded directly.
[`scripts/music/align_predictions.py`](../scripts/music/align_predictions.py) recovers it without
a GPU or the model: scoring reads the cache in a fixed order (block shuffle with seed 0, one
block per buffer, 16 workers, batch 256), and `ScoringOrder` in
[`src/music/data.py`](../src/music/data.py) replays that order through the same DataLoader. The
script writes nothing unless three checks pass, and all three passed on 17 December 2026:

1. Label and RBP match at all 515,398 positions of all three models.
2. All 748 position pairs scored on identical inputs carry bit-identical scores, against 3–5%
   agreement within 1e-3 when another row of the same block is swapped in. These pairs are a
   sequence repeated within an RBP, or one shared by two RBPs through the control's protein
   permutation. This check settles the row order inside a block, which labels alone cannot.
3. The cache's own `rna_names` resolve every position to exactly one HepG2 test site.

It writes `predictions/music/heldout_windows.parquet` (lab store) with position, RBP, label,
`site_id`, gene, coordinates and transcript region. `export_results.py` turns that into the
per-region AUROC of `05_music_regions.csv`. Negatives are region-matched, and an RBP enters a
region when it has at least 20 positives there (`MIN_PER_CLASS` in `analysis/tables.py`).

## Inputs: what exists and what has to be regenerated

Scoring and training read the RNA caches, not the FASTA files; only `fold_rna` and `embed_rna`
need the RiNALMo-giga weights. The caches are large (627 GB at the 5k cap, 1.29 TB at 20k) and
were produced on scratch storage under a 30-day purge, so what survives is what was copied off
it, into `$RNA_BENCHMARK_ROOT/music_cache/`.

| Input | Needed for | State as of 17 December 2026 |
|---|---|---|
| Checkpoints, held-out scores, predictions, histories, logs | the reported numbers | lab store, permanent |
| Per-RBP `train.fa`, `test.fa`, `heldout.fa` and their `*_annotation.tsv` | re-embedding at either cap | present, so RNAfold need not run again |
| Protein embeddings (111 × `(L_p, 1024)`) | training, scoring | lab store, permanent |
| Held-out RNA cache (126 files, 249 GB) | scoring | copied to the lab store; the scratch original is due to be purged about 10 January 2027 |
| Validation RNA cache (126 files, 78 GB) | training's early stopping | copied to the lab store, under the 20k tree |
| Training RNA caches (5k and 20k) | training | deleted, regenerable |

`SHA256SUMS.fasta_and_annotations` in `music_cache/` covers the 1,260 text inputs. Because
`MUSIC_DATA` in [`env.sh`](../scripts/slurm/music/env.sh) already points at the preserved tree,
**scoring needs no regeneration at all**; only retraining does. To rebuild a training cache, run
`embed_rna.sbatch` as a 63-task array over `conf/music/rbps.txt` with `SPLITS` naming the splits
needed, then `rechunk_h5.sbatch`, writing to somewhere with room (scratch) and passing it as
`MUSIC_DATA` (or `MUSIC_DATA_20K`). That took about 7 h as an array job. `fold_rna.sbatch` is
only needed where an `*_annotation.tsv` is missing, which is nowhere in the preserved tree.

## Cluster settings

The jobs carry the resources the reported runs used, including the GPU type (`rtx4090` for
scoring and embedding, `h100` for training). The `gpool` runs actually trained on an RTX 4090
and the `centre` runs on an H100 NVL, as the first line of each `train.log` records. Some schedulers refuse a GPU request that names no
type, so override with `sbatch --gres=gpu:<type>:1` rather than removing it. `sbatch --test-only`
accepts every job except `train.sbatch`, which asks for 16 CPUs for 23.5 h and so exceeds a
free-tier `MaxCpuRunMinsPerUser` allowance; that is an account limit, not a defect in the script.

## Tests

[`tests/music/test_model.py`](../tests/music/test_model.py) checks that both readouts produce the
right output shape and that the centre readout responds to a change at position 100. With
`RNA_BENCHMARK_ROOT` set, it also loads all three published checkpoints strictly. It needs no GPU
and takes a few seconds:

```bash
OPENBLAS_NUM_THREADS=1 python -m pytest tests/music -q
```
