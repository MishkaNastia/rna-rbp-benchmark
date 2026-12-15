# Linear probing of frozen RNA/DNA encoders (HepG2 eCLIP)

A standalone experiment, kept apart from the repository's pipelines: nothing outside this
folder imports it, and it changes no existing file. It reads existing code (`src`,
`scripts/hydrarna`) and checkpoints without editing them.

**Question.** Do frozen, unmasked final-layer embeddings of DNABERT-2, RNA-FM, HydraRNA and
RiNALMo-mega separate eCLIP crosslink sites from matched negatives in a linear probe? The
embedding of the target nucleotide is compared with the mean-pooled embedding, against a
positional one-hot and a 4-mer frequency baseline. Each RBP gets its own L2 logistic
regressions (scikit-learn), with C chosen on validation AUROC. Results are per-RBP and mean
test AUROC with 95% confidence intervals.

**Data.** 15 HepG2 RBPs drawn at random from the 63 with replicate-1 windows in every split
(`numpy.random.default_rng(42)`, without replacement). The windows are the existing 201-nt
windows and gene-level splits: test from `<root>/sequences/L201`, train and val from the
same pipeline and settings at commit `a4f5082` (`config.yaml` names both).

## Steps

| step | what | run | status |
|---|---|---|---|
| 1 | draw the RBPs, build and check the site table | `python linear_probing/scripts/select_sites.py` (or `sbatch linear_probing/slurm/sites.sbatch`) | done |
| 2-3 | embeddings of the four encoders | (to come) | |
| 4 | probes and report | (to come) | |

Run from the repository root; steps 1 and 4 in the project (pixi) environment.

## Step 1: the site table

`linear_probing/sites.py` (`build_site_table`, `write_site_table`). It keeps the HepG2
replicate-1 rows of each split; the train/val files also hold K562 rows, whose split was drawn
separately. It stops if:

- the three runs' settings differ;
- a source file changed since the windows were cut;
- a row is not a 201-nt window with a 0/1 label equal to `is_crosslinked`;
- a site id repeats;
- an RBP's train, val and test share a gene.

It removes only windows with a letter other than A, C, G or T, for every model alike, and
measures class balance and the matching of negatives (gene x region x target nucleotide
cells) before and after.

Windows whose exact sequence also occurs in an earlier split are kept. They are mostly
positives at a crosslink shared by two overlapping genes in different splits; dropping them
would leave their matched negatives unpaired. They are counted per RBP and split in the
`dup_*` columns of `sites_report.csv`, so the evaluation can report them.

Outputs in `<root>/linear_probing/sites/`:

| file | content |
|---|---|
| `sites.parquet` | the kept windows, RBP by RBP, split by split (train, val, test); every model and baseline reads its rows in this order |
| `sites.csv.gz` | the columns the encoders need, for environments without pyarrow |
| `selection.json`, `selected_rbps.txt` | the draw (seed, method, eligible RBPs, draw order) and the 15 RBPs, one per line |
| `sites_report.csv` | per RBP and split: rows read, non-ACGT removals, kept, classes, identical windows within the split, and kept windows that repeat an earlier split's sequence (`dup_in_earlier_split`, `..._positives`, `dup_in_train`, `dup_in_train_same_label`) |
| `sites_balance.csv` | per RBP and split, before and after: positive share, unbalanced matching cells, excess share, `disrupted` |
| `sources.csv`, `gene_overlaps.csv` | source hash checks; genes shared by two splits (all 0) |
| `manifest.json` | the table's content hash (`table_hash`), checks, input hashes, config, commit |

## Tests

```bash
ruff check linear_probing && ruff format --check linear_probing && pytest linear_probing/tests
```

CPU only, no real data.
