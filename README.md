# RNA–RBP binding benchmark

Can models identify a crosslinked nucleotide from its RNA sequence and binding protein?
This submission separates validation on CORAL RNA–protein pairs from transfer to matched eCLIP sites.

## Start here · CPU reproduction

Use Python 3.13. Run these commands from a terminal. If already in the submission checkout, start at the virtual environment step. The archived scores are ordinary Git files. Skipping LFS avoids downloading about 640 MB of trained weights.

```bash
GIT_LFS_SKIP_SMUDGE=1 git clone --branch submission https://github.com/MishkaNastia/rna-rbp-benchmark.git
cd rna-rbp-benchmark
python3.13 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements-figures.txt
python analysis/verify.py
python analysis/figures.py
```

Verification checks the input hashes, scores, matched groups and paired tests. It writes 11 CSVs across four folders under `generated/`. The second command creates four PDF figures and PNG previews in `generated/figures/`. No GPU, lab login or model download is needed. Repeating these commands replaces generated files only.

| Question | Archived input | Generated tables | Figure |
|---|---|---|---|
| How do four frozen encoders perform on CORAL pairs? | [Validation histories and released scores](archive/validation) | `01_validation/{epochs,validation}.csv` | [Grouped validation scores](figures/01_validation.png) |
| How well can a logistic probe read the target nucleotide? | [63 HepG2 RBPs × five features](archive/probing) | `02_probing/{per_rbp,summary,paired}.csv` | [AUROC distributions](figures/02_probing.png) |
| Does CORAL transfer to eCLIP across window lengths? | [Matched and full-population metrics](archive/transfer) | `03_transfer/{matched,matched_per_rbp,full_population,attention}.csv` | [Window lengths and encoders](figures/03_transfer.png) |
| Does more context help the same 201-nt readout? | [Paired context results](archive/context) | `04_context/{absolute,paired}.csv` | [Within-cohort differences](figures/04_context.png) |

### How to interpret the results

1. **Validation.** Select the maximum validation MCC on fold 256 and read accuracy and positive-class F1 at the same epoch. DNABERT-2, RNA-FM, RiNALMo-mega and HydraRNA select epochs 3, 4, 4 and 3. The published checkpoint is separate. Its fold 2161 shares 1,726 of 2,098 positive ID pairs with the released training data. Its score is not an independent comparison. See [overlap counts](archive/validation/fold_overlap.json).
2. **Probing.** Each of the 63 proteins has a separate logistic regression for each frozen target representation and positional one-hot. Compare each encoder only against one-hot on the same RBPs. The per-protein 95% intervals use a gene bootstrap. Aggregate mean intervals use a t distribution across RBPs. The paired table retains the original bootstrap intervals and two-sided Wilcoxon tests with Holm correction across four comparisons.
3. **Transfer.** The primary table covers the common 1,170,006 sites across five released lengths and three frozen variants at 1,001 nt. Average each metric over cell lines within protein, then over 98 proteins. Undefined metrics are missing. AUPRC uses average precision. The supplementary full-population table combines sites within each RBP before scoring and uses each run's available sites. It includes up to 1,170,020 windows. The released 1,001-nt run scored 14 fewer controls. The 201-nt attention summary is descriptive.
4. **Context.** Compare the 201-nt slice of an extended encoding with direct encoding of those same 201 nt. RNA-FM covers 1,170,006 sites. HydraRNA uses two distinct cohorts. Long genes exceed 10,240 nt and contribute 99,957 scored sites. Shorter eligible genes span 1,001–10,240 nt and contribute 13,398 sites. Only this latter cohort supports the full pre-mRNA comparison. Use the paired changes within each cohort. The figure shows 95% t intervals across RBPs. The CSV applies Holm correction to the two-sided paired Wilcoxon tests within each cohort and metric. Only the 1,001-nt input on the shorter HydraRNA cohort shows an AUROC difference at adjusted p < 0.05 (Δ = +0.02670, adjusted p = 0.0000256). The full pre-mRNA comparison has adjusted p = 0.273.

## What requires additional inputs?

| Level | Starting point | Instructions |
|---|---|---|
| 1 · Figures and statistics | Tracked CSVs and JSON | Commands above |
| 2 · Rescoring | Fold 2161 scores are included. Full eCLIP and probe prediction files are external. | [Saved predictions](docs/RERUN.md#saved-predictions) |
| 3 · Inference | Four LFS checkpoints, upstream models, token states, prepared windows and GPU | [Inference](docs/RERUN.md#inference) |
| 4 · Preprocessing and training | Original data, references, RBPKit, public CORAL folds and cluster environments | [Full workflow](docs/RERUN.md) |

**Data access.** Contact the hosting Luisier Lab to request authorized access to the original eCLIP inputs, manifests, reference resources, processed Parquet files or saved predictions. Ubelix access is separate. Lab contact details will be supplied by the project team. The original preparation did not record an RBPKit commit. [Data provenance](docs/DATA.md) describes the matching source revision and which upstream annotation files must be obtained.

## Code map

- [analysis](analysis) contains the CPU tables, plots, source checks and matched scorer. [Archive provenance](docs/SOURCES.md) links inputs to the team revisions.
- [src/data](src/data) and [src/verify](src/verify) construct and independently verify per-RBP sequence sets. [src/proteins](src/proteins) resolves protein sequences.
- [external/coral_overlay](external/coral_overlay) installs the frozen-encoder workflows into upstream CORAL. [src/coral_pipeline](src/coral_pipeline) implements the native CORAL, HydraRNA and context workflows.
- [src/probing](src/probing) contains target extraction and logistic regression. [scripts](scripts) contains entry points and job wrappers. [conf](conf) holds the settings.
- [MuSIC](final_report/music) remains an independent team workflow.

For CPU development tests use a separate Python 3.13 environment without Torch. Install `python -m pip install -e '.[dev]' 'pandas>=3.1.2' 'pyarrow>=26'` and run `python -m pytest -q`. Real-data and model tests are optional and require their own environments. The Linux Pixi and GPU paths are documented separately.
