# METHODOLOGY.md

**Complete description of all datasets, preprocessing, models, training and evaluation procedures in
the `rna-rbp-benchmark` project.**

Audit date 2026-12-15. Reconstructed from the implementation, the configuration files, the job
records and the run artifacts, not from the documentation — where documentation and code disagree,
the code is reported and the disagreement is flagged.

**Labels:** **[V]** verified against an artifact · **[C]** computed by the auditor · **[D]** documented
only, no surviving artifact · **[I]** auditor's inference · **[M]** missing, recorded nowhere.

> **Path note.** On 2026-12-15 at 20:29 a concurrent session moved `linear_probing/` into the package
> layout (`src/probing/`, `conf/probing/`, `scripts/probing/`, `tests/probing/`, `docs/PROBING.md`).
> Paths below use the layout in which the experiments actually ran; the mapping is in
> `MISSING_INFORMATION.md`. Storage paths under `<root>/` are unchanged.
>
> **Abbreviations.** `REPO` = the git repository. `<root>` = `$RNA_BENCHMARK_ROOT`, the data and
> results root.
>
> **People** are referred to by role, never by name or cluster account: **collaborator A** built
> the dataset (`rbpkit`) and ran three of the eight CORAL arms, **collaborator B** ran MuSIC, the
> ProtT5 embeddings and the probes' train/validation windows, **collaborator C** ran the rbpkit
> probe suite (§14), and **the author** ran everything else. "Their own tree" means that person's
> working area on the lab filesystem, beside this repository.

---

# Part I — Dataset and preprocessing

## 1 · Provenance

**[V]** Three generations of processing, by three people:

```
ENCODE eCLIP crosslink-count GFFs            (group/genomics/CLIP_for_raphaelle/hg38/)
        │   ENCSR + ENCFF accessions preserved in every report's run.inputs
        ▼
rbpkit 0.1.0   (collaborator A's working copy; run 2026-11-28/29)
        │   GRCh38.p14 + GENCODE v44 chr_patch_hapl_scaff
        ▼
<root>/clip_processed/{eCLIP_HepG2, eCLIP_K562, iCLIP}/<RBP>/rep<N>_<split>.parquet
        │   897 parquet files, one schema; 299 reports, one identical parameter set
        ▼
REPO `prepare` task  (src/data/, this project)
        ▼
<root>/sequences/L{101,201,401,801,1001}/<RBP>/test.parquet
```

**[V] `rbpkit` is versioned upstream — at `github.com/AI-for-RNA-Biology/rbpkit` (HEAD `e93aef9`,
25 commits, single author) — but the build is not pinned:** all 299 reports record
`git_commit: null`, the working copy that built the data (in collaborator A's tree) has no `.git`,
and the workspace clone sits two commits behind the clone that produced the probe numbers.
**The source is recoverable; the exact code that produced this dataset is not.** This is the single largest
reproducibility gap in the project.

**[V]** Genome: GRCh38.p14, unmasked (`lowercase in window: 0` — no soft-masking exists anywhere).
Annotation: GENCODE v44, `chr_patch_hapl_scaff`.

## 2 · Biological and experimental context

**[V]** eCLIP (enhanced crosslinking and immunoprecipitation) identifies, at nucleotide resolution,
positions where a UV-crosslinked RBP was bound. The input here is **crosslink counts per nucleotide**,
not called peaks — **[M]** peak calls were never available, so "overlaps a peak" had to be replaced
everywhere by "crosslink density".

**[V]** Cell lines: **HepG2** (hepatocellular carcinoma) and **K562** (chronic myelogenous leukaemia),
the two ENCODE eCLIP reference lines. An `iCLIP` protocol folder (20 RBPs, HeLa / Flp-In 293 / Cal51)
exists in `clip_processed/` and is **excluded from every experiment** by `conf/data/default.yaml`
(`protocol: eCLIP`).

**[C]** Two properties of the assay bound what any model can achieve, and are discussed nowhere in
the project:
- Mean Jaccard between the two eCLIP replicates is **0.0433** (range 0.0134–0.1603).
- Only **8.2 %** of crosslink positions have more than one supporting read
  (`score_frac_gt1` mean 0.0822).

The benchmark uses **replicate 1 only**.

## 3 · The RBP counts — three different numbers

**[V]** These are confused in the project's own documents; all three are correct for different
things.

| Count | What it is |
|---|---|
| **98** | Distinct eCLIP RBP names = 63 HepG2 ∪ 77 K562, 42 in both. **This is the benchmark.** |
| **111** | Protein-registry labels: eCLIP + iCLIP names resolving to a reviewed UniProt entry ≤ 1022 aa |
| **109** | Distinct protein *accessions* among those 111 — TARDBP/TDP43 (Q13148) and U2AF2/U2AF65 (P26368) are duplicate sequences with duplicate cache entries **[C]** |
| **63** | HepG2 RBPs = the eligible pool for the linear-probing study |

**[V] Registry construction** (`src/proteins/`): 126 manifest labels → 125 UniProt-resolved (all
`reviewed`) → **111** after the ≤ 1022 aa cap. The arithmetic closes exactly: 126 − 1 − 14 = 111. The
one identity failure is TBRG4/FASTKD4 ("found 0"); the 14 exclusions are length (PRPF8 2335 aa …
SLTM 1034 aa). Resolution is a hand-rolled manifest parser → a 9-entry alias table → UniProtKB REST
`(gene_exact:X) AND (organism_id:9606)`, reviewed-first, with more than one reviewed hit a hard
error. **[M] No UniProt release version is recorded anywhere**; only four CSV SHA-256 hashes, which
the audit reproduced exactly. **[V]** One flagged, never-resolved mis-alias: `CGI99 → NUDT21
(O43809)`, probably RTRAF/C14orf166 — harmless because CGI99 is iCLIP-only.

## 4 · Positives, negatives and matching

**[V] Positive** = one nucleotide at which the GFF records ≥ 1 crosslink, lying inside an annotated
CDS, 5′UTR, 3′UTR or intron, randomly down-sampled to a per-experiment quota. **No score filter is
applied** — ~95 % of raw positives are single-cDNA events.

**[V] Negative** = one nucleotide in the **same gene**, the **same region type**, with the **same
centre base**, **≥ 512 nt from any crosslink** of that experiment.

**[V] The matching is by cell capacity, not by pair.** `rbpkit`'s sampler (`kit.py:1413-1600`) draws
negatives against *cell* capacities — a cell being (gene, region, centre base), capped at that cell's
positive count — not one negative per positive. **Consequence: no positive–negative correspondence
exists or can be recovered.** Only **29.6 % (HepG2) / 30.0 % (K562)** of sites sit in a size-2 cell
where the partner is unambiguous. This invalidated the failure analysis's planned paired
`delta_score` outcome, which was replaced by within-cell concordance.

**[V] The 0/1 label** is created at `src/data/labels.py:36`, called from `src/data/pipeline.py:142`.

### 4.1 What matching removes — and what it does not

**Removed by construction:** gene identity, region type, centre nucleotide, and gross crosslink
proximity. The centre-nucleotide control confirms this: centre base alone gives AUROC **0.5001** **[D]**.

**NOT removed — and this is the project's central confound:**

| Property | Measurement | Source |
|---|---|---|
| **Sequence composition** | `match_composition: null`; the source directory is literally named `..._no_gc`. **[M] No rationale is recorded anywhere** | `rep1_report.json` |
| GC difference, positives − negatives | **+0.0377** mean over 140 experiments (range −0.0497 to +0.1166); GC-richer positives in **60 of 63** HepG2 RBPs (mean +0.045, up to +0.105), **across the whole window** | **[C]**, `motifs/enrichment.csv` |
| GC alone as a classifier | **AUROC 0.5822** on the 1.17 M test windows (max 0.765 per experiment) | **[C]** |
| Distance to the nearest other site of the same experiment | **AUROC 0.6018**; median 2,236 nt for positives vs 989 nt for negatives | **[C]** |
| Another crosslink inside the window (`xl_in_window`) | **label AUC 0.951** | **[V]** |

**[C] The matching is also lossy and region-biased.** 44.1 % of the positive quota (4,628,092 of
10.5 M) was dropped for want of a matched negative; CDS/5′UTR/3′UTR retained only 17.7 / 19.9 / 18.5 %
against intron's 72.0 %. A dataset drawn from ~75 %-intronic raw crosslinks therefore ends up
**90.3 % intronic**.

**[V]** Final class balance is **exactly 1:1**: `neg_sampled` equals the number of positives kept in
every one of the 140 experiments. (`neg_target` is a constant 75,000 and `neg_yield` is really
"positives kept / 75,000", mean 0.5592 — a misleading column name.)

## 5 · Sequence extraction and windowing

**[V]** `src/data/windows.py:73-106`. Each site becomes a window of **L = 2W + 1** nt cut from its
gene's strand-oriented **pre-mRNA** sequence (`seq_col`; introns included), with the site at index W:

```
start = min( max(pos − radius, 0), len(seq) − length )
```

- **Never padded.** Within W nt of a gene end the window is **shifted inward** to keep length L, and
  `clip_index` records where the site actually sits. **Rationale [V]:** negatives lie near gene ends
  more often than positives, so padding would hand the model the label.
- **Sites in genes shorter than L are dropped:** 0 / 0 / 0 / 2 / 4 sites at L = 101/201/401/801/1001.
- **[V] The inward shift is itself label-correlated and is stored in the data.** Shifted windows by
  label: L101 310 pos / 1,958 neg (**6.3×**); L201 870 / 3,904 (**4.5×**); L1001 9,410 / 14,555.
  Overall shifted fractions 0.19 / 0.41 / 0.85 / 1.67 / 2.05 %. `clip_index` is present in every file,
  so **a model given that column, or able to infer the shift from the data, has a label shortcut.**
- **Letters stay DNA** (A, C, G, T, N). T→U is applied only where a model needs it
  (`src/probing/` `to_alphabet`, and `src/coral_pipeline/rna_fm.py:178`).
- **N handling:** 23 / 41 / 67 / 122 / 140 windows contain N by length, **never at the centre**, and
  ~20× more often in negatives. 14 N-heavy L1001 windows made the released CORAL return no score.
- **Nesting verified [C]:** 2,000/2,000 sampled L101 windows are site-aligned substrings of their
  L1001 counterparts. The five length sets are the **same sites** at five widths.

**[V] Duplicates.** 4,208 train rows and ~210 val/test rows have identical windows within their own
split, none with conflicting labels; they were kept. **Across splits, 77,639 sequences / 166,709
sites are identical windows carrying opposite labels** — a consequence of overlapping genes.

## 6 · Splits

**[V]** `rbpkit` splits **by gene**, approximately 80/10/10, **computed independently per cell line
per RBP**. Gene ids are disjoint between splits by construction (the probing build aborts if not; 0
overlaps in 63/63 RBPs).

**Four distinct leakage channels, all measured:**

| Channel | Magnitude | Controlled? |
|---|---|---|
| Same RBP, same cell line, gene ids | **0** by construction | yes |
| Same RBP, near-duplicate windows (overlapping same-strand genes) | **2.20 %** of HepG2 test windows (11,355 of 515,370; 1,341 at the identical position; 44.6 % positives) | **yes** — removal changes mean probe AUROC by only −0.0002 to −0.0013 |
| **Cross-cell-line** | **[C] 447,984 of 697,666 test windows (64.2 %)** for the 42 dual-cell-line RBPs lie in a gene that is a *training* gene of the other cell line. Same-cell-line overlap is exactly 0 | **no** — documented upstream for one RBP only |
| **Homologous genes** | **~29.1 %** of test genes have a train homologue (`test_homolog_frac` mean 0.2895) | **no** — counted, never controlled |
| Cross-RBP, same cell line | For QKI HepG2, **96 %** of test sites have a *training* site of another HepG2 RBP within 500 nt, and 3 % are the same site | **no** — relevant only to jointly-trained models (MuSIC) |

## 7 · Quantitative dataset statistics

**[V]** Benchmark actually evaluated (eCLIP, replicate 1, test split):

| | Value |
|---|---|
| Windows (L201) | **1,170,024** (585,012 positive / 585,012 negative) |
| Windows scored by all eight CORAL runs | **1,170,006** |
| Windows (L1001) | 1,170,020 |
| RBPs | **98** |
| Experiments (RBP × cell line) | **140** (63 HepG2 + 77 K562) |
| Genes | **15,278** |
| HepG2 / K562 windows | 515,398 / 654,626 |
| Positives per experiment | 20,039 – 65,212 (mean 41,942) |
| Region mix | intron **90.3 %**, CDS 5.9 %, 3′UTR 2.8 %, 5′UTR 1.0 % |
| Source crosslink region mix (before matching) | intron 69.2 %, CDS 18.4 %, 3′UTR 8.9 %, 5′UTR 3.5 % |
| GC, positives / negatives | 0.4619 / 0.4243 |
| Mean total crosslink positions per experiment | 2,579,406 |

**[V] Linear-probing dataset** (eCLIP HepG2, replicate 1, all three splits, 63 RBPs):

| | Value |
|---|---|
| Windows | **5,190,065** (train 4,161,069 / val 513,626 / test 515,370 = 80.2 / 9.9 / 9.9 %) |
| Per RBP | 36k–98k train, 4.1k–12.9k val, 4.4k–13.2k test |
| Class balance | **exactly 50/50 in every RBP × split** — hence no class weighting anywhere |
| Windows dropped (non-ACGT) | **119** |
| Windows centred on the site | 99.6 % |

**[V] CORAL's own training folds** (for contrast — a different universe): 15 folds in three regimes
(`redundant`, `pairwise_splits_60_80`, `componentwise_splits_60_80`), each named by its random seed.
24,100–50,404 **RNA–protein pairs**, whole transcripts 15–5,999 nt, proteins ≤ 1,250 aa, from human,
mouse, rat, fly, chicken, yeast, miRBase **and PDB chains**. Only 49.7 % of fold-256 train rows are
ENST ids; 24 rows contain non-ACGT letters (F/N/X). **[C] Only 2.7–3.8 % of eCLIP test sites lie in a
gene holding a CORAL training transcript**, and that overlap is **exactly label-balanced**
(familiarity label AUC 0.500).

## 8 · What each stage preserves and loses

| Stage | Preserved | **Lost** |
|---|---|---|
| ENCODE GFF → rbpkit | nucleotide-resolution crosslink positions, read counts, gene and region annotation | — |
| rbpkit matching | gene, region, centre base, 1:1 balance | **56 % of positives** (no matched negative); **the positive↔negative correspondence**; crosslink read counts are not carried into the label |
| rbpkit → `prepare` | sequence, label, gene id, region, `clip_index` | **gene structure** (exon/intron/UTR coordinates) is dropped at step 2 and had to be re-derived from GENCODE for the failure analysis |
| windowing | the site, its local sequence context, strand orientation | **transcript identity** — there is **no transcript-level resolution anywhere in the benchmark**; splice isoforms are invisible |
| → model input | 201 (or L) nt of DNA letters | genomic coordinates, expression, mappability, conservation, structure |

**[I] Interpretive consequence.** After matching, the prediction task is: *given two windows of the
same gene, in the same region, centred on the same nucleotide, and at least 512 nt apart, say which
one was crosslinked.* That is a much harder and much narrower question than "where does this protein
bind", and almost everything an RBP's binding depends on besides local sequence — isoform, structure,
expression, co-factors, position in the transcript — has been matched away or never recorded. It is
also why a model can only win here through local sequence, and why composition differences that
survived the matching dominate what remains.

---

# Part II — Models and methods

Four largely independent threads share the same test sites.

## 9 · Thread T1 — zero-shot CORAL on eCLIP

### 9.1 Published CORAL, as implemented

**[V]** `<root>/Models/Coral/src/coral/model.py` (upstream `github.com/MarioCatalano99/Coral`,
commit `2ad656c8`).

| Component | Location | Specification |
|---|---|---|
| `CoralConfig` | `model.py:32` | `hidden_size 768`, `num_attention_heads 12`, `num_cross_layers 2`, `intermediate_size 3072`, `protein_encoder_hidden_size 640`, `num_answers 2`, attn dropout 0.0, hidden dropout 0.1 |
| RNA tower | — | DNABERT-2-117M (`zhihan1996/DNABERT-2-117M`), BPE tokenizer, 768-d |
| Protein tower | — | ESM-2 t30 150M (`facebook/esm2_t30_150M_UR50D`), 640-d |
| Protein projection | `bert.projection` | `Linear(640 → 768)`, applied once before the cross encoder |
| Cross-modality layer | `CrossModalityLayer:362` | **two separate weight sets**, `r2p_cross_attention` and `p2r_cross_attention` (genuinely bidirectional, not a shared block), then one self-attention and one FFN per modality |
| Cross encoder | `CrossModalityEncoder:476` | 2 stacked cross-modality layers |
| Pooler | `BertPooler:276-302` | masked mean-pool each modality (`mean_pooling:82`) → per-modality LayerNorm → concat to 1536 → `Linear(1536 → 768)` → `tanh` |
| Head | `cls.seq_relationship` | `Linear(768 → 2)` |
| Reverse projection | `reverse_projection` | `Linear(768 → 640)`, used only by the protein MLM head |

**Prediction task [V]:** binary **pair-level** RNA–protein interaction — one score per (whole RNA,
whole protein) pair. **It is not a per-nucleotide binding-site model.**

**Training objective [V]** (`scripts/train.py`, `model.py:617-696`): cross-entropy on the 2-way
`seq_relationship` logits **plus** masked-language-modelling loss on *both* towers, weighted by
`--mlm-scaling` (default 1.0), `mlm_probability = 0.15`.

$$\mathcal{L} \;=\; \mathcal{L}_{\mathrm{CE}}\big(\mathrm{softmax}(W_{\mathrm{cls}}\,h_{\mathrm{pool}}),\, y\big)\;+\;\lambda_{\mathrm{mlm}}\big(\mathcal{L}_{\mathrm{MLM}}^{\mathrm{RNA}} + \mathcal{L}_{\mathrm{MLM}}^{\mathrm{prot}}\big)$$

**Optimisation [V]:** AdamW, linear decay with 5 % warm-up, `autocast(cuda, bfloat16)`. Script
defaults `--epochs 10 --batch-size 4 --lr 1e-6 --lora-rank 16 --mlm-scaling 1.0 --seed 42`.

**Adaptation [V]** (`adapter_config.json`, PEFT 0.14.0): LoRA `r = 16`, `lora_alpha = 8`,
`lora_dropout = 0.0`; `target_modules` = every `Linear`/`Embedding` under `bert.protein_encoder` and
`bert.rna_encoder` (44 patterns); `modules_to_save` = `bert.cross_encoder`, `cls`, `bert.projection`,
`bert.pooler`, `reverse_projection` (48 entries). **Both pretrained trunks are LoRA-adapted and the
whole fusion stack is trained densely.** **[D]** 52.8 M trainable parameters. **[C]** 368 of 598
adapter tensors contain `protein_encoder` — the LoRA genuinely adapts the protein tower.

**Negatives in CORAL's training [V]:** **degree-corrected random re-pairing** (λ = 0.5), 1:1 with
positives.

**[V] `val.csv` is the test set** — there is no third split in CORAL's release. Every "best epoch" in
this project is therefore **selected on the same file that is reported**.

**[D] CORAL's published AUROC:** redundant 0.945 ± 0.002, pairwise 0.939 ± 0.002, **componentwise
0.72 ± 0.03**. Its accuracy/F1 threshold is, per fold, the mean of the median scores on the other four
folds — a cross-fold calibration that **none of the variants here use** (they threshold the margin at
0).

### 9.2 The released checkpoint and why it cannot be used for evaluation

**[V]** `coral-epoch-9/adapter_model.safetensors`, 202 MB, sha256 `95ca515b…082db`, byte-identical to
the Zenodo v3 release and to the colleague's copy. **[D]** trained on the degree-corrected pairs of
**redundant fold 1596 train + test combined** — 25,202 interacting + 25,202 non-interacting pairs,
10 epochs, last epoch kept, lr 5e-5, bf16. Upstream says so explicitly: *"the released weights …
serve inference, not evaluation on the released splits."*

**[C] Quantified:** **1,726 of 2,098 (82.3 %)** of componentwise fold-2161 validation positives are
pairs the released checkpoint trained on as positives. **The parity run's AUROC of 0.9578 is a
memorisation figure, and `parity.json` carries no caveat.**

### 9.3 Scoring an eCLIP window

**[V]** `src/coral_pipeline/predict.py`:

```python
model(rna_batch,
      {"attention_mask": protein_mask.expand(rows, -1)},
      output_attentions=True,
      protein_hidden_states=protein_state.unsqueeze(0).expand(rows, -1, -1))
# predict.py:249
scores["probabilities"].append(float(probabilities[row, 1].cpu()))
```

The score is **softmax P(class 1 = "interacting") over the 2-way `seq_relationship` logits, for the
window as a whole**; `prediction` is the argmax. **There is no per-nucleotide pooling and no
aggregation across positions** — the window is tokenised once, pushed through both towers,
mean-pooled, and classified. **The per-window score is the pair score with the 201-nt (or L-nt)
window standing in for the RNA.**

**[I] This is the crux of the task mismatch.** The quantity being thresholded answers "does this
protein interact with this molecule", and it is being asked to answer "is this nucleotide a crosslink
site". Mean pooling over the window additionally means the signal from one nucleotide is diluted by
the other L − 1.

**[V]** Attention profiles are a separate, descriptive output (last cross layer only, mean over the
query axis, special tokens excluded) and **do not enter the score**.

### 9.4 The frozen-encoder variants

**[V]** `src/coral_pipeline/rna_fm.py`, `train_rna_fm.py`. The encoder is frozen; a fresh
`Linear(d → 768)` projection, the 2-layer cross-modality encoder, the pooler and the classifier are
trained.

- A pair's RNA is **tiled into 1,001-nt windows with stride 500** (`tile_rna_sequence:56-88`).
- Each window gets a margin $m_w = \mathrm{logit}_1 - \mathrm{logit}_0$.
- The pair score is a normalised multiple-instance pool: $\;s = \log\sum_{w=1}^{W} e^{m_w} - \log W$.
- Loss: `binary_cross_entropy_with_logits(s, y)` — **BCE on the pooled margin**.
- Prediction: $s \ge 0$.

**[V] Important and documented nowhere:** eCLIP windows are exactly 1,001 nt, so **W = 1 and the
logsumexp pool is a no-op at evaluation time.** The multiple-instance machinery is active only during
fold training.

| | **Original CORAL** | **Frozen DNABERT-2** | **Frozen RNA-FM** | **Frozen RiNALMo-mega** |
|---|---|---|---|---|
| RNA encoder | DNABERT-2-117M, **LoRA** | DNABERT-2-117M, **frozen** | `multimolecule/rnafm`, rev `7d6e73ad`, **frozen** | RiNALMo-mega, **frozen** |
| RNA hidden size | 768 | 768 | 640 | 640 |
| Encoder max length | ≤ 512 BPE tokens | — | 1024 nt | 1022 nt |
| Protein encoder | ESM-2 t30 150M, **LoRA**, live or cached | ESM-2 t30 150M, **frozen, LoRA-merged, pre-cached** — *the identical cache for all three* | same | same |
| Trainable params | **52.8 M [D]** | **40,075,010 [C]** | **39,976,706 [C]** | **39,976,706 [C]** |
| Training fold | redundant 1596 train+val | componentwise 256 | componentwise 256 | componentwise 256 |
| Selected epoch | 9 (last) | **3** | **4** | **4** |

**[V] Training protocol, identical across the three frozen variants** (`arguments.txt`): fold
`componentwise_splits_60_80/256` (24,100 train / 3,744 val pairs; **[C]** train↔val RNA overlap 0 and
protein overlap 0), **lr 1e-5**, **10 epochs**, warm-up **5 %**, **seed 42**,
`parent_batch_size 1`, the same ESM-2 state cache. **Only the backbone and the selected epoch
differ.**

**[V] Model selection has no code.** `train_rna_fm.py` writes `epoch-<N>.pt` containing only
`{trainable_state_dict, arguments}` — **no optimizer state, so runs are not resumable.** There is
**no early stopping and no automatic best-epoch logic**: all 10 epochs are written and a human picks
the best validation epoch and names it in `conf/coral_rna_fm.yaml`'s `evaluate.checkpoint`.

**Best validation MCC [V]:** RNA-FM **0.6170 (ep 4)**, DNABERT-2 **0.5820 (ep 3)**, RiNALMo-mega
**0.5360 (ep 4)**, HydraRNA **0.5182 (ep 3)**.

### 9.5 Four threats to the frozen-variant comparison

1. **[C] The RNA-FM epoch is a validation spike.** Epoch 4's val MCC of 0.6170 is **≈4.4 sd above the
   mean of the other nine epochs** (0.4642 ± 0.0349), with **both neighbours below that mean** (0.399,
   0.431), while training loss falls smoothly. `docs/CORAL_RNA_FM_TRAINING.md` quotes it as "best
   validation" with no indication the curve is non-monotonic. **This checkpoint underpins every
   RNA-FM eCLIP score and the entire RNA-FM context experiment.**
2. **[C] The shared protein tower is contaminated with respect to the fold.** It comes from the
   released `coral-epoch-9` adapter, which had already seen **70.5 %** of fold-256's validation pairs
   as positives, **70.1 %** of its validation proteins and **55.5 %** of its validation RNAs. The
   component-wise split is clean w.r.t. the fold but **not** w.r.t. the protein encoder.
3. **[V] No run is actually seeded.** Importing `multimolecule` resets torch's global seed, so the
   recorded `seed: 42` has no effect. Known and unfixed.
4. **[V] n = 1.** One seed and one epoch choice per encoder; **no replicate of any kind exists**. The
   project states this itself: *"encoder differences are confounded with epoch choice and run-to-run
   variance."*

**[V] Also note:** the pretrained arm trained on a **different fold** (1596 train+val) than the three
frozen arms (256), so **it is not an encoder-swap control**. And `dnabert2_frozen.py` and
`rinalmo_hf.py` are not vendored — two of the four arms have **no trainable code in this repository**.
The RNA-FM artifacts under `results/coral_rna_fm/` are **byte-identical copies of the colleague's
run**: this repository trained only the HydraRNA variant.

## 10 · Thread T2 — HydraRNA CORAL variant (the one model built here)

**[V]** HydraRNA = `HydraAttRNA12`, **84,176,852 parameters**, 12 layers, hidden **1,024**, layers 6
and 12 flash-attention and the other ten bidirectional Hydra SSM, `max_positions` 10,242, **no
positional embeddings**, per-nucleotide **DNA** dictionary (20 ids, IUPAC). Pretraining **corpus**
≈46.9 Gnt **[C]**. Upstream `github.com/GuipengLi/HydraRNA`, commit `2a3f5a26`; paper Li G et al.,
*Genome Biol* 2025;26:383. Checkpoint sha256 verified.

**[C] The released checkpoint is roughly one quarter trained and was never validated.** Its own
pickle records `num_updates = 48688` against `max_update = 200000` (**24.3 %**), with
`disable_validation: True` and `best = None`. The ≈46.9 Gnt figure describes the corpus, not what the
checkpoint consumed, and no held-out quality signal for the backbone exists. **[I] This bounds every
HydraRNA result in the project** — the frozen-CORAL arm (worst of four), the context ladder and the
probes — and is a property of the published weights rather than of this project's use of them. It is
recorded in no project document.

**[V] Integration.** HydraRNA needs its own conda environment (fairseq pins `hydra-core<1.1`, the
repository uses 1.3), hence a **state-cache design**: encode once in the `coral-hydra-rna`
environment, train and score in `coral-rna-fm`. `RNAStateWriter`/`RNAStateStore`
(`src/coral_pipeline/hydra_rna.py:146-311`) write a **12.9 GB float16 memmap**, 4,664 RNAs,
6,307,956 tokens. HydraRNA is frozen; only `nn.Linear(1024 → 768)` plus the 2-layer cross-modality
encoder, pooler and classifier train = **40,271,618 parameters**. **[M] No environment lock file
exists for this environment.**

**[V] Training.** Fold 256, 10/10 epochs, **1 h 48 min on one h100**, lr 1e-5, pairwise BCE on the
pooled margin. Best val MCC **0.5182 at epoch 3**, then overfits (MCC → 0.338, val loss 0.504 → 1.026).
**Worse than RNA-FM like-for-like: macro F1 0.752 vs 0.801.** **[M] No AUROC was ever computed for
either variant on this fold.**

**[V]** HydraRNA is **not padding-invariant** (perturbation 5.16 against rms 0.911) — relevant because
the context arms vary input length.

## 11 · Thread T3 — sequence-context experiments

**Four distinct designs. They answer different questions and must not be merged.**

### (a) Window length, released CORAL, full benchmark **[V]**
The same sites at L = 101/201/401/801/1001, scored by the released checkpoint. Only the width of the
window changes.

### (b) Receptive field at fixed readout, RNA-FM, full benchmark **[V]**
`src/coral_pipeline/rna_fm_context.py`. The encoder sees 1,001 nt; the margin is read from the same
201-nt slice. `_margin:122-125` returns `logits[:,1] − logits[:,0]` in float32 on CPU.
Control arm = `window_201`.

**[V] Documented weakness:** the arms **confound receptive field with position in the input** (the
readout slice sits at 401–601 in the context arm and at 1–201 in the window arm), and **no positional
control exists**.

### (c) Receptive field, HydraRNA, gene-length-selected subsets **[V]**
Checkpoint epoch-3, control `window_201`.
- *Experiment 1 "full_length"*: **13,398 sites** — **1.15 % of all sites** — genes 1,001–10,240 nt, 98 RBPs.
- *Experiment 2 "increasing_context_100k"*: **99,960 sites** (357 positives × 140 files; that is what
  "100k" means), genes > 10,240 nt, ladder 1,001 / 4,095 / 10,239 nt.

**[V] Abandoned:** the full `increasing_context` run (inputs built, only HepG2 SND1 scored; 56.5 GPU-h
projected against a 25-h budget), and a designed-but-unimplemented fair HydraRNA-vs-RNA-FM comparison.

### (d) Encoder context in collaborator C's probe suite **[C]**
Frozen RiNALMo-giga embeddings extracted with ±5, ±10, ±50, ±500 nt and whole-sequence context;
logistic probe; layer selected on validation AUROC; paired over 45 RBPs. *(This is collaborator C's
dataset build, not this benchmark — see §14.)*

## 12 · Thread T4 — frozen-embedding linear probing

**[V]** Research question (`docs/PROBING.md:1-6`): *do frozen final-layer embeddings linearly encode
whether a nucleotide is an eCLIP crosslink site?*

**Design:** 4 encoders × {target, mean} + positional one-hot (804-d) + 4-mer frequency (256-d)
= **10 feature sets × 63 HepG2 RBPs = 630 probes**. All converged; 0 refits; 0 missing.

**[V] RBP selection.** `candidates == eligible == 63` — the `min_positives/negatives: 1` filter
excluded nobody, so "63" is simply all HepG2 eCLIP RBPs in the prepared data. Fifteen were drawn with
`default_rng(42).choice(sorted(63), 15, replace=False)` and reported **before** the other 48 were run;
the remaining 48 were split into four balanced groups of ~975k windows. This makes the 15 → 63
extension an **honest replication**, which is why both `summary/` and `summary_all63/` exist.
**[C]** They are identical on the 15 shared RBPs (max |Δ| = 0.0) because `rbp_seed = [42, CRC32(name)]`
depends only on the RBP name. **`summary_all63/` is definitive.**

**[V] "Extension" inside this study means the extension from 15 → 63 RBPs. There is no
context-length experiment in the probing study** (`grep -rn context` finds one irrelevant comment).

**[V] Encoders:**

| Encoder | Source | Dim | Layers | Params | Alphabet | Precision |
|---|---|---|---|---|---|---|
| RNA-FM | `multimolecule/rnafm` | 640 | 12 | ≈99.5 M **[C]** | T→U | fp32 |
| RiNALMo-mega | weights from collaborator A's tree | 640 | **30**, rotary | ≈148 M **[C]** | T→U | fp32 |
| HydraRNA | `HydraAttRNA12` | 1024 | 12 | ≈84 M | DNA letters | **float16** + bfloat16 retry (238 of 5.19 M windows) |
| DNABERT-2-117M | `zhihan1996/DNABERT-2-117M` | 768 | 12 | ≈117 M | DNA, **BPE** | fp32 |

**[M] Parameter counts are recorded nowhere**; those above are inferred from weight-file byte sizes.

**[V] Readouts.** `target` = the token holding the crosslinked nucleotide. `mean` = unweighted mean
over nucleotide tokens, **no CLS, no padding**.

**[V] Probe.** `LogisticRegression(penalty=l2, solver=lbfgs)` on train-fitted z-scores. C searched over
10⁻⁵…10², extendable to 10⁻⁸/10⁵, **chosen on validation AUROC** (ties → smaller C). Test scored
**once**; **no refit on train+val**; **no cross-validation, no repeats, no seeds** (deterministic).
**AUROC only — no AUPRC, accuracy or F1 anywhere in this study.** Five of 630 probes picked
C = 10³–10⁴ (all `dnabert2_target`) on a near-flat plateau.

**[V] Leakage control.** Test windows with a train window of the same RBP, chromosome and strand
centred < 201 nt away were removed and AUROC recomputed. Removal counts reproduce an independent
count for **63/63** RBPs.

**[V] Two confounds the study names itself and did not fix:** the GC shift (positives GC-richer in
60/63 RBPs, *"every probe can use this"* — `motifs/report.md`), and **~29.1 %** homologous test genes.
**[C] Two more, unnamed:** DNABERT-2's BPE `target` token spans a mean of **5.74 nt** (median 6,
max 32) against exactly 1 nt for the RNA models — a tokenisation confound for the cleanest negative
result in the study, with the data to test it on disk and never analysed; and **there is no
untrained/randomly-initialised encoder control**, which is the strongest missing control in the whole
project.

**[V] One documentation bug:** the config says a balance-violating split *"stops the pipeline"*; it
only prints a warning. Four splits were flagged and used (DKC1, CSTF2T, HNRNPA1, SRSF9 test); cause
(3 non-ACGT removals unbalancing large matching cells) and effect are both negligible.

## 13 · Thread T5 — MuSIC

**[V] MuSIC is not in this repository.** Upstream `github.com/GALE1228/MuSIC_pretrain`, **[M] no
commit recorded**, vendored and retrained from scratch by collaborator B in their own tree.

**[V] Architecture:** RiNALMo-giga RNA encoder + RNA secondary structure (RNAfold) + ProtT5 protein
embeddings, **13.5 M parameters**, `pretrain_rna_model: RiNALMo`, seed 0. Two readouts: **`gpool`**
(global pooling over the window) and **`centre`** (the centre nucleotide).

**[V] Trained jointly over all 63 HepG2 RBPs** on *this project's own* 201-nt windows, inheriting the
gene-grouped ~80/10/10 split rather than recreating it. The CLIP `test` split was converted to
`heldout.fa` and scored **once**, so the held-out numbers are comparable with CORAL's.

**[V] ProtT5 input:** ProtT5-XL-UniRef50, encoder-only, float32, **per-residue (L_P, 1024)**, 111
files, 229 MB, U/Z/O/B→X, `</s>` dropped — exactly MuSIC's own `RBP_embedding.py` recipe. Produced in
**4 min 11 s on one rtx4090** (job 24351654). **[V] All ProtT5 code lives on an unmerged remote
branch, `*/prott5-embedding`** (collaborator B's; 8 commits, tip 2026-12-03): `src/embedding/prott5.py`,
`conf/embedding/prott5.yaml`, `tests/test_embedding.py`, `scripts/slurm/embed_prott5.sbatch`,
`scripts/peek_prott5.py`. **On the shipped branch there is no `protein_prott5_dir` and no
transformers/sentencepiece in `pixi.toml`, so the ProtT5 run is unreproducible from the release.**

**[V] Run progression.** `joint63` (val 0.6462) → `joint63_finetune` gpool (**test 0.6809**) →
`joint63_gpool` (val 0.7048) → `joint63_centre` (**test 0.7631**, 515,398 windows, 63/63 RBPs) →
`joint63_centre_20k` (val 0.7707, finished 2026-12-15 16:30, **never scored on test**).

**[V] The decisive negative control** — MuSIC's own `shuffled()` identity control: permuting protein
embeddings between RBPs gives **0.76358** against **0.76307** real at the centre readout; the control
is *better* for 31 of 63 RBPs and medians are identical to four decimals. At the gpool readout the
real embeddings do help (+0.0165).

**[V] A real split-leakage bug was found and fixed** during this work: AGGF1 had 831/910/130 shared
genes and 42 of 63 HepG2 RBPs were affected; `--cell-line HepG2` is now the default.
**[M] Unexplained:** HANDOFF quotes 872,088 test windows; 515,398 were actually scored.

## 14 · Thread T6 — collaborator C's rbpkit probe suite

**[V]** A fourth, largely separate body of work in collaborator C's tree
(`rbpkit/datasets/`), on **its own dataset builds**, discovered by this audit and absent from the
project's own documentation and from the prior handover's consolidated table.

**[V] Scope:** 212,887 metric rows; **137 RBPs**; 4 studies (`rbpkit_probes`, `allRegions150k`,
`RBP_clustered`, `RBP_iCLIP_ErnieRNA`); 6 dataset builds (`eCLIP`, `eCLIP_HepG2`, `iCLIP`,
`iCLIP_no-peaks`, `allRegions_150k`, `RBP_repo_clustered`); 5 encoders (**ErnieRNA**, RiNALMo
**micro/base/giga**, and a **`confounders`** feature-only model); 3 probe families (**logistic, MLP,
XGBoost**); 11 context settings (±5, ±10, ±15, ±50, ±100, ±500, whole sequence); **masked and unmasked
site variants**; all 33 RiNALMo-giga layers; 10 metrics including **ECE, adaptive ECE and NLL** —
calibration measures that appear nowhere else in the project.

**[V] Because it is a different dataset build, its absolute numbers are not comparable with this
benchmark's.** Its *internal* contrasts are informative, and two matter:

**[C] Context (paired, 45 RBPs, RiNALMo-giga, logistic, layer chosen on validation):**

| Context | Mean test AUROC |
|---|---|
| ±5 nt | 0.6694 |
| ±10 nt | 0.7136 |
| ±50 nt | 0.7485 |
| ±500 nt | 0.7623 |
| whole | 0.7619 |

`all − 5` = **+0.0925 [+0.0817, +0.1032]**, better in **45/45**, Wilcoxon p = 5.7e-14; monotone and
significant at every step to 500 nt, flat beyond (`all − 500` = −0.0004, p = 0.21). Robust to three
layer-selection rules (validation-selected, best-on-test, fixed layer 32).

**[C] Layer profile:** test AUROC rises monotonically from layer 0 (0.674) to layers 16–17 (0.730) and
is flat thereafter. **Every experiment in *this* repository used the final layer only, and no other
layer was ever tested.**

**[V] The `confounders` runs are a sequence-only control, and they matter.** On two RBPs
(eCLIP TIA1, iCLIP TIAL1) the identical probe pipeline was run on hand-made feature sets instead of
LM embeddings. `onehot50nt + kmer1-4_512nt` reaches **0.7877 / 0.8069** against the best frozen
RiNALMo-giga probe's **0.7817 / 0.8073** — the control **matches or beats** a 1280-dimensional frozen
language model — while the annotation/positional features alone sit near chance (**0.5515 / 0.5380**).
**This is an independent replication of §12's central contrast, by a different person on a different
dataset build, and the only place in the project where one-hot was *combined* with k-mers rather than
compared against them. n = 2, so it bounds generalisation rather than settling it.**

---

# Part III — Evaluation

## 15 · Metrics and their definitions

**[V]** AUROC is computed as the Mann–Whitney statistic with average ranks for ties:

$$\mathrm{AUROC} \;=\; \frac{\displaystyle\sum_{i:\,y_i=1} r_i \;-\; \frac{n_1(n_1+1)}{2}}{n_1\,n_0}$$

AUPRC is average precision. Accuracy, balanced accuracy, macro-F1, precision and recall are computed
**at a fixed threshold of 0.5** (equivalently margin ≥ 0). **[M] No validation-selected threshold
exists anywhere** — which is why macro-F1 (0.41) looks much worse than AUROC (0.48) for the CORAL
arms: a protein-dependent score offset shifts the operating point per RBP without changing the
ranking.

## 16 · The aggregation convention — state it or be misread

**[V] Two conventions are in use in the project, and they differ.**

1. **Convention 1 (the project's headline, and this audit's default):** AUROC per **(RBP × cell
   line)** → unweighted mean over that RBP's cell lines → **unweighted mean over the 98 RBPs**, with a
   t-interval over RBPs. Each RBP counts once.
2. **Convention 2:** unweighted mean over the **140 experiments**. RBPs assayed in both cell lines
   count twice.

**[C]** The two differ by ≤ 0.004. **[V]** The prior handover's consolidated table contains the eight
main runs **twice** under the two conventions (98 vs 99 distinct `rbp` values), differing in the
4th–5th decimal; **averaging across both double-counts.** `RESULTS_MASTER.csv` keeps both and labels
the `condition` so the duplication is visible.

**[V]** Pooled (micro) metrics also exist in `failure_analysis/baseline/`. They are *not*
interchangeable with the macro numbers: pooling across RBPs lets per-protein score offsets dominate.

## 17 · Statistical methods actually used

**[V]** In `src/failure_analysis/`:
- **Gene-level Poisson bootstrap**, 1,000 replicates, **seed 20261212**, with **one shared gene-weight
  matrix** across all runs so that contrasts are paired. Genes are the resampling unit because sites
  within a gene are not independent.
- **Percentile and t intervals**; Wald p-values; **Benjamini–Hochberg FDR**.
- **Random-effects heterogeneity**: τ and I².
- **Two-way cluster-robust covariance** (Cameron–Gelbach–Miller 2011), clustering on gene and RBP.
- **Grouped cross-validation** by gene and by RBP; permutation tests; η²; shallow decision trees.
- **Within-cell concordance** in place of paired `delta_score`, because the sampler makes pairing
  unrecoverable.

**[V]** In the probing study: 95 % t-intervals over RBPs, **Holm correction** across the contrast
family, and a variance decomposition (**[C]** RBP 82.35 %, feature set 12.93 %, residual 4.73 %).

**[V]** In the context experiments: gene-clustered bootstrap `weighted_auroc`, paired bootstraps,
coverage and fingerprint checks that the same sites are scored in every arm.

**[I] Assessment.** The statistical machinery is genuinely rigorous — gene-level clustering, a shared
bootstrap weight matrix for paired contrasts, FDR control and random-effects heterogeneity are more
than most papers in this area do. **The weaknesses are not statistical but in design and provenance:**
n = 1 seed, epoch selection on the reported split, an unmatched composition confound, and results
whose artifacts no longer exist.

## 18 · Comparability of conditions

**[C]** **1,170,006 of 1,170,024 sites (99.9985 %) are scored by all eight CORAL runs**; only 18 sites
differ (14 negatives absent from `pretrained_dnabert2_l1001`, 2 windows, rounding). **Restricting
every comparison to the intersection changes each mean AUROC by < 0.0001**, so the eight-arm
comparison is sound.

**Not comparable, and labelled as such in `RESULTS_MASTER.csv`:**
- The **HydraRNA context arms**, which use gene-length-selected subsets (1.15 % and 8.5 % of sites).
- The **probing** results (63 HepG2 RBPs, all three splits, 201 nt only) against the **zero-shot**
  results (98 RBPs, test split, five lengths).
- **MuSIC** (63 HepG2 RBPs, trained on this data) against the zero-shot arms (98 RBPs, never trained
  on it) — the comparison is still meaningful, but it is trained-vs-transferred, not model-vs-model.
- **Collaborator C's probe suite** (its own dataset builds) against anything here.
- **CORAL's published numbers** (pair-level, its own benchmark) against any eCLIP number.

## 19 · Computational cost

**[C]** From `sacct` for the author's account, 2026-11-30 → 2026-12-15: **2,688 jobs, 85.5 wall-hours,
275.9 CPU core-hours, 36.2 GPU-hours.** Including the colleague's training runs, the CORAL thread
accounts for ≈**61 GPU-hours**, almost all on a single rtx4090.

| Family | Cost |
|---|---|
| Frozen RiNALMo-mega training | 18.6 GPU-h (34 % of the colleague's spend, the worst-performing variant; **half of it a duplicate concurrent submission**) |
| Frozen RNA-FM training | 5.5 GPU-h |
| Frozen DNABERT-2 training | 2.2 GPU-h (after 3 failures) |
| HydraRNA CORAL training | 1 h 48 min on one h100 |
| HydraRNA context arrays | 12.04 GPU-h (array 24940365 = **140/140 COMPLETED**, 8.64 GPU-h, 1.53 Gnt encoded, peak 4.3 GiB) |
| RNA-FM context arrays | 10.5 GPU-h |
| Linear probing — embedding | ≈**12.4 GPU-h** on rtx4090 (20 productive jobs + 4 debug; DNABERT-2 ~2,000 win/s, RNA-FM and HydraRNA ~500, RiNALMo ~240) |
| Linear probing — 630 probes | **7.37 CPU-h** (5,056 logistic fits, median 34 s/probe) |
| Failure analysis P1–P5 | ≈1,300 array tasks, ~50 CPU-h, no GPU |
| ProtT5 embedding | 4 min 11 s on one rtx4090 |

**[V] Storage:** CORAL 179 GB, `clip_processed` 86 GB, predictions 41 GB, results 6.6 GB; ~122 GB of
probe embeddings and 627 GB + 1.2 TB of MuSIC caches on scratch, **purged 30 days after creation**.

**[V] Failures, all diagnosed and fixed:** 57 of the `rrb-failure-features` array tasks failed with
`KeyError: 'motif_site_max'` (`features.py:432`) — exactly the 57 of 98 RBPs with no MEME motif; fixed
with a NaN fill at `features.py:144` and rerun to 98/98. One combine job died on a colour-map
`KeyError` (`figures.py:516`). HydraRNA produced NaN in float16 (fixed by a bfloat16 fallback), hit an
OOM at batch 64 (reduced to 32), and needed `safe_globals` for torch 2.3.

## 20 · Reproducibility verdict, by thread

| Thread | Could an outsider rerun it? | Specific blockers |
|---|---|---|
| **Dataset** | **No** | `rbpkit` source is public, but `git_commit: null` in all 299 reports and the building copy has no `.git` — the build cannot be identified |
| **T1 zero-shot CORAL** | **Partly** | Only `pretrained_dnabert2` has in-repo code, validated on **one RBP** (QKI, bit-identical). `dnabert2_frozen.py` and `rinalmo_hf.py` are not vendored. `predict_window_attention_profiles.py` is **truncated and exits 0 doing nothing** |
| **T2 HydraRNA** | **Partly** | Code present and complete, but **no environment lock file** exists for the HydraRNA env |
| **T3 context** | **Partly** | Code present; the HydraRNA full `increasing_context` run was abandoned |
| **T4 probing** | **Yes, with caveats** | Train/val windows live in collaborator B's tree and RiNALMo weights in collaborator A's — hashes checked, durability not guaranteed. `motif_predictability.ipynb` has **zero saved outputs** (this audit reproduced all of its conclusions exactly) |
| **T5 MuSIC** | **No** | Not in the repository; upstream commit unrecorded; ProtT5 code only on an unmerged branch; dependencies undeclared |
| **T6 collaborator C's probes** | **No** | Another person's trees, no versioning |
| **Supervised baselines** | **No** | Code not in the repository; job logs gone; see `MISSING_INFORMATION.md` §1.1 |
| **Composition-balanced re-evaluation** | **No, but recomputable** | Scripts deleted; **inputs all on disk** and the method fully documented |

**[V] The provenance problem that affects everything.** Every job log from the HydraRNA, context,
probing and failure-analysis runs records `commit=98a52ad`. That commit **did not contain the code
that ran** — those trees were untracked until 2026-12-15, and the cleanup commits do not repair the
provenance. **The commit hash in the logs does not identify the code.**

**[V] Environment.** `conda activate rna-rbp-benchmark`, which `CLAUDE.md` and `README.md` both
instruct the reader to run, **fails — the environment does not exist**. Everything ran under pixi
(`.pixi/envs/default`) or per-model conda envs (`coral`, `coral-rna-fm`, `coral-hydra-rna`): six or
seven environments across four Python versions. `environment.yml` is dead; `pixi.toml`'s `gpu`
environment was never created. `transformers`, `peft`, `multimolecule`, `scipy`, `PyYAML` and
`fairseq` are declared in **no** environment file. **`scripts/slurm/smoke_test.sbatch` — the one
prescribed health check — cannot pass**: it activates the ghost environment and imports a deleted
`src.evaluation`. `docs/WEIGHTS.md`, `scripts/download_trained_weights.sh` and
`docs/REPRODUCIBILITY.md` are cited by `CLAUDE.md` and `.gitignore` and **do not exist**.

**[V] Good pinning, where it exists:** CORAL fork `2ad656c8`, HydraRNA `2a3f5a26`, RNA-FM snapshot
`7d6e73ad`, the LoRA adapter's SHA-256 and `coral_commit` recorded per run, and the RepeatMasker table
carrying its generating command and 2022-10-19 date. **Unpinned:** rbpkit (no URL, no revision),
ESM-2, ProtT5, MuSIC, and RiNALMo weights that live in a colleague's personal Hugging Face cache.

## 21 · Differences from the original published methodologies

| Original | What was done here | Consequence |
|---|---|---|
| **CORAL**: pair-level interaction over whole RNAs (15–5,999 nt), multi-species, PDB-heavy | Scored 201–1,001-nt intronic human pre-mRNA excerpts as if each were a whole RNA | The score answers a different question; **[I]** the leading explanation for the failure |
| **CORAL**: threshold = mean of the median scores on the other four folds | Margin thresholded at 0 | Accuracy/F1 are not comparable with the paper's |
| **CORAL**: both trunks LoRA-adapted, 52.8 M trainable | Frozen variants train only a fresh projection + cross encoder + pooler + classifier (≈40 M) | Not an ablation of CORAL; a different model sharing its fusion stack |
| **CORAL**: published on `val.csv`, which is also its only evaluation split | Same split used for epoch selection **and** reporting | Optimistic by an unmeasured amount; acute for RNA-FM (§9.5) |
| **MuSIC**: upstream recipe | Retrained from scratch on this project's windows and splits; `centre` readout added | **[V]** Upstream recipe reproduced at mean 0.6615 with one RBP below 0.5; the `centre` variant (0.7631) is this project's own |
| **RNA-FM / RiNALMo / HydraRNA**: published as general RNA encoders | Used frozen, final layer only | **[C]** The final layer is **not** the best layer (§14); no other layer was tested |
| **DNABERT-2**: BPE tokenizer | Used as a per-site encoder with a "target token" | **[C]** That token spans a mean of 5.74 nt, not 1 — an uncontrolled confound in the one clean negative result of the probing study |
