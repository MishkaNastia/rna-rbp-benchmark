# Why pretrained CORAL is non-discriminative on our eCLIP crosslink windows

**A read-only diagnostic investigation**

- Date: 2026-12-10
- Subject: pretrained CORAL (Zenodo weights v3, `coral-epoch-9`) scored on 1,170,024 eCLIP 201-nt
  windows (98 RBPs, HepG2 + K562, replicate 1, `test` split) built with rbpkit.
- Observed failure: macro-RBP ROC-AUC 0.4821, macro-F1 0.4118.
- Investigation mode: **strictly read-only**. No file in
  `/storage/research/dbmr_luisierlab/projects/rna_benchmark` or in
  `/storage/research/dbmr_luisierlab/temp/aganshof/rna-rbp-benchmark` was created, modified or
  deleted except this report. No training or large-scale inference job was launched. All numerical
  work was done in short SLURM jobs that printed to stdout and wrote nothing to disk; the exact
  commands are in [Appendix A](#appendix-a--reproducible-commands).

---

## Evidence grades used throughout

Every factual statement in this report carries one of the following tags. Please do not read an
untagged sentence as a result.

| Tag | Meaning |
|---|---|
| **[M]** | **Measured in this investigation.** Computed by me from existing data/checkpoints during this audit. The command is in Appendix A. |
| **[R]** | **Read from an existing result file** produced by the project before this audit (path given). |
| **[C]** | **Observed in code or configuration.** A statement about what the source does, with file and line. |
| **[D]** | **Documented** by the CORAL paper, README or Zenodo record (i.e. an external claim, not verified by me). |
| **[H]** | **Hypothesis.** Not tested here. |
| **[P]** | **Proposed experiment.** Not executed. |

Issue classifications used in the summary tables are the five the brief asked for: *Confirmed
implementation bug*, *Confirmed dataset issue*, *Supported scientific explanation*, *Unsupported
hypothesis*, *Unresolved due to missing information*.

---

## Table of contents

1. [Executive summary](#1--executive-summary)
2. [Overview of our existing CORAL inference pipeline](#2--overview-of-our-existing-coral-inference-pipeline)
3. [Comparison with the official CORAL implementation](#3--comparison-with-the-official-coral-implementation)
4. [Checkpoint and LoRA verification](#4--checkpoint-and-lora-verification)
5. [RNA and protein embedding verification](#5--rna-and-protein-embedding-verification)
6. [Data preparation and label audit](#6--data-preparation-and-label-audit)
7. [Negative sampling analysis](#7--negative-sampling-analysis)
8. [Prediction distribution analysis](#8--prediction-distribution-analysis)
9. [Original CORAL training dataset analysis](#9--original-coral-training-dataset-analysis)
10. [RNA and protein sequence-length distribution analysis](#10--rna-and-protein-sequence-length-distribution-analysis)
11. [Potential distribution shifts](#11--potential-distribution-shifts)
12. [Potential shortcut learning](#12--potential-shortcut-learning)
13. [Architectural limitations](#13--architectural-limitations)
14. [Training objective versus evaluation objective mismatch](#14--training-objective-versus-evaluation-objective-mismatch)
15. [Proposed diagnostic experiments and their expected interpretations](#15--proposed-diagnostic-experiments-and-their-expected-interpretations)
16. [Ranked hypotheses explaining the observed failure](#16--ranked-hypotheses-explaining-the-observed-failure)
17. [Recommended next steps](#17--recommended-next-steps)
18. [Remaining uncertainties and blockers](#18--remaining-uncertainties-and-blockers)
- [Appendix A — reproducible commands](#appendix-a--reproducible-commands)
- [Appendix B — full per-RBP results table](#appendix-b--full-per-rbp-results-table)

---

## 1 · Executive summary

### 1.1 The headline number is real, and it is slightly *below* chance

**[M]** Recomputing every metric from the 98 saved per-RBP prediction tables reproduces the stored
report exactly: pooled ROC-AUC **0.48743**, macro-RBP ROC-AUC **0.48212**, macro-F1 **0.41180**. The
failure is not a reporting artefact. More informatively, the deviation from 0.5 is *systematic and
negative*: ROC-AUC is below 0.5 in **72 of 98** RBPs, and for **60 of 98** the project's own
gene-cluster bootstrap 95% CI lies entirely below 0.5 **[R]**. Only 14 RBPs are significantly above
chance, the best being PTBP1 (0.581) and EWSR1 (0.574).

A model that had merely learned nothing would sit at 0.500 symmetrically. A model whose ranking is
reproducibly *inverted* in three quarters of RBPs is responding to something in the data that is
anti-correlated with our label.

### 1.2 The inference implementation is not the cause

Five independent checks, all **[M]**, close off the implementation-bug hypothesis:

| Check | Result |
|---|---|
| Checkpoint identity | `adapter_model.safetensors` sha256 `95ca515b…082db`; directory hash matches the Zenodo **v3** record cited in the repo README. Not v1 (wrong architecture) or v2 (preprint model). |
| Weights are trained | 231 LoRA B matrices have non-zero Frobenius norm (median 2.78 RNA / 1.82 protein); the only zero blocks are the two unused HF poolers and `contact_head`. |
| Stored predictions reproduce | Re-scoring 600 windows × 8 RBPs on a fresh GPU reproduces the saved probabilities to **max 6.2 × 10⁻⁶**. |
| Batch invariance | The same window scored at batch size 1, 7 and 32 (so with different padding) differs by **≤ 5.2 × 10⁻⁵** in logit. |
| Cached vs fresh protein tower | PTBP1 scored with the cached LoRA-ESM-2 states vs a fresh forward pass through the merged protein encoder: **max |Δlogit| = 1.9 × 10⁻⁶**. |

Additionally, the prediction files are **row-for-row aligned** with their source parquet on
`site_id`, `label` and `seq` for all 98 RBPs **[M]**, and the inference code is mathematically
identical to the official repository (§3).

### 1.3 The windows themselves are correct

**[M]** 1,274 randomly chosen windows (13 per RBP, both classes, including deliberately
boundary-shifted ones) were reconstructed independently from `GRCh38.p14.genome.fa` using only
`chrom/start/strand/clip_index`: **1,274 / 1,274 exact string matches**, 694 on `+` and 580 on `−`
(so reverse-complementation is right). The same test passes 120/120 at each of L101, L401, L801 and
L1001. Positive coordinates match the raw eCLIP GFF **100%** under the 0-based→1-based convention
(`start_col + 1`), where an off-by-one would have matched only 6.9%. Labels equal `is_crosslinked`
in every file. Coordinates, strands, labels and sequences are all sound.

### 1.4 What is actually wrong: CORAL cannot see the RNA, and our task asks only about the RNA

Three measurements, taken together, are the core finding.

**(a) CORAL's score is mostly a property of the protein, not of the window.** Variance
decomposition of the 1,170,024 logits **[M]**: η²(RBP) = **0.413**, η²(gene) = 0.065. For 6,024
window sequences that happen to be scored against more than one RBP, the spread of logits *across
proteins for the same sequence* (SD 1.476) is almost as large as the spread *between sequences*
(SD 1.745) **[M]**.

**(b) CORAL's discrimination does not depend on nucleotide order.** On a matched 600-site subset of
8 RBPs **[M]**: original ROC-AUC 0.518 → **mononucleotide-shuffled 0.504**, **dinucleotide-shuffled
(Altschul–Erickson) 0.513**, **reversed 0.495**. Shuffling moves the absolute scores a lot
(mean logit shift −2.2 for mononucleotide shuffling; Spearman to the original only 0.06–0.17), but
it removes essentially none of the (already negligible) ranking ability.

**(c) Substituting the wrong protein does not hurt and often helps.** An 8×8 protein-swap matrix on
fixed window sets **[M]**: mean ROC-AUC on the diagonal (correct protein) **0.519**, mean
off-diagonal (wrong protein) **0.529**. The correct protein gives the best ROC-AUC in only **1 of
8** rows. Scoring every set against LIN28B yields a column mean of 0.572 — better than every
protein's own score.

Meanwhile our evaluation design deliberately removes the one axis CORAL does model. rbpkit matches
each positive to a negative **in the same gene, the same region type and with the same centre
base** **[C]**, and the per-gene paired ROC-AUC is **0.4850** **[M]**. CORAL was trained to answer
"does protein *p* bind RNA molecule *r*?"; we are asking "which nucleotide *inside one molecule* is
crosslinked?". The molecule-level signal is held constant by construction, so a molecule-level
classifier is left with nothing but a protein-dependent offset.

### 1.5 The information is there — CORAL just does not extract it

**[M]** On exactly the same windows and labels, per-RBP logistic regression with 5-fold
`GroupKFold` by gene (so no window from a gene is in both train and test):

| Features | Mean per-RBP ROC-AUC | Beats CORAL in |
|---|---|---|
| CORAL (pretrained, zero-shot) | **0.4821** | — |
| GC fraction (1 feature) | 0.5900 | 97/98 |
| Mononucleotide composition (4) | 0.6479 | 98/98 |
| 3-mer frequencies (64) | 0.6820 | 98/98 |
| 4-mer frequencies (256) | 0.6803 | 98/98 |
| **Positional one-hot (201 × 4)** | **0.7089** | **98/98** |
| Centre nucleotide only (4) | 0.5001 | 73/98 |

A 1-feature GC model beats CORAL by +0.108 on average; positional one-hot beats it by +0.227 and
reaches 0.866 (HNRNPM). The labels and sequences carry abundant learnable signal. The centre
nucleotide alone is exactly uninformative (0.5001), confirming that rbpkit's centre-base matching
works as intended.

Notably, CORAL does not even exploit the dataset's own easiest shortcut: GC fraction separates the
classes at ROC-AUC 0.581 unsupervised, yet the pooled Spearman correlation between CORAL's logit and
GC is only **+0.019**, and stratifying inside GC quintiles barely changes CORAL's score
(0.4821 → 0.4761) **[M]**.

### 1.6 Our negative definition is a second, independent problem

**[M, C]** rbpkit's negatives are positions ≥ 513 nt from *every* raw crosslink of that RBP in both
replicates (verified for PTBP1 HepG2: nearest raw site min 513 nt, median 768 nt, 0% within the
window). The practical consequences:

- Proposed subsets **B** ("no crosslink anywhere in the window") and **C** ("no overlapping peak")
  are *already* satisfied by every negative, for same-cell-line raw sites. Those re-evaluations
  would return the current numbers.
- But the contrast is not "bound vs unbound", it is **"inside a crosslink cluster" vs "in a read
  desert"**: 81.5% of PTBP1 HepG2 positives have ≥ 1 *other* crosslink within ±100 nt (median 3,
  mean 10.2), while negatives have zero by construction.
- The negatives are *not* biologically unbound. **8.9–22.9%** of negative windows contain a
  crosslink for the **same RBP in the other cell line** (PTBP1 HepG2 negatives: 8.9%; PTBP1 K562
  negatives: 22.9%) **[M]**.
- Negatives are depleted of, but not free from, general CLIP coverage: 58–80% of negative windows
  contain a crosslink of *some other* RBP, vs 86–96% of positive windows **[M]**. So a residual
  expression/mappability gradient between the classes is real and is a plausible source of the
  easy composition signal the supervised baselines exploit.
- Positives are mostly single-read: 94.1% of PTBP1 HepG2 test positives have crosslink count 1
  **[M]**; 92.8% of all rep-1 sites have count 1.

### 1.7 Bottom line

The ~0.5 result is **not a bug**. It is the expected behaviour of a pair-level, molecule-level
interaction classifier that (i) is largely insensitive to local RNA sequence, and (ii) is being
evaluated on a within-molecule, nucleotide-level discrimination in which all molecule-level
information has been deliberately matched away, on windows whose length and biotype (201-nt
intronic pre-mRNA fragments) are almost certainly outside its training distribution.

No experiment in this report is a substitute for the one still-blocked check: **reproducing CORAL's
published ~0.94 AUC on its own benchmark fold with our code**. That requires downloading the Zenodo
benchmark archive, which the read-only constraint excluded (§9.2, §18).

---

## 2 · Overview of our existing CORAL inference pipeline

### 2.1 Stage map

```
eCLIP GFF (raw crosslink sites, per RBP × cell line × replicate)
  /storage/research/dbmr_luisierlab/group/genomics/CLIP_for_raphaelle/hg38/eCLIP/{HepG2,K652}/
      │   rbpkit: positives + matched negatives, split by gene 80/10/10
      ▼
  /storage/research/dbmr_luisierlab/projects/rna_benchmark/clip_processed/eCLIP_<cell>/<RBP>/
      rep{1,2}_{train,val,test}.parquet  +  rep{1,2}_report.json
      │   window extraction (aganshof repo, src/data/windows.py)
      ▼
  /storage/research/dbmr_luisierlab/projects/rna_benchmark/sequences/L201/<RBP>/test.parquet
      98 RBP directories · 1,170,024 rows · 585,012 pos / 585,012 neg
      │   CORAL inference (scripts/predict_window_attention_profiles.py)
      ▼
  .../CORAL/results/eclip_l201_test_attention_profiles/<RBP>/part-*.parquet   (~30 GB)
      interaction_probability, prediction, attention profiles
      │   metrics (scripts/analyze_attention_profile_classification.py)
      ▼
  .../CORAL/results/eclip_l201_test_classification_metrics/{metrics.csv,report.md}
      │   attention localisation (scripts/analyze_attention_site_localization.py)
      ▼
  .../CORAL/results/eclip_l201_attention_localization/{metrics.csv,README.md,*.png}
```

### 2.2 Key files, with the lines that matter

CORAL code root: `/storage/research/dbmr_luisierlab/temp/the collaborator/code/CS-433-RNA-LM/coral/`

| File | Lines | Role |
|---|---|---|
| `scripts/predict_window_attention_profiles.py` | 100–107 | `load_model`: `CoralPretraining(config)` → `PeftModel.from_pretrained(..., args.weights).merge_and_unload()` → `.to(device).eval()`. **[C]** |
| " | 235 | `parquet.iter_batches(batch_size=args.rows_per_shard)` — shards of 512 rows. |
| " | 252–254 | RNA tokenisation: `rna_tokenizer(sequences[start:end], padding=True, return_tensors="pt", return_special_tokens_mask=True)`. No U→T, no uppercasing (both unnecessary, §5.2). |
| " | 260–264 | Forward call with `output_attentions=True` and pre-computed `protein_hidden_states`. |
| " | 279 | `probabilities.append(float(probabilities_batch[row, 1].cpu()))` — index 1 = "interacting". |
| " | 216 | Run metadata records `"dtype": "float32"`. |
| `src/coral/model.py` | 82–100 | `mean_pooling` over the attention mask. |
| " | 121–193 | `BertAttention`: masks key columns by the context mask and query rows by the input mask, softmax, then `nan_to_num` (comment at 161–162 explains this is load-bearing). |
| " | 276–302 | `BertPooler`: masked mean pool per modality → per-modality `LayerNorm` → concat (1536) → dense(768) → tanh. |
| " | 537–626 | `Coral.forward`: RNA encoder at 600, `self.projection` (640→768) at 605. |
| " | 659–744 | `CoralPretraining.forward`: `match_probabilities = self.softmax(cross_relationship_score)` at 729; optional `logit_margin = score[:,1] − score[:,0]` at 738. |
| `src/coral/data.py` | 28 | `RNA_ALPHABET = frozenset("ACGT")` (only enforced on the all-vs-all path). |
| `src/coral/inference.py` | 489–674 | `predict_interactions`; batch→row alignment via `start_idx = batch_idx * batch_size`. |
| `scripts/analyze_attention_profile_classification.py` | — | Metrics: `roc_auc_score` on continuous probabilities; threshold 0.5 for accuracy/F1; gene-cluster bootstrap CIs. **[C]** |
| `checkpoints/coral-epoch-9/` | — | Released LoRA adapter (`adapter_config.json`, `adapter_model.safetensors`, `config.json`, `README.md`). |
| `DNABERT-2-117M/bert_layers.py` | 135, 163 | flash-attn import fails → PyTorch attention path; float32 always takes that path. |

Job scripts (all under `jobs/`): `coral_eclip_attention_profiles.sbatch` (array 0–97%3, rtx4090,
`--batch-size 4`, `--rows-per-shard 512`), `coral_eclip_classification_metrics.sbatch` (threshold
0.5, 1000 bootstrap replicates), `coral_eclip_attention_localization.sbatch`,
`cache_all_rbp_finetuned_esm2.sbatch`.

Environment: `/storage/research/dbmr_luisierlab/temp/the collaborator/code/CS-433-RNA-LM/.conda/envs/coral`
(Python 3.10, torch 2.6.0, transformers 4.57.3, peft 0.18.0, tokenizers 0.22.1; **no** `flash_attn`).

### 2.3 Inference configuration as actually run

**[C, R]** From the sbatch script and the run metadata written into each output directory:

| Setting | Value |
|---|---|
| Checkpoint | `checkpoints/coral-epoch-9` (Zenodo weights v3) |
| RNA encoder | local `DNABERT-2-117M` clone, `trust_remote_code=True` |
| Protein encoder | `facebook/esm2_t30_150M_UR50D` (640-dim, 30 layers) |
| Protein states | pre-computed and cached (`coral_finetuned_esm2_states.pt`), adapter `coral-epoch-9`, unprojected, `truncation=False` |
| Precision | float32; `output_attentions=True`; `model.eval()`; `torch.inference_mode()` |
| Batch size | 4 RNA windows per forward pass (one protein per job) |
| Device | 1 × RTX 4090 per array task, 98 tasks |
| Output | `interaction_probability` (float32), `prediction` (int8), attention profiles |

---

## 3 · Comparison with the official CORAL implementation

### 3.1 Provenance of the local code

**[M]** The local `coral/` tree has no `.git` directory, so I compared it against the upstream
repository (`https://github.com/MarioCatalano99/Coral.git`, as cited in `README.md:100`) at its HEAD
(commit `2ad656c`, 23 Nov 2026). Result: **the model, data-collation and inference modules are
identical**; the local tree adds the protein-embedding cache path and
`scripts/predict_window_attention_profiles.py`, which are additive and do not alter the math.

### 3.2 Point-by-point audit

Every row below was checked against the official source. "Match" means the local code performs the
same mathematical operation on the same inputs.

| # | Item asked about | Official behaviour **[D/C]** | Ours **[C/M]** | Verdict |
|---|---|---|---|---|
| 1 | ESM-2 version | ESM-2 t30 150M, 640-dim | `facebook/esm2_t30_150M_UR50D`, 640-dim (cache JSON records `hidden 640`) | **Match** |
| 2 | ESM-2 weight source | training `config.json` records `fredzzp/esm2_t30_150M_UR50D` (FAESM fork) | we load `facebook/...` | **Match in weights** — spot-checked tensors are **bit-identical** (max abs diff 0.0) **[M]**. Only the attention kernel differs (flash/bf16 in training vs eager/fp32 here). |
| 3 | DNABERT-2 version & tokenizer | DNABERT-2-117M, BPE vocab 4096, ALiBi | same local clone, same tokenizer files | **Match** |
| 4 | Both LMs LoRA-tuned? | yes — `adapter_config.json` lists 44 `target_modules` spanning both towers | same file | **Match** |
| 5 | Do cached protein embeddings include LoRA? | must | **Yes [M]**: cache JSON records `adapter: coral-epoch-9`; a fresh forward pass through the merged model reproduces cached-state predictions to 1.9 × 10⁻⁶ |
| 6 | Do RNA embeddings include LoRA? | must | **Yes [C]**: the RNA tower is inside the merged `PeftModel`; the RNA side is never cached |
| 7 | Correct checkpoint version | v3 = paper's final model | sha256/dir-hash match the Zenodo v3 record **[M]** | **Match** |
| 8 | All checkpoint params loaded (cross-attention, projection, reverse_projection, LayerNorms, head) | 598 tensors | all present and non-trivial **[M]**; `modules_to_save` covers cross-encoder Linears, `projection`, `pooler.dense`, `cls`, `reverse_projection`; the 28 LayerNorm tensors load by name through PEFT's `strict=False` path | **Match** (caveat in §4.3) |
| 9 | Missing / unexpected keys | — | **No PEFT "missing adapter keys" warning in any of the 98 job logs [M]**. The only warnings are the two unused HF `pooler.dense` re-initialisations (BertModel, EsmModel), which CORAL does not use (it has its own `BertPooler`) | **Clean** |
| 10 | U→T conversion | CORAL stores training RNAs in DNA form ("RNAs are written in their DNA form (U as T)", `README.md`) | our windows come from the genome FASTA and are already uppercase DNA; 0 lowercase, 0 non-`ACGTN` characters in 1,170,024 windows **[M]** | **No conversion needed** |
| 11 | Protein preprocessing | raw sequence, ESM-2 tokenizer | canonical reviewed UniProt sequence, ESM-2 tokenizer; the script re-tokenises the FASTA and asserts the cached token IDs match **[C]** | **Match** |
| 12 | Special tokens | CLS/SEP (RNA), CLS/EOS (protein) included in pooling | identical code path | **Match** |
| 13 | Attention / padding masks | both axes masked, `nan_to_num` after softmax | identical (`model.py:146–193`) | **Match** |
| 14 | Masked mean pooling | `mean_pooling(last_hidden_state, attention_mask)` | identical (`model.py:82–100`) | **Match** |
| 15 | Tensor dims / transpositions / attention direction | r2p and p2r computed separately | identical; the eCLIP script additionally slices `[:, -1]` to keep only the final layer for profiling | **Match** |
| 16 | Eval mode / dropout | `.eval()` | `.eval()` at line 107; LoRA dropout is 0 in `adapter_config.json` anyway | **Match** |
| 17 | Numerical precision / saturation | bf16 in training, fp32 recommended for inference | fp32; **no saturation [M]** (0.10% of probabilities < 1e-4, 0% > 1−1e-4; logits span −10.73 … +5.34) | **Clean** |
| 18 | Logit or probability, correct activation | `softmax` over 2 logits; index 1 = interacting | the script stores `probabilities_batch[row, 1]` **[C]**; metrics use that continuous value for AUROC **[C]** | **Match** |

### 3.3 The only discrepancies found, and why they are harmless

| Finding | Classification | Impact |
|---|---|---|
| `src/coral/inference.py::process_attention_scores` selects heads `[1, 2]` while its docstring says `[0, 7]`. | **Confirmed implementation bug** (documentation/code mismatch) | **Zero** on the classification results, which never call it. It could mislead a future attention analysis. *Fix:* reconcile the docstring with the head indices actually selected by `analyses/RBD_analysis/scripts/screen_attention_heads.py` → `selected_heads.json`, and read the indices from that file instead of hard-coding them. |
| `checkpoints/coral-epoch-9/config.json` contains `"status": "prepared 2026-11-06; not launched"`. | **Confirmed dataset/metadata issue** (stale metadata) | **Zero** on numerics — the weights are demonstrably trained (§4.2) and byte-identical to the Zenodo release. It is a trap for a future reader. *Fix:* nothing to do in our project (upstream file); note it in our docs. |
| Training used the FAESM ESM-2 mirror with bf16 flash attention; we infer with the HF `facebook` weights in fp32 eager. | **Unsupported hypothesis** (ruled out) | Weights are bit-identical **[M]**; the kernel/precision difference is far smaller than the effect we are explaining. |

**Conclusion:** our inference code reproduces the official mathematical operations and
preprocessing. No implementation defect can account for a 0.48 ROC-AUC.

---

## 4 · Checkpoint and LoRA verification

### 4.1 Identity

**[M]** `checkpoints/coral-epoch-9/adapter_model.safetensors`: sha256
`95ca515b…082db`, md5 `e24a6b44…bbe06`, **598 F32 tensors**. The repository's directory-hash
convention yields `866fb0363e6978cd6f54b35aba7e8ce751034c99b0aa651cd649466e97fc5f43`, which is the
value published in the Zenodo **v3** record description. This rules out:

- **v1**, documented as *"does not match the published architecture (LoRA r = 8, no
  `reverse_projection`); do not use"* **[D]**;
- **v2**, the preprint model (uniformly sampled negatives) **[D]**.

### 4.2 The weights are trained, not freshly initialised

**[M]** Tensor-level statistics of the adapter:

| Block | Count | Evidence of training |
|---|---|---|
| RNA-tower LoRA | 49 A/B pairs | ‖B‖_F median **2.78**, max ≈ 107 |
| Protein-tower LoRA | 182 A/B pairs | ‖B‖_F median **1.82**, max ≈ 100 |
| `modules_to_save` full tensors | 120 (incl. 28 LayerNorm) | LayerNorm γ ≈ 0.96–0.99 (moved away from the 1.0 init) |
| `cls` | 14 | — |
| `reverse_projection` | 2 | present (confirms v3 architecture) |
| `seq_relationship` | Linear(768, 2) | the two output rows have cosine similarity **−0.39**; bias `[0.0059, −0.0214]` |

A freshly initialised LoRA has **B = 0** exactly, giving an identity adapter. The only zero blocks
here are the two unused HuggingFace `pooler.dense` layers and `contact_head`, which CORAL does not
use. LoRA config: `r = 16`, `α = 8` (scale 0.5), dropout 0; 44 target modules, 48 `modules_to_save`;
`base_model_class = CrossModalityRPIpredPretraining`.

### 4.3 How the trained LayerNorms get loaded — a real fragility, not a live bug

**[C]** `peft 0.18.0`'s `set_peft_model_state_dict`
(`.../site-packages/peft/utils/save_and_load.py:405–570`) routes non-LoRA keys into
`load_state_dict(..., strict=False)` at line 565. Consequences:

- **Unexpected** keys are silently ignored. A renamed module would therefore load *nothing* with no
  error.
- **Missing** adapter keys raise a warning (`peft_model.py:589`, "Found missing adapter keys").

**[M]** I grepped all 98 inference logs
(`/storage/research/dbmr_luisierlab/temp/the collaborator/logs/coral-attn-24632321_{0..97}.err`): **no missing-key
warning appears**. Combined with §4.2 (non-trivial LayerNorm γ) and §1.2 (predictions reproduce),
the 28 trained LayerNorms are in fact loaded.

*Recommended hardening (do not implement now):* in `load_model`, after
`PeftModel.from_pretrained`, assert that `set_peft_model_state_dict`'s returned
`load_result.unexpected_keys` is empty and that a known trained tensor (e.g.
`bert.pooler.rna_layernorm.weight`) differs from its initialisation. A unit test comparing a hash of
the merged `state_dict` against a stored reference would catch any future silent-load regression.

### 4.4 Classification

| Issue | Status |
|---|---|
| Wrong checkpoint version loaded | **Ruled out [M]** |
| Untrained / partially loaded weights | **Ruled out [M]** |
| `strict=False` silent-load fragility | **Supported concern, not triggered** — worth a test |
| Stale `"status"` metadata | Cosmetic |

---

## 5 · RNA and protein embedding verification

### 5.1 Protein side

**[R]** `/storage/research/dbmr_luisierlab/projects/rna_benchmark/CORAL/protein_embedding/coral_finetuned_esm2_states.pt`
(+ `.json`): 111 proteins; `adapter: coral-epoch-9`; `model: facebook/esm2_t30_150M_UR50D`;
`hidden_size: 640`; `max_length: 1250`; `projected: false`; `batch_size: 4`; `truncation: false`.

**[M]** Verification chain:

1. The cache input FASTA
   (`/storage/research/dbmr_luisierlab/temp/the collaborator/results/protein_embedding/data/rbp_proteins_esm2_input.fasta`)
   is **byte-identical** (`cmp` exit 0) to the FASTA the inference job used
   (`/storage/research/dbmr_luisierlab/projects/rna_benchmark/protein_embedding_esm2raw/data/rbp_proteins_esm2_input.fasta`).
2. The inference script re-tokenises that FASTA and asserts the cached token IDs match **[C]**.
3. **E5:** PTBP1 windows scored with the cached states vs a fresh forward pass through the merged
   protein tower: **max |Δlogit| = 1.9 × 10⁻⁶**.
4. An earlier project smoke test
   (`/storage/research/dbmr_luisierlab/temp/the collaborator/results/coral_cache_smoke/AGGF1_HepG2_rep1_test/`)
   reported a cached-vs-normal max probability difference of ~2 × 10⁻⁷ **[R]**.

The embeddings are *not* vanilla ESM-2 — the LoRA adaptation is included. **Hypothesis ruled out.**

One upstream data limitation **[R]**: `rbp_proteins_unresolved.csv` shows proteins longer than
1,022 aa were excluded (DHX30, PRPF8, PUM2, DROSHA, FAM120A, GEMIN5, RBM27; TBRG4 unresolved), so
those RBPs are simply absent from the benchmark. This is a coverage gap, not a correctness issue —
but note that CORAL's own limit is 1,250 aa **[D]**, so our cut is stricter than necessary.

### 5.2 RNA side

**[M]** Window-level sanity checks over all 1,170,024 rows:

| Property | Value |
|---|---|
| Length | 201 nt for **every** row |
| Lowercase characters | **0** |
| Characters outside `ACGTN` | **0** |
| Windows containing `N` | **41** (0.0035%) |
| `clip_index == 100` | 99.59% (the rest are boundary-shifted, §6.4) |
| DNABERT-2 token count | 21–117, median **40** |

Because the windows come from the genome FASTA they are already uppercase DNA, so the
U→T conversion that CORAL requires **[D]** is a no-op here. DNABERT-2's BPE vocabulary is built over
`ACGT`, so the 41 `N`-containing windows will fragment into `[UNK]`-bearing tokens; at 0.0035% of
rows this cannot affect any aggregate.

**Note for the record:** a 201-nt window becomes a median of **40 tokens** including CLS/SEP. A
canonical 5–7 nt RBP motif therefore occupies roughly 1–2 of 40 token positions, i.e. ~2.5–5% of
the mean-pooled RNA vector. See §13.

---

## 6 · Data preparation and label audit

### 6.1 Provenance

**[R]** `/storage/research/dbmr_luisierlab/temp/aganshof/rna-rbp-benchmark/docs/DATA.md`:
reference **GRCh38.p14**
(`/storage/research/dbmr_luisierlab/group/genomics/annotation/hg38/GENCODE/GRCh38.p14.genome.fa`,
3.35 GB, indexed), annotation **GENCODE v44**. Raw crosslinks:
`/storage/research/dbmr_luisierlab/group/genomics/CLIP_for_raphaelle/hg38/eCLIP/{HepG2,K652}/`
(294 and 368 files; note the K562 directory is literally spelled `K652`).

### 6.2 Independent genome reconstruction — the decisive check

**[M]** I re-derived each sampled window from the reference using only
`chrom_col`, `start_col`, `strand_col` and `clip_index`, with explicit reverse-complementation on
`−`:

| Set | Windows checked | Exact string matches | Centre nucleotide matches |
|---|---|---|---|
| L201, all 98 RBPs (5 pos + 5 neg + 3 shifted per RBP) | **1,274** | **1,274 (100%)** | **1,274 (100%)** |
| L101 (PTBP1, HNRNPC, TRA2A) | 120 | 120 | — |
| L401 | 120 | 120 | — |
| L801 | 120 | 120 | — |
| L1001 | 120 | 120 | — |

Strand breakdown of the L201 sample: 694 `+`, 580 `−`. Reverse complementation, genome assembly,
window centring and the inward shift at gene boundaries are all **correct**.

### 6.3 Coordinate convention and label polarity

**[M]** PTBP1 / HepG2, against the raw GFF
`PTBP1_1_ENCSR384KAN_ENCFF824TZM_ENCFF176JNE.unique.single_end.xl.sum.gff` (4,207,050 sites):

| Test | Result |
|---|---|
| Positives whose `start_col + 1` is a GFF site (GFF is 1-based) | **100.00%** (4,729/4,729) |
| Positives whose `start_col` is a GFF site (i.e. off-by-one) | 6.91% (background coincidence rate) |
| `label == int(is_crosslinked)` in all 98 L201 files | **True** |
| Centre of positive windows = annotated crosslink | yes (100% above, plus 100% centre match in §6.2) |

Label inversion is **ruled out**: positives are the annotated crosslinks, and the model's median
score is *lower* for positives (§8), i.e. the inversion is in the model's ranking, not in the data.

### 6.4 Set-level integrity

**[R]** `/storage/research/dbmr_luisierlab/projects/rna_benchmark/sequences/reports/L201/test/summary.csv`
(140 files = 63 HepG2 + 77 K562; **56/56 automated checks passed in every file**):

| Quantity | Value |
|---|---|
| Sites | 1,170,024 (585,012 positive, 585,012 negative — exactly 1:1) |
| Boundary-shifted windows (`clip_index ≠ 100`) | 4,774 |
| Genomic sites appearing in more than one file | 599, **0 with conflicting labels** |
| Identical window sequences | 1,871 rows, **0 with conflicting labels** |

**[M]** The shifted windows are **not** label-balanced: **3,904 negative vs 870 positive**
(4.5× enrichment in negatives). This matches the note in `DATA.md` that negatives sit near gene ends
more often. A model sensitive to "distance of the site from the window centre" could in principle
exploit this, but at 0.4% of rows it cannot move an aggregate metric. Logged as a **minor confirmed
dataset issue**.

### 6.5 Cell lines are pooled — please note

**[M, R]** The brief describes the data as HepG2. The evaluated set pools **HepG2 and K562**
(63 + 77 files; 515,398 + 654,626 windows), with per-RBP metrics computed over the union. Of the 98
RBPs, 26 are HepG2-only, 33 K562-only and 39 both (see Appendix B's "cell line(s)" column).

**[M]** This is not the cause of the failure — stratifying by cell line changes nothing:

| Cell line | RBPs | Windows | Macro ROC-AUC | Median |
|---|---|---|---|---|
| HepG2 | 63 | 515,398 | **0.4837** | 0.4787 |
| K562 | 77 | 654,626 | **0.4818** | 0.4760 |

It does, however, mean the labels of a pooled RBP mix two cell states, and it should be stated
correctly in any write-up. Only replicate 1 is used **[R]**.

### 6.6 Protein ↔ RBP ↔ label association

**[R, M]** `rbp_proteins_esm2_input_metadata.csv` carries `rbp_label, gene_symbol, manifest_alias,
uniprot_accession, uniprot_review_status, protein_name, sequence_length, …`. All 111 entries are
**reviewed** canonical UniProt sequences. Aliases are handled explicitly (e.g.
`TDP43`→TARDBP/Q13148, `U2AF65`→U2AF2/P26368, `HUR`→ELAVL1/Q15717, `SMB`→SNRPB/P14678,
`TROVE2`→RO60/P10155). Isoform choice is canonical-only; **[H]** if a cell line predominantly
expresses a non-canonical isoform, the protein input is approximate, but ESM-2 embeddings of
isoforms of the same gene are nearly identical, so this is very unlikely to matter.

### 6.7 Region distribution

**[M]** Pooled windows by `region_col`, with CORAL's stratified ROC-AUC:

| Region | Windows | RBPs | Macro ROC-AUC | Median |
|---|---|---|---|---|
| intron | 1,056,724 (90.3%) | 98 | **0.4807** | 0.4748 |
| CDS | 68,418 (5.8%) | 86 | 0.4934 | 0.4957 |
| 3′UTR | 32,318 (2.8%) | 87 | 0.5015 | 0.4997 |
| 5′UTR | 8,154 (0.7%) | 40 | **0.5377** | 0.5290 |

CORAL is at chance in introns (where 90% of the data sits) and mildly above chance in 5′UTRs — the
region whose sequences most resemble annotated mature-RNA fragments. This is a small but consistent
hint in favour of the distribution-shift hypothesis (§11). Note **[R]** that the ~90% intron share
is a *consequence* of negative matching: "positives without a matching negative are dropped. This
removes most CDS/UTR positives (AUH rep1: 1,216 of 10,135 CDS kept)".

### 6.8 Alignment of predictions to samples

**[M]** For all 98 RBPs, the concatenated `part-*.parquet` predictions match
`sequences/L201/<RBP>/test.parquet` **row for row** on `site_id`, `label` and `seq`
(1,170,024 rows; 585,012 positives; 0 NaN probabilities). Misalignment after batching/saving is
**ruled out**.

### 6.9 Summary table for §6

| Candidate issue | Status | Impact on 0.5 |
|---|---|---|
| Wrong assembly / annotation | **Ruled out [M]** | none |
| 0-based vs 1-based confusion | **Ruled out [M]** | none |
| Strand / reverse-complement error | **Ruled out [M]** | none |
| Centre nucleotide ≠ intended position | **Ruled out [M]** | none |
| Not all sequences 201 nt | **Ruled out [M]** | none |
| Ambiguous nucleotides | 41 windows with `N` | negligible |
| RNA↔RBP↔protein↔label association | **Verified [M]** | none |
| Isoform / accession mapping | canonical reviewed; small residual uncertainty **[H]** | likely none |
| Cell lines / replicates mixed | **Confirmed dataset issue** (HepG2+K562 pooled) | none (§6.5) |
| Labels inverted | **Ruled out [M]** | none |
| Prediction↔sample misalignment | **Ruled out [M]** | none |
| Duplicate sequences | 1,871 rows, 0 conflicts **[R]** | negligible |
| Identical sequences, contradictory labels | **0 [R]** | none |
| Overlapping pos/neg windows | impossible by construction (≥ 513 nt apart, §7) **[M]** | none |
| Class balance per RBP | exactly 1:1 in all 98 **[R]** | none |
| Shifted windows enriched in negatives | **Confirmed minor dataset issue** (3,904 vs 870) | negligible |

---

## 7 · Negative sampling analysis

This is the section where a genuine dataset-design problem appears. It does not explain the 0.48 by
itself (§12 and §14 do), but it shapes what any model — CORAL or a replacement — can learn.

### 7.1 How negatives are generated

**[C]** rbpkit (`/storage/research/dbmr_luisierlab/temp/the collaborator/code/rbpkit/src/rbpkit/`), with the
parameters recorded in `docs/DATA.md` (`seed 42`, `split_by gene`, `splits 80/10/10`,
`max_pos 150000`, `positive_selection random`, `min_score null`, `match_per_gene true`,
`match_per_gene_region true`, `match_center_base true`, `match_region_position 10`,
`neg_exclusion_nt 512`, `backfill false`, `replicate_sites separate`):

| Step | Code | Behaviour |
|---|---|---|
| Positives | `kit.py:1286–1302` | all annotated crosslinks, randomly down-sampled to `max_pos // 2`; **no score filter** |
| Candidate space | `kit.py:1368–1399` | only genes with ≥ 1 positive |
| Matching cells | `kit.py:1420–1459` | same (region, gene, centre base), plus region-position decile |
| Exclusion | `kit.py:1589–1598` | reject a candidate if `|candidate − nearest_site| ≤ 512` → **negatives are ≥ 513 nt from any site** |
| Exclusion universe | `kit.py:1838–1846` (`_exclusion_sites`) | **union of all raw sites over both replicates** of that RBP and cell line |
| Region call | `RBP.py:145–156` (`_classify`) | priority CDS > 5′UTR > 3′UTR > intron |
| Composition matching | — | **off** (`match_composition` is null) |

### 7.2 Verified properties of the negatives

**[M]** PTBP1 / HepG2 test negatives (n = 4,729), measured against the union of rep-1 and rep-2 raw
sites on the same strand:

| Quantity | Value |
|---|---|
| Nearest raw crosslink, minimum | **513 nt** |
| Nearest raw crosslink, median | **768 nt** |
| Fraction within 512 nt | **0.0000** |
| Fraction with any crosslink inside the 201-nt window (±100 nt) | **0.0000** |

The exclusion rule works exactly as documented. **Therefore the alternative subsets the plan asked
for collapse:**

| Proposed subset | Status |
|---|---|
| **A** current windows | = the evaluated set |
| **B** negatives with no annotated crosslink anywhere in the window | **identical to A** for same-cell-line raw sites **[M]** — re-evaluation would reproduce the same numbers |
| **C** negatives with no overlapping eCLIP *peak* for the RBP | **cannot be built from existing files**: rbpkit uses raw crosslinks, not peaks; no peak calls (e.g. ENCODE narrowPeak / input-normalised CLIPper output) exist in `projects/rna_benchmark`. **[P]** needs a download. |
| **D** positives and negatives matched by gene and transcript region | **already satisfied by construction** (`match_per_gene`, `match_per_gene_region`, plus region-position decile) **[M]** |
| **E** high-confidence positives supported by replicates | buildable from the raw GFFs **[P]**, but expected to be tiny: the project reports a replicate Jaccard of **0.03** for AUH **[R]** |

### 7.3 What the negatives actually are

**[M]** The critical asymmetry. For PTBP1 / HepG2, counting crosslinks within ±100 nt (the window):

| Window class | Other crosslinks of the **same** RBP (same cell line) |
|---|---|
| Positives | median **3**, mean **10.2**, ≥ 1 in **81.5%** |
| Negatives | **0 by construction** |

So the discrimination the model is asked to make is not "bound site vs unbound site" but
**"interior of a crosslink cluster" vs "≥ 513 nt from any read"**. Those two classes differ in
transcription level, mappability and repeat content as well as in binding.

### 7.4 Negatives are not biologically unbound

**[M]** Fraction of windows containing ≥ 1 crosslink of the **same RBP in the other cell line**
(±100 nt):

| RBP | Windows | Negatives | Positives |
|---|---|---|---|
| PTBP1 | HepG2 (vs K562 sites) | **0.089** | 0.524 |
| PTBP1 | K562 (vs HepG2 sites) | **0.229** | 0.691 |
| TRA2A | HepG2 (vs K562) | **0.193** | 0.505 |
| TRA2A | K562 (vs HepG2) | **0.137** | 0.461 |
| LIN28B | HepG2 (vs K562) | **0.193** | 0.462 |
| LIN28B | K562 (vs HepG2) | **0.135** | 0.386 |

Between **9% and 23% of our negatives are crosslinked by the same RBP in the other cell line.**
Since the model sees only sequence, those windows are indistinguishable from positives on any
sequence-based account; they are irreducible label noise for a sequence-only model (a ceiling of
roughly 0.88–0.95 ROC-AUC, **[H]** on the assumption that cross-cell-line binding implies
sequence-level bindability). As the brief rightly cautions: absence of an annotated crosslink is not
evidence of absence of binding.

### 7.5 Negatives carry a coverage confounder

**[M]** Fraction of windows containing ≥ 1 crosslink of **any of five other RBPs** in the same cell
line (a crude transcription/mappability proxy):

| RBP / cell line | Negatives | Positives |
|---|---|---|
| PTBP1 HepG2 | 0.652 (median 2) | 0.928 (median 7) |
| PTBP1 K562 | 0.576 (median 1) | 0.894 (median 5) |
| TRA2A HepG2 | 0.803 (median 3) | 0.945 (median 9) |
| TRA2A K562 | 0.597 (median 1) | 0.911 (median 7) |
| LIN28B HepG2 | 0.787 (median 3) | 0.957 (median 8) |
| LIN28B K562 | 0.596 (median 1) | 0.863 (median 4) |

Negatives are **not** untranscribed deserts — most of them carry other RBPs' reads — but they are
systematically *depleted* relative to positives. **[H]** This gradient is the most plausible source
of the strong composition signal the supervised baselines pick up (§1.5): GC-rich, low-homopolymer,
well-mapped sequence is both more crosslinkable and more sequenceable.

### 7.6 Measured composition differences between the classes

**[M]** Pooled over all 1,170,024 windows (negative / positive):

| Feature | Negatives | Positives | Δ |
|---|---|---|---|
| A | 0.2686 | 0.2562 | −0.0124 |
| C | 0.2111 | 0.2169 | +0.0058 |
| G | 0.2144 | 0.2416 | +0.0272 |
| T | 0.3059 | 0.2853 | −0.0206 |
| **GC** | **0.4254** | **0.4585** | **+0.0331** |
| CpG | 0.0132 | 0.0165 | +0.0033 |
| DNABERT-2 tokens | 39.11 | 40.04 | +0.93 |
| longest homopolymer | 6.45 | 5.81 | −0.64 |
| 3-mer entropy (bits) | 5.4336 | 5.4444 | +0.011 |

Unsupervised per-RBP ROC-AUC of single features **[M]**: GC **0.5813** (> 0.5 in 89/98 RBPs, max
0.7577), token count **0.5922** (> 0.5 in 95/98), negative longest-homopolymer 0.5561, 3-mer entropy
0.5028, A 0.4595, T 0.4253. The classes are *easily* separable by composition, which is precisely
why the baselines in §1.5 work — and it is a warning that a model fine-tuned on this data would
likely learn the confounder rather than binding specificity.

### 7.7 Section classification

| Issue | Classification |
|---|---|
| Negatives are read deserts, positives are cluster interiors | **Confirmed dataset issue** |
| 9–23% of negatives are bound by the same RBP in the other cell line | **Confirmed dataset issue** (irreducible label noise) |
| Positives are single-read sites without peak calling or replicate support (94.1% count = 1 for PTBP1) | **Confirmed dataset issue** |
| Composition / coverage confounder distinguishes the classes | **Supported scientific explanation** for baseline performance; **[H]** for its mechanism |
| This asymmetry *causes* CORAL's 0.48 | **Unsupported** — CORAL barely responds to composition at all (§12.4) |

---

## 8 · Prediction distribution analysis

### 8.1 Headline metrics, independently recomputed

**[M]** From the 98 saved prediction tables, compared with the stored report
(`.../eclip_l201_test_classification_metrics/{metrics.csv,report.md}` **[R]**):

| Scope | Accuracy | Balanced acc. | macro-F1 | ROC-AUC | AUPRC |
|---|---|---|---|---|---|
| macro over 98 RBPs | 0.494305 | 0.494305 | **0.411802** | **0.482120** | 0.490483 |
| pooled windows | 0.494984 | 0.494984 | 0.438859 | **0.487435** | 0.493119 |

My recomputation of pooled ROC-AUC from the probabilities gives **0.48743**, matching to five
decimals. Class prevalence is exactly 0.5, so the AUPRC baseline is 0.5 and 0.4905 is likewise
slightly sub-chance. **The user's ≈0.5 report is confirmed, with the refinement that the deviation
is systematically negative.**

### 8.2 Score distribution: not degenerate

**[M]** Pooled over 1,170,024 predictions:

| Quantity | Value |
|---|---|
| Unique probability values | **1,145,238** (97.9% distinct) |
| Probability quantiles 0/1/5/25/50/75/95/99/100% | 2.0e-5 / 4.4e-4 / 2.25e-3 / 0.0274 / **0.1338** / 0.3956 / 0.7842 / 0.9324 / 0.9952 |
| Logit range | **−10.73 … +5.34**, median −1.87 |
| Saturation (p < 1e-4) | 0.10% |
| Saturation (p > 1−1e-4) | **0.00%** |
| `prediction == (p > 0.5)` | **100.00%** |
| Fraction predicted positive | 0.184 |
| NaN | 0 |
| Per-RBP logit SD | median **1.768** (min 0.970, max 2.487) |

### 8.3 Differential diagnosis

The plan listed seven possible failure modes. Measured verdicts **[M]**:

| Mode | Verdict |
|---|---|
| Nearly constant predictions | **No** — 1.15 M unique values, per-RBP logit SD ≈ 1.8 |
| Numerical saturation | **No** — 0.1% / 0.0% at the tails |
| Single-class collapse | **No at the dataset level** — 18.4% predicted positive overall; 0 RBPs above 90%, though **42 of 98 below 10%** (per-RBP offsets, see §8.5) |
| Variable predictions uncorrelated with labels | **Yes — this is the mode** |
| Reversed ranking | **Yes, mildly and systematically** — AUROC < 0.5 in 72/98; median logit of positives < negatives in **71/98** |
| Incorrect thresholding | **No** — `prediction` is exactly `p > 0.5`; AUROC was computed from continuous probabilities, never from thresholded labels **[C]** |
| Incorrect sample alignment | **No** — row-for-row verified (§6.8) |

### 8.4 Pooled confusion matrix and threshold-free metrics

**[M]** At the 0.5 threshold:

| | Predicted − | Predicted + |
|---|---|---|
| **True −** | 474,586 | 110,426 |
| **True +** | 480,455 | 104,557 |

Sensitivity **0.1787**, specificity **0.8112**, MCC **−0.0130**. Macro over RBPs: sensitivity
0.1708, specificity 0.8178, MCC −0.0157, balanced accuracy 0.4943.

Because the two classes are balanced, an uninformative-but-calibrated model would predict ~50%
positive. CORAL predicts 17.9% positive, which is why macro-F1 (0.412) is well below the 0.5 that
chance-level ranking would otherwise give.

### 8.5 Why macro-F1 (0.41) is worse than ROC-AUC (0.48): protein-dependent offsets

**[M]** Each protein gives the whole window population its own score offset. Mean probability per
RBP spans **0.013 (AUH) to 0.794 (EWSR1)**; 42 of 98 RBPs predict < 10% positive, none > 90%. With a
fixed 0.5 threshold, most RBPs therefore collapse toward "non-interacting" and lose recall. This is
a *calibration* artefact, not a bug:

- Replacing 0.5 with the **best per-RBP threshold chosen on the test labels themselves** (an oracle,
  so an upper bound) raises balanced accuracy only from 0.4943 to **0.5064** (max 0.5632) **[M]**.

So thresholding explains the gap between macro-F1 and ROC-AUC, but **no threshold can rescue the
result** — the ranking itself is uninformative. Any future report should lead with ROC-AUC/AUPRC and
treat macro-F1 at 0.5 as secondary.

### 8.6 Per-RBP spread

**[R, M]** ROC-AUC mean 0.4821, median 0.4740, range 0.4093 (KHDRBS1) – 0.5807 (PTBP1). Bootstrap
CIs **[R]**: 60 RBPs entirely below 0.5, 14 entirely above, 24 spanning 0.5. macro-F1 range
0.3337 – 0.5312. There is no RBP for which CORAL works: the best, PTBP1 at 0.581, is still 0.13
below what positional one-hot logistic regression achieves on the same windows (0.711).

Spearman correlation across RBPs between ROC-AUC and sample size is +0.236; between ROC-AUC and
fraction predicted positive, −0.049 **[M]**. Neither explains the spread.

**Full 98-row table (with CIs, AUPRC, MCC, sensitivity, specificity and median logits by class):
[Appendix B](#appendix-b--full-per-rbp-results-table).**

### 8.7 Figures

**Not produced.** The brief forbids creating figures or other output files, and the plan's requested
plots (overlaid logit distributions, probability histograms, per-RBP violins, ROC and PR curves,
confusion matrices) would all be new files. The underlying numbers are tabulated above and in
Appendix B; the quantiles in §8.2 plus the per-class medians in Appendix B fully determine the shape
of the distributions (unimodal, right-skewed in probability space, heavily overlapping between
classes, offset per protein). Figure-generation code is specified in §15 (**D7**).

Pre-existing figures in the project **[R]**:
`.../CORAL/results/eclip_l201_attention_localization/*.png` (attention-localisation panels).

---

## 9 · Original CORAL training dataset analysis

### 9.1 What is documented

**[D]** From `coral/README.md` (§"Data availability") and the Zenodo records:

| Item | Value |
|---|---|
| Positive sources | **RNAInter** (restricted to "strong experimental evidence") plus the positives of **RPI488, RPI369, RPI2241, RPI1807** |
| Filters | proteins ≤ **1,250 aa**, RNAs ≤ **6,000 nt** → **25,202 interacting pairs** |
| RNA form | DNA alphabet (U written as T) |
| Clustering | MMseqs2, 60% identity for proteins, 80% for RNAs, 60% coverage |
| Splits | redundant (40,322 train / 10,082 test pairs), pairwise 60/80 (38,154–38,202 / 9,822–9,870), component-wise 60/80 (22,110–24,100 / 3,744–4,264); 5 folds each |
| Negatives | re-paired combinations of the set's own molecules not reported to interact, 1:1, drawn separately per split; **degree-corrected** with λ = 0.5 |
| Released model | trained on **redundant fold 1596**, train+val combined (25,202 positive + 25,202 negative) |
| Training config **[C]** | `mlm_probability 0.15`, amp bfloat16, batch 4, 10 epochs, lr 5e-5, warmup 1000 |
| Reported benchmark AUC **[D]** | redundant 0.945, pairwise 0.939, component-wise 0.72 |
| Data archive | `coral-benchmarks.tar.gz`, 463,515,686 B, MD5 `d1761be0571da37992f59d5ac1c5ed97`, Zenodo v3 record **10.5281/zenodo.24466337** (concept DOI 10.5281/zenodo.19730809) |

### 9.2 Blocker: the benchmark archive is not on disk

**[M]** `coral/data/` contains only `rbd/` (the RBD-analysis inputs); there is no `data/datasets/`.
The brief forbade downloading datasets, so **every quantity in the plan's §6 that requires the
released splits is unmeasured**: RNA and protein length distributions (min/max/mean/median/SD and
the 5/25/75/95th percentiles), the eight RNA length bins, unique-sequence counts, per-source
attribution to RNAInter/RPI488/RPI369/RPI2241/RPI1807, biotypes, organisms, per-protein interaction
degree, and whether RNAInter entries are full transcripts or isolated fragments.

Exactly what would be required (**[P]**, not run):

```bash
cd /storage/research/dbmr_luisierlab/temp/the collaborator/code/CS-433-RNA-LM/coral
bash scripts/download_data.sh          # resolves concept DOI 10.5281/zenodo.19730809 → v3
                                        # writes data/datasets/<split>/fold_<seed>/{train,val}.csv
md5sum data/datasets.tar.gz             # expect d1761be0571da37992f59d5ac1c5ed97 (before extraction)
```
~442 MiB download; the script **refuses to overwrite** an existing `data/datasets/`, so it is safe.
Each CSV has columns `RNA_id, Protein_id, labels, RNA_seqs, Prot_seqs`, and `val.csv` *is* the test
set. All the statistics above are then a few minutes of pandas.

**This is the single highest-value unblocked step**, because it also enables the highest-priority
experiment in the plan (official-benchmark replication, **E1** in §15).

### 9.3 The one proxy that *is* available on disk

**[M]** `coral/data/rbd/scanned_proteins.fa` contains **4,222 proteins**: per
`analyses/RBD_analysis/README.md:42`, these are the proteins of the pairs CORAL *called interacting*
(p > 0.5) among the 25,202 positives of redundant fold 1596 — i.e. a **subset of the proteins in
CORAL's own training positives**. Presence therefore proves the protein was in CORAL's training
data; absence does **not** prove it was absent (a positive scored below 0.5 would be missing).
Treat the numbers below as a lower bound.

**Does the exact protein sequence of our RBPs appear in CORAL's training data?**

**[M]** 54 of our 111 FASTA entries (aliases included) match a `scanned_proteins.fa` sequence
exactly, covering **43 of the 98 evaluated RBPs**: CPSF6, DDX3X, DDX6, EWSR1, FMR1, FTO, FUBP3,
FXR1, FXR2, GRSF1, HNRNPA1, HNRNPC, HNRNPK, HNRNPM, HNRNPU, IGF2BP1, IGF2BP2, IGF2BP3, ILF3,
KHDRBS1, KHSRP, LIN28B, LSM11, NONO, PCBP2, PTBP1, QKI, RBFOX2, RPS11, RPS5, SERBP1, SFPQ, SLBP,
SND1, SRSF1, SRSF9, TARDBP, TIA1, TROVE2, U2AF2, XRN2, YBX3, ZNF622. (Three entries match via
cross-species or PDB-chain identifiers — HNRNPK ↔ P61978/P61979/P61980, QKI ↔ Q96PU8/Q9QYS9,
RPS11 ↔ `2ZKQ-Q`, RPS5 ↔ `2ZKQ-G` — which incidentally confirms the PDB-derived provenance of the
RPI datasets.)

**Does familiarity help? Barely, and not enough to matter [M]:**

| Group | RBPs | Mean ROC-AUC | Median | Min | Max | macro-F1 | AUROC < 0.5 |
|---|---|---|---|---|---|---|---|
| Protein **in** CORAL's training positives | 43 | **0.4916** | 0.4854 | 0.4093 | 0.5807 | 0.4327 | 28/43 |
| Protein **not** found | 55 | **0.4747** | 0.4720 | 0.4188 | 0.5317 | 0.3954 | 44/55 |

Mann–Whitney U, p = **0.014**. The difference is statistically detectable and in the expected
direction, but **both groups are at chance**: the best "familiar" RBP (PTBP1, 0.581) is the global
best, while KHDRBS1 (0.409, the global worst) is also familiar. Protein unfamiliarity is therefore
**not** the explanation. Spearman(ROC-AUC, protein length) = −0.128, p = 0.21 — no length effect on
the protein side **[M]**.

### 9.4 Not determinable without the archive

**[M → Unresolved due to missing information]** For each of our RBPs: the number of positive and
negative interactions it contributes, the length distribution of its interacting RNAs, and their
biotypes. Homologue-level (as opposed to exact-sequence) membership also needs the archive plus an
MMseqs2 run.

---

## 10 · RNA and protein sequence-length distribution analysis

### 10.1 What we can state

| Side | Our data **[M]** | CORAL's world |
|---|---|---|
| RNA length | **exactly 201 nt**, every one of 1,170,024 windows (plus L101/401/801/1001 variants of the same sites) | accepts ≤ 6,000 nt **[D]**; actual training distribution **unknown** (§9.2) |
| RNA tokens (DNABERT-2) | 21–117, median **40** | unknown |
| Protein length (our 111 RBPs) | min 127, p5 219, **median 508**, mean 526, p95 944, max 1,009 | `scanned_proteins.fa` (n = 4,222): min 26, p5 70, **median 234**, mean 336, p95 916, max 1,249 **[M]** |

**[M]** Our RBPs are therefore **more than twice as long as the median protein CORAL was trained
on** (508 vs 234 aa). Combined with the PDB-chain identifiers found in §9.3, this points to a
training set dominated by short, structurally resolved chains (RPI488/369/2241/1807 are PDB-derived
**[D]**) alongside RNAInter entries.

### 10.2 Length-stratified performance on CORAL's own benchmark

**[P, blocked]** The plan asks for CORAL's performance stratified by RNA length *within its own
benchmark* — the cleanest way to find out whether it is simply bad at short RNAs. This requires the
archive (§9.2). Methodology in §15 (**E2**).

### 10.3 Context-length ablation on our data — executed

**[M]** Using the existing L101/L201/L401/L801/L1001 sets, restricted to sites present at **all**
lengths, 300 positives + 300 negatives per RBP (seed 0), 8 RBPs, same `site_id`, same centre
nucleotide, same label at every length:

| RBP | L101 | L201 | L401 | L801 | L1001 |
|---|---|---|---|---|---|
| EWSR1 | 0.620 | 0.590 | 0.499 | 0.484 | 0.491 |
| HNRNPC | 0.596 | 0.520 | 0.499 | 0.492 | 0.501 |
| IGF2BP1 | 0.426 | 0.507 | 0.456 | 0.468 | 0.484 |
| LIN28B | 0.545 | 0.566 | 0.478 | 0.468 | 0.476 |
| PTBP1 | 0.551 | 0.582 | 0.586 | 0.605 | **0.609** |
| QKI | 0.453 | 0.492 | 0.512 | 0.483 | 0.475 |
| RBFOX2 | 0.429 | 0.469 | 0.457 | 0.418 | 0.423 |
| TRA2A | 0.455 | 0.422 | 0.427 | 0.429 | 0.420 |
| **macro** | **0.5094** | **0.5185** | 0.4893 | 0.4808 | 0.4848 |

Score behaviour with length **[M]**:

| L | mean P (positives) | mean P (negatives) | fraction predicted + |
|---|---|---|---|
| 101 | 0.3816 | 0.3775 | 0.3367 |
| 201 | 0.4402 | 0.4241 | 0.4069 |
| 401 | 0.4204 | 0.4321 | 0.4306 |
| 801 | 0.4156 | 0.4319 | 0.4496 |
| 1001 | 0.4282 | 0.4412 | 0.4700 |

**Interpretation.** Both of the plan's rival hypotheses are **rejected** in the range tested:

- *"Longer sequences reduce distribution shift and add context"* — **No.** Macro ROC-AUC *falls*
  from 0.519 (201 nt) to 0.481–0.485 (801–1001 nt), and the sign of the positive/negative mean-score
  gap flips at 401 nt. Longer windows mostly raise the overall score (more tokens → more
  "RNA-like"), without improving discrimination.
- *"Shorter sequences reduce motif dilution under mean pooling"* — **No.** 101 nt (0.509) is not
  better than 201 nt (0.519), and 4 of 8 RBPs get worse.

Everything between 101 and 1001 nt sits within ±0.02 of chance. The only RBP with a monotone trend
is PTBP1 (0.551 → 0.609), consistent with its being the one RBP with real (if weak) signal.

**Important scope limit:** this tests 101–1001 nt. It does **not** test the regime CORAL was
probably trained on — full transcripts of 1,000–6,000 nt. §15 (**E3**) describes that extension.

**[P, not run]** The plan also asks how often extra crosslinks appear in negative windows as the
window grows. This is cheap and worth doing: since exclusion is at 513 nt from the centre, negatives
at L101–L1001 are **all** crosslink-free (verified at L201 in §7.2), but at L1201 and beyond the
rate becomes non-zero. Measuring it would quantify the length at which the negative definition
starts to break.

---

## 11 · Potential distribution shifts

Each shift below is a plausible contributor; I mark what is measured and what is hypothesis.

| Shift | Evidence | Status |
|---|---|---|
| **Fragment vs molecule.** CORAL was trained on (mostly) whole RNA molecules; we feed 201-nt excerpts that are not biological entities. | Training set not inspectable **[9.2]**; CORAL's own task is pair-level **[D]** | **Supported scientific explanation**, magnitude unquantified |
| **Length.** 201 nt against a ≤ 6,000 nt training range. | Length ablation 101–1001 flat **[M]** | **Supported but not sufficient** — length alone does not rescue it in the range we can test |
| **Biotype.** 90.3% of our windows are **intronic pre-mRNA** **[M]**. RNAInter and PDB-derived sets are dominated by mature mRNA, rRNA, tRNA, snRNA, lncRNA and crystallisable fragments **[H]**. | 5′UTR windows score best (0.5377) and introns worst (0.4807) **[M]** | **Supported scientific explanation**, the single best-supported shift |
| **GC / composition.** Our positives are GC-richer (0.459 vs 0.425) **[M]**; intronic human sequence is AT-rich relative to typical training RNAs **[H]**. | CORAL's logit is nearly independent of GC (ρ = +0.019) **[M]** | **Partially ruled out** as a *mechanism* — the model does not respond to GC |
| **Species.** RNAInter is multi-species; our data are human only. | not inspectable | **Unresolved** |
| **Protein length.** Our RBPs are 2.2× the median training protein **[M]**. | ρ(AUROC, protein length) = −0.13, p = 0.21 **[M]** | **Unsupported** as a driver |
| **Pair-level novelty.** 43/98 RBPs were in CORAL's training positives. | seen 0.4916 vs unseen 0.4747 **[M]** | **Confirmed small effect**, not the cause |

Crucially, the predictions do **not** look like out-of-distribution collapse: they are well spread
(§8.2), not saturated, and protein-ordered in a sensible way (EWSR1 — an RNA-promiscuous FET-family
protein — gets the highest mean score, 0.794; AUH the lowest, 0.013). CORAL is behaving like a
functioning molecule-level classifier that has been handed a question it cannot express.

---

## 12 · Potential shortcut learning

### 12.1 The structural reason to suspect it

**[D]** CORAL's negatives are **re-paired molecules**: the RNA and the protein each come from a real
positive pair, just not from *this* pair. A classifier can score such a task well by learning
molecule-level plausibility — "is this the kind of RNA that appears as a partner, and the kind of
protein that appears as a partner, and is this combination of *types* reported?" — without ever
localising an interaction. Degree correction with λ = 0.5 **[D]** halves but does not eliminate the
node-degree signal, since each molecule's negative count is deliberately tied to its true degree.

### 12.2 Protein-swap experiment (executed)

**[M]** 8 RBPs × 8 proteins; each row is a fixed window set (600 sites) with its own labels, scored
against each protein; cells are ROC-AUC:

| RNA set ↓ / protein → | PTBP1 | EWSR1 | HNRNPC | QKI | RBFOX2 | TRA2A | IGF2BP1 | LIN28B |
|---|---|---|---|---|---|---|---|---|
| PTBP1 | *0.582* | 0.569 | 0.537 | 0.556 | 0.509 | 0.546 | 0.518 | **0.605** |
| EWSR1 | 0.536 | *0.590* | 0.442 | 0.551 | 0.532 | 0.467 | 0.469 | **0.651** |
| HNRNPC | 0.460 | 0.521 | *0.520* | 0.480 | 0.533 | **0.574** | 0.550 | 0.493 |
| QKI | 0.512 | **0.559** | 0.494 | *0.492* | 0.491 | 0.492 | 0.467 | 0.538 |
| RBFOX2 | 0.502 | 0.530 | 0.410 | 0.530 | *0.469* | 0.437 | 0.445 | **0.614** |
| TRA2A | 0.499 | **0.507** | 0.447 | 0.504 | 0.470 | *0.422* | 0.423 | **0.508** |
| IGF2BP1 | 0.501 | **0.598** | 0.454 | 0.501 | 0.522 | 0.495 | *0.507* | 0.600 |
| LIN28B | 0.527 | 0.528 | 0.470 | 0.542 | 0.490 | 0.476 | 0.460 | ***0.566*** |

*(italic = correct protein; bold = best in row)*

- Mean **diagonal** (correct protein): **0.519**. Mean **off-diagonal** (wrong protein): **0.529**.
- The correct protein is best in its row in **1 of 8** cases (LIN28B).
- Column means range 0.472 (HNRNPC) to **0.572 (LIN28B)** — scoring *every* RBP's windows against
  LIN28B beats every protein's own score.
- Spearman between a window set's own-protein and other-protein scores: median **0.152**
  (min −0.382, max 0.854).
- Logit variance over the 8 × 4,800 grid: var(protein means) **0.968**, var(window means) 0.838,
  residual (interaction) 2.080.

**Interpretation.** Protein identity shifts the whole score distribution substantially, but it does
**not** confer target-specific discrimination. There is a protein × window interaction term (2.08),
yet it is not aligned with the true binding labels.

### 12.3 RNA-perturbation experiment (executed)

**[M]** Same 600-site subsets, own protein, L201:

| RBP | original | mono-shuffle | dinuc-shuffle | reversed | ρ(orig, mono) | ρ(orig, dinuc) | Δmean logit (mono) |
|---|---|---|---|---|---|---|---|
| PTBP1 | 0.582 | 0.590 | 0.550 | 0.618 | 0.176 | 0.179 | −1.87 |
| EWSR1 | 0.590 | 0.461 | 0.496 | 0.476 | 0.060 | 0.120 | −0.32 |
| HNRNPC | 0.520 | 0.557 | 0.559 | 0.559 | 0.075 | 0.097 | −0.75 |
| QKI | 0.492 | 0.539 | 0.569 | 0.492 | −0.050 | 0.307 | −4.61 |
| RBFOX2 | 0.469 | 0.440 | 0.519 | 0.409 | −0.026 | 0.100 | −3.40 |
| TRA2A | 0.422 | 0.426 | 0.425 | 0.405 | 0.066 | 0.192 | −2.64 |
| IGF2BP1 | 0.507 | 0.543 | 0.529 | 0.511 | 0.063 | 0.160 | −3.64 |
| LIN28B | 0.566 | 0.478 | 0.462 | 0.491 | 0.133 | 0.172 | −0.52 |
| **mean** | **0.518** | **0.504** | **0.513** | **0.495** | 0.062 | 0.166 | **−2.22** |

Dinucleotide shuffling used the Altschul–Erickson algorithm; I asserted that the dinucleotide
multiset was preserved exactly for the first 50 sequences of each RBP.

**Interpretation.** Destroying all nucleotide order (mono) or all order above dinucleotides (dinuc)
costs **0.005–0.014 ROC-AUC** — within noise of the original 0.518. Yet the scores themselves move
enormously (mean logit −2.2 for mono; Spearman to the original only 0.06). So CORAL *is* sensitive
to RNA input, but along axes (composition, token statistics, length-in-tokens) that are **orthogonal
to our labels**. Reversing the sequence (which preserves all composition and most token statistics)
likewise leaves AUROC unchanged (0.495).

**Caveat, as the brief requests:** shuffled sequences are themselves out-of-distribution, so the
large *absolute* score shifts are expected. The informative quantity is the *ranking* metric, which
is unmoved.

### 12.4 CORAL does not even use our dataset's own shortcut

**[M]** Pooled Spearman between CORAL's logit and window features: GC **+0.019**, C +0.073,
CpG +0.057, A −0.050, G −0.044, T +0.018, DNABERT-2 token count **−0.067**. Stratified controls:

| Control | CORAL macro ROC-AUC | RBPs < 0.5 |
|---|---|---|
| Raw | 0.4821 | 72/98 |
| Within GC quintiles | 0.4761 | — |
| Within token-count strata | 0.4915 | 71/98 |
| Within 3-mer-entropy deciles | 0.4828 | 68/98 |

Across RBPs, Spearman(CORAL AUROC, GC AUROC) = +0.067; Spearman(CORAL AUROC, ρ(logit,GC)) = −0.186
**[M]**. CORAL's small negative bias is therefore **not** mediated by GC, sequence complexity or
token count — controlling for each leaves it essentially unchanged. The residual "reversed ranking"
remains **unexplained at the feature level**; see §18.

### 12.5 Positive control on CORAL's own example pairs

**[M]** The three PDB pairs bundled in `coral/examples/sample_pairs.csv` (1VBX, 1QRS, 2DU4; RNA
71–74 nt, protein 95–107 aa), scored in all 9 combinations, P(interacting):

| RNA ↓ / protein → | 1VBX\|A | 1QRS\|A | 2DU4\|A |
|---|---|---|---|
| 1VBX\|B | **0.9651** | 0.2370 | 0.1781 |
| 1QRS\|B | 0.6081 | *0.5554* | **0.8416** |
| 2DU4\|C | 0.7677 | 0.7143 | *0.3761* |

The cognate pair is top-scoring in **1 of 3** rows. **Interpretation requires real caution**: all
three are genuine complexes and all three RNAs are tRNA-like, so several off-diagonal pairings are
biologically plausible positives rather than true negatives, and the repo documents no expected
output for this file **[C]**. This is therefore **weak** evidence only: it shows the model is alive
and produces discriminative-looking scores, and it does not establish a failure on in-distribution
data. A real positive control needs the benchmark fold (**E1**, §15).

### 12.6 Baselines requested by the plan

**[P, blocked]** The plan's shortcut baselines trained on *CORAL's own training splits* (RNA length
only, protein length only, composition, k-mers, RNA-only / protein-only embeddings, no
cross-attention) all require the archive (§9.2). I ran the equivalent battery on **our** data
instead (§1.5), which answers a different and also important question.

### 12.7 Section classification

| Claim | Status |
|---|---|
| CORAL's ranking is insensitive to nucleotide order | **Confirmed by experiment [M]** |
| CORAL's score is dominated by protein identity, not pair specificity | **Confirmed by experiment [M]** |
| CORAL learned molecule-level/degree shortcuts during training | **Supported scientific explanation** — consistent with all of the above, but unproven without the training-split baselines (**blocked**) |
| CORAL exploits GC / complexity / length shortcuts on our data | **Ruled out [M]** |

---

## 13 · Architectural limitations

**[C]** Architecture as implemented (`src/coral/model.py`):

```
RNA  (DNABERT-2-117M, LoRA)  ──┐
                                ├─ 2 × bidirectional cross-modality layers (12 heads each):
Protein (ESM-2 t30 150M, LoRA) ─┘    r2p cross-attn → p2r cross-attn → self-attn → FFN
          │ projection 640→768 (line 605)
          ▼
   masked MEAN POOL over all non-pad tokens (incl. CLS/SEP/EOS)  ← per modality
          ▼
   per-modality LayerNorm → concat (1536) → dense(768) → tanh → Linear(768, 2) → softmax
```

| Limitation | Analysis | Status |
|---|---|---|
| **Mean pooling destroys position.** The only read-out is an average over ~40 RNA tokens. A 5–7 nt motif is 1–2 tokens ≈ 2.5–5% of the pooled vector **[M]**. Nothing in the head can express "the token at position 100 matters". | This is a *structural* bar to nucleotide-level prediction: two windows differing only in which position holds a motif are nearly identical after pooling. | **Supported scientific explanation** |
| **Dilution is not the binding constraint, though.** Shortening to 101 nt (≈ 20 tokens) does not help (0.509 vs 0.519) **[M]**. | So pooling dilution is real but secondary to the objective mismatch (§14). | **Partially ruled out as the dominant cause** |
| **Only 2 cross-attention layers**, on top of encoders adapted with rank-16 LoRA. | Limited capacity to compose protein-specific recognition rules. | **[H]** |
| **No localised information in the final attention maps.** | **[R]** `.../eclip_l201_attention_localization/metrics.csv`: macro ROC-AUC for crosslink localisation by final-layer protein→RNA head: 0.5137, 0.4942, 0.5169, 0.4928, 0.5045, 0.4921, 0.4933, 0.5027, 0.4989, 0.4989, 0.4945, 0.5001 (heads 0–11); best pooled 0.5161 (head 2). | **Confirmed: attention carries no usable crosslink signal** |
| **BPE tokenisation blurs coordinates.** Variable-length DNABERT-2 tokens (21–117 per 201 nt) mean the centre nucleotide falls inside a token of unpredictable span. | Any future token→nucleotide probe must handle this explicitly. | **[C]** design constraint |
| **No RNA structure, no flanking genomic context, no expression input.** | eCLIP crosslinking depends on all three. | **[H]** |

**Note on the attention result's interpretation.** The pre-existing localisation analysis is
association, not attribution, and if any head is chosen for its performance that choice must be made
on validation data and evaluated on a held-out set **[C]** — the stored analysis reports all 12
heads, so no selection bias is baked in, but the best head (0.5169) is within bootstrap noise of
0.5 and should not be reported as a positive finding.

---

## 14 · Training objective versus evaluation objective mismatch

**This is the primary supported explanation.**

### 14.1 The two objectives

| | CORAL (training) **[D, C]** | Our evaluation **[C]** |
|---|---|---|
| Question | Does protein *p* interact with RNA molecule *r*? | Is nucleotide *x* of transcript *t* crosslinked by *p*? |
| Unit | molecule pair | nucleotide (201-nt window) |
| Negative | a *different molecule* re-paired with *p* | a *different position in the same molecule*, same gene, same region type, same centre base |
| Variation between classes | molecule identity, type, length, degree | **local sequence only** |
| Loss | pair classification + 15% MLM both modalities | — |

### 14.2 Our design removes exactly the signal CORAL encodes

rbpkit matches each positive with a negative in the **same gene** (`match_per_gene`), the **same
region type** (`match_per_gene_region`), with the **same centre base** (`match_center_base`) and in
the **same region-position decile** (`match_region_position 10`) **[C]**. Consequences, all **[M]**:

| Measurement | Value | Meaning |
|---|---|---|
| Within-gene paired ROC-AUC (123,661 genes with both classes) | **0.4850** (weighted) / 0.4843 (unweighted) | Inside a single molecule, CORAL cannot rank crosslinked above non-crosslinked |
| η²(RBP) on the logit | **0.413** | 41% of all score variance is explained by *which protein* |
| η²(gene_id) | 0.065 | the molecule contributes little, because molecules are matched |
| η²(RBP × gene) | 0.494 | the rest is protein × gene, not protein × position |
| Centre-nucleotide-only baseline | **0.5001** | the matching worked: the one obvious shortcut is removed |

The 1,170,024 windows are drawn from only ~124 k genes: each gene appears many times with both
labels. A molecule-level scorer is therefore being asked, repeatedly, to distinguish two windows
from the same molecule — the one comparison its training signal never contained.

### 14.3 Why this predicts the *sign* of the error too

**[H]** Under the mismatch account, CORAL's score within a gene is driven by generic "RNA-likeness"
features — token count, composition, local complexity. Our negatives are positioned in regions with
slightly different properties (longer homopolymers 6.45 vs 5.81, fewer tokens 39.1 vs 40.0, lower
GC). If any of those correlate positively with CORAL's notion of a plausible RNA, negatives get the
higher score and the ranking inverts. The observed per-feature correlations are small (§12.4) and
controlling for them does not remove the inversion — so this remains a **plausible but unconfirmed**
account of the sub-chance direction. See §18, uncertainty U1.

### 14.4 Classification

| Claim | Status |
|---|---|
| CORAL's objective is molecule-level, our evaluation is within-molecule nucleotide-level | **Confirmed by code and documentation [C, D]** |
| This mismatch is sufficient to produce ~0.5 | **Supported scientific explanation**, corroborated by §12.2, §12.3, §14.2 |
| The precise mechanism of the *negative* bias | **Unresolved [U1]** |

---

## 15 · Proposed diagnostic experiments and their expected interpretations

Ordered by (value ÷ cost). **None of these has been run.** "Writes" names the files each would
create — all of them are currently forbidden, so each needs explicit authorisation and a dedicated
output directory such as `results/coral_diagnostics/` plus a scripts directory outside the
read-only trees.

### E1 — Official-benchmark replication *(highest priority; the plan's §2)*

- **Question:** does our inference code reproduce CORAL's published 0.945 redundant-fold AUC?
- **Method:** `bash scripts/download_data.sh` (§9.2). Take `data/datasets/redundant_split/fold_1596/val.csv`
  (the test set, ~10,082 pairs). Score it three ways: (a) official `scripts/predict.py` with
  defaults; (b) the same with `--protein-embedding-cache` built from those proteins; (c) our
  `predict_window_attention_profiles.py` code path on the same pairs. Compare raw logits
  (`--return-logit-margin` is available via `CoralPretraining.forward`, `model.py:737–739`),
  probabilities, max/mean absolute difference, Pearson/Spearman, ROC-AUC, AUPRC, accuracy, F1,
  macro-F1 and confusion matrices.
  ```bash
  python scripts/predict.py --input-csv data/datasets/redundant_split/fold_1596/val.csv \
      --output /path/to/diag/official_fold1596.csv --device cuda --batch-size 4
  ```
  Note: fold 1596's `train+val` is what the released model was trained on **[D]**, so expect
  train-set-level numbers, not a clean held-out estimate; also score a *different* fold's `val.csv`
  for an honest held-out comparison.
- **Expected outcomes and interpretation:**
  - AUC ≈ 0.94 and (a)=(b)=(c) within 1e-5 → **inference is correct; the failure is entirely
    task/data.** This is what §1.2 predicts.
  - AUC ≪ 0.94 → a real implementation defect exists that our eCLIP-only checks could not see
    (e.g. something that only manifests for long RNAs, or a protein-tower path difference). Then
    bisect layer by layer: compare `rna_hidden_states` after `self.rna_encoder` (`model.py:600`),
    after projection (605), after each cross-modality layer, after pooling (276–302), and at
    `seq_relationship` (351).
  - (a) ≠ (b) → the caching path is wrong for some sequences (our §5.1 test covered one protein).
- **Cost:** ~442 MiB download; minutes of GPU.
- **Writes:** `data/datasets/` (≈ 1.5 GB extracted) + a few CSVs.

### E2 — Length-stratified performance inside CORAL's own benchmark *(the plan's §7, first half)*

- **Question:** is CORAL bad at short RNAs *even in-distribution*?
- **Method:** on E1's predictions, bin test pairs by RNA length (1–50, 51–100, 101–200, 201–300,
  301–500, 501–1,000, 1,001–2,000, 2,001–6,000 nt) and report ROC-AUC, AUPRC and score
  distributions per bin, per unique sequence and per interaction. Also compute the full descriptive
  statistics the plan lists (§9.2 of this report) for RNA and protein, split by class.
- **Expected outcomes:**
  - Good AUC in the 101–300 nt bin → length is **not** the problem; the mismatch account (§14)
    stands alone.
  - Poor AUC below ~300 nt → **length shift is a genuine co-cause**, and the natural remedy is to
    score whole transcripts rather than windows (see D3).
  - Very few training RNAs at 201 nt → quantifies the shift directly, which is currently the single
    most important unknown number in this investigation.
- **Cost:** minutes of CPU after E1.

### E3 — Transcript-level re-framing of our task *(highest-value new experiment on our data)*

- **Question:** does CORAL work on our data when asked its *own* question?
- **Method:** build a pair-level set from existing files: for each RBP, positives = transcripts (or
  genes) containing ≥ 1 crosslink; negatives = expression-matched transcripts with no crosslink for
  that RBP in either replicate. Use full transcript sequence truncated at CORAL's 6,000-nt limit.
  Score with the existing pipeline. Report ROC-AUC per RBP against an expression-matched baseline.
- **Expected outcomes:**
  - ROC-AUC ≫ 0.5 → **decisive confirmation of §14**: CORAL is fine, our question was wrong. The
    benchmark should then report CORAL at transcript level and use a different model class for
    nucleotide-level prediction.
  - ROC-AUC ≈ 0.5 → the problem is broader than the objective mismatch (species/biotype shift, or a
    model that does not generalise beyond its benchmark). Much more damning for CORAL.
- **Cost:** needs a gene-level table (derivable from `clip_processed/` + GENCODE) and one GPU-hour.
- **Writes:** one pair CSV + predictions.

### E4 — Representation probes *(the plan's §10)*

- **Question:** is binding information present inside CORAL but discarded by its head?
- **Method:** freeze the merged model. For a balanced subset (~2,000 windows × 20 RBPs) extract and
  save: DNABERT-2 output before cross-attention; RNA states after cross-layer 1 and 2; protein
  states before/after; mean-pooled RNA; mean-pooled protein; the 1536-d concatenated vector before
  the head. For RNA token-level states compare four read-outs: the token covering the centre
  nucleotide, mean over tokens covering the central ±10 nt, mean over the whole sequence, and max
  pooling. Build the token→nucleotide map from the tokenizer's offset mapping (BPE tokens are
  variable length — `rna_token_count` ranges 21–117 **[M]**, so this mapping must be explicit, not
  assumed uniform). Train per-RBP logistic regression probes with the **same gene-level GroupKFold**
  splits used in §1.5, and compare with probes on vanilla DNABERT-2 and on RiNALMo.
- **Expected outcomes:**
  - Centre-token probe ≫ mean-pooled probe → **mean pooling is the bottleneck**; a localised
    read-out head is the fix.
  - Post-cross-attention ≫ pre-cross-attention → protein conditioning adds value and is worth
    keeping in a fine-tuned variant.
  - CORAL probes ≈ vanilla DNABERT-2 probes → CORAL's adaptation contributed nothing for this task;
    prefer a plain RNA LM backbone.
  - All probes ≈ 0.70 (the positional-one-hot level) → the embeddings carry no more than
    composition; invest in better labels rather than better models.
- **Cost:** moderate GPU + large intermediate arrays (tens of GB if saved carelessly — store only
  pooled vectors and the centre-token vector).

### E5 — Negative-definition sensitivity *(the plan's §4)*

- **Question:** how much of the measured signal (for any model) is coverage confounding?
- **Method:** rebuild evaluation subsets with rbpkit in a **new** output directory, varying one knob
  at a time: `neg_exclusion_nt` ∈ {100, 512, 2000}; negatives restricted to transcripts with
  matched expression (needs RNA-seq for HepG2/K562); negatives matched on GC decile
  (`match_composition="GC"`, already supported, `kit.py:1470`); positives filtered to
  `min_score ≥ 2` or to replicate-intersection sites. Re-run both CORAL and the one-hot baseline on
  each. Report class balance and n per subset.
- **Expected outcomes:** the baseline's 0.709 falling toward 0.6 under GC matching and expression
  matching would show how much of it is confounding; CORAL staying at ~0.48 throughout (likely,
  given §12.4) would confirm that its failure is independent of the negative definition.
- **Cost:** rbpkit re-runs are the expensive part (hours of CPU).

### E6 — Perturbation and selectivity battery, extended

- **Question:** quantify RNA-order and protein-identity sensitivity at scale.
- **Method:** scale §12.2/§12.3 from 8 to all 98 proteins and from 600 to ~5,000 windows per RBP;
  add matched-negative RNA–protein pairs and RNA swapping between RBPs; report a full 98 × 98 AUROC
  matrix and a proper variance-components model (protein, window, gene, interaction).
- **Expected outcome:** confirms §12 with tight error bars; the 98 × 98 matrix also tells us whether
  *any* protein ranks our windows well (if some unrelated protein reached 0.65, that would be a
  fascinating and exploitable anomaly).
- **Cost:** 98² × 5,000 forwards is large — subsample.

### E7 — Fine-tuning CORAL on our task *(only after E1–E4)*

- **Question:** can CORAL's backbone be adapted to nucleotide-level prediction?
- **Method:** add a localised read-out (centre-token or centre-region pooling) and fine-tune with
  LoRA on gene-disjoint training splits, per RBP and multi-RBP. Compare against (i) the one-hot
  baseline, (ii) a fine-tuned vanilla DNABERT-2, (iii) a fine-tuned RiNALMo.
- **Expected outcome:** if CORAL-with-local-head does not beat a fine-tuned vanilla RNA LM, the
  CORAL pretraining adds nothing for this task and the benchmark should say so.
- **Guard rail:** the brief is explicit — do not start this before the inference and dataset audits
  conclude. E1 is the gate.

### D7 — Figures (deferred output)

The plots requested by the plan (overlaid class logit distributions, probability histograms, per-RBP
violins, ROC and PR curves, confusion matrices, performance-vs-context-length curves) are all
derivable from data already on disk plus §10.3's table. They need one script and one output
directory; nothing new must be computed.

---

## 16 · Ranked hypotheses explaining the observed failure

Ranked by estimated contribution to the gap between 0.482 and the ~0.71 that a trivial supervised
model reaches on the same data.

| # | Hypothesis | Classification | Key evidence | Est. contribution |
|---|---|---|---|---|
| **1** | **Objective mismatch.** CORAL scores molecule-level interaction; we ask for within-molecule, nucleotide-level discrimination, with gene/region/centre-base matched negatives that remove all molecule-level signal. | **Supported scientific explanation** (code + documentation + 3 experiments) | within-gene paired AUROC **0.4850**; η²(RBP) **0.413** vs η²(gene) 0.065; centre-nt baseline 0.5001 (matching confirmed); CORAL is pair-level by design **[D]** | **Dominant** |
| **2** | **RNA-order insensitivity.** CORAL's ranking does not depend on nucleotide order, so it cannot represent a binding site at all. | **Confirmed by experiment** | dinuc-shuffle 0.513 vs original 0.518; mono-shuffle 0.504; reversed 0.495; ρ(orig, shuffled) ≤ 0.17 | **Dominant** (mechanistically the same failure as #1, measured from the other side) |
| **3** | **No pair specificity.** The wrong protein scores as well as or better than the right one. | **Confirmed by experiment** | off-diagonal mean **0.529** > diagonal **0.519**; correct protein best in 1/8 rows; LIN28B column 0.572 | **Dominant** |
| **4** | **Architectural read-out.** Mean pooling over ~40 BPE tokens plus a position-free head cannot express "this nucleotide is bound". | **Supported scientific explanation** | 40 tokens/201 nt **[M]**; attention localisation ≤ 0.517 **[R]**; but shortening to 101 nt does not help (0.509) → secondary, not primary | **Large, partly inseparable from #1** |
| **5** | **Distribution shift (biotype + fragment).** 90.3% intronic pre-mRNA 201-nt excerpts vs a training set of whole, mostly annotated/crystallised RNAs. | **Supported scientific explanation**, magnitude **unquantified (blocked)** | 5′UTR 0.5377 > intron 0.4807 **[M]**; length ablation 101–1001 flat **[M]**; training RNA length distribution **unknown** | Moderate |
| **6** | **Label noise and coverage-confounded negatives.** Single-read positives; negatives are read deserts, 9–23% of which are bound in the other cell line. | **Confirmed dataset issue** | 94.1% of PTBP1 positives have count 1; nearest-site median 768 nt; 81.5% of positives have ≥1 neighbouring crosslink; cross-cell-line contamination table (§7.4) | Moderate — caps *any* model, and inflates the baselines; does **not** explain CORAL specifically |
| **7** | **Training-time shortcut learning** on re-paired negatives and node degree. | **Supported scientific explanation**, **unproven** (needs E1/E2 baselines) | CORAL's negatives are re-paired molecules with λ=0.5 degree correction **[D]**; consistent with #2 and #3 | Plausible root cause of #2/#3 |
| **8** | **Protein unfamiliarity.** | **Confirmed small effect, not a cause** | seen 0.4916 vs unseen 0.4747, p = 0.014 — **both at chance** | Negligible |
| **9** | **Implementation bug** (wrong checkpoint, missing weights, bad masks/pooling, cache without LoRA, batch/padding effects, misalignment, bad thresholding). | **Ruled out** | checkpoint = Zenodo v3 by hash; LoRA norms non-zero; predictions reproduce to 6e-6; batch-invariant to 5e-5; cache = fresh to 2e-6; row-for-row aligned; AUROC from continuous scores | **None** |
| **10** | **Data-preparation error** (assembly, coordinates, strand, centring, labels, U/T). | **Ruled out** | 1,274/1,274 genome reconstructions exact; 100% GFF coordinate agreement; `label == is_crosslinked`; 0 non-`ACGTN` | **None** |
| **11** | **GC / complexity / length confounding of CORAL's own scores.** | **Ruled out** | ρ(logit, GC) = +0.019; AUROC within GC quintiles 0.476, within token strata 0.492, within entropy deciles 0.483 | **None** |
| **12** | **Mixed cell lines or replicates.** | **Ruled out as a cause** (but a reporting error to fix) | HepG2 0.4837 vs K562 0.4818 **[M]** | **None** |
| **13** | **Saturation / constant / collapsed predictions, or label inversion.** | **Ruled out** | 1.15 M unique probabilities; 0% saturated high; positives score *lower*, so the inversion is the model's | **None** |

---

## 17 · Recommended next steps

Sequenced so each step gates the next.

### Immediately (cheap, unblocks everything)

1. **Authorise the benchmark download and run E1.** Until pretrained CORAL is shown to reproduce its
   own published number with our code, every conclusion here carries the caveat "unless there is a
   defect that only shows on long RNAs". The download is ~442 MiB and the scoring is minutes.
2. **Run E2 on the same predictions** to obtain CORAL's training RNA length distribution and its
   length-stratified performance. This is the most important missing number in this report.
3. **Correct the metric framing in the project's own reporting.** Lead with ROC-AUC and AUPRC; keep
   macro-F1 at threshold 0.5 only as a secondary number, with the note that the oracle per-RBP
   threshold reaches just 0.506 balanced accuracy. State plainly that the set pools HepG2 and K562,
   replicate 1.

### Next (decides the benchmark's design)

4. **Run E3 (transcript-level re-framing).** This is the fair test of CORAL and, I expect, the
   headline result worth publishing: *CORAL works at the level it was trained on and does not
   transfer to nucleotide resolution.*
5. **Run E4 (probes).** If a centre-token probe substantially beats the mean-pooled probe, the fix
   is architectural and cheap; if CORAL probes match vanilla DNABERT-2, drop CORAL as a backbone for
   this task.

### Then (fixes the dataset for everyone)

6. **Run E5 (negative-definition sensitivity)**, specifically with GC-decile matching
   (`match_composition="GC"`, already implemented) and expression matching. The one-hot baseline's
   0.709 is almost certainly inflated by the coverage confounder, and the benchmark should quote a
   confounder-controlled number.
7. **Strengthen the positives.** Peak calling with input normalisation, or at minimum
   `min_score ≥ 2` and replicate intersection. The 0.03 replicate Jaccard **[R]** means a strict
   intersection will be small; a count threshold is the pragmatic middle.
8. **Report the cell-line label-noise ceiling.** The 9–23% cross-cell-line contamination (§7.4)
   should become a stated upper bound on achievable sequence-only performance.

### Only after 1–5

9. **E7 (fine-tuning)**, with a localised read-out head and gene-disjoint splits, always benchmarked
   against a fine-tuned vanilla RNA LM.

### Code hygiene (no behaviour change)

10. Reconcile the head-index docstring in `inference.py::process_attention_scores` (heads `[1, 2]` in
    code vs `[0, 7]` in the docstring), and prefer reading `selected_heads.json`.
11. Add the two regression tests described in §4.3 (assert no unexpected/missing PEFT keys; assert a
    known trained tensor differs from its initialisation). These are the tests the brief asks for
    in connection with the one confirmed code-level defect class.

### What not to do

- Do not fine-tune CORAL before E1 completes.
- Do not interpret the attention-localisation numbers (≤ 0.517) as evidence of localisation.
- Do not build subsets B or C expecting a different answer: B is already the current set, and C
  needs peak calls we do not have (§7.2).

---

## 18 · Remaining uncertainties and blockers

### Blockers

| ID | Blocker | What it prevents | Resolution |
|---|---|---|---|
| **B1** | CORAL benchmark archive not on disk (read-only constraint) | E1, E2, all training-set statistics, per-source attribution, biotypes, organisms, per-protein degree, homologue analysis, the plan's shortcut baselines on CORAL's splits | `bash scripts/download_data.sh` (~442 MiB; refuses to overwrite) |
| **B2** | No eCLIP **peak** calls in `projects/rna_benchmark` | subset C; any peak-overlap statistic for negatives | download ENCODE narrowPeak / run CLIPper with input normalisation |
| **B3** | No RNA-seq expression table for HepG2/K562 found during this audit | expression-matched negatives; testing the coverage confounder directly | locate or download matched ENCODE RNA-seq |
| **B4** | No new files may be created | all figures, all probe experiments, all saved intermediate representations | authorise `results/coral_diagnostics/` + a scripts directory |
| **B5** | Cell-line directory is spelled `K652` on disk | nothing (cosmetic), but it will trip future scripts | note in `docs/DATA.md` |

### Open scientific uncertainties

| ID | Uncertainty | Why it matters | How to resolve |
|---|---|---|---|
| **U1** | **Why is the bias *negative* rather than exactly 0.5?** 72/98 RBPs below chance, 60 with CIs entirely below, yet controlling for GC, token count and 3-mer entropy does not remove it. | A systematic inversion implies a real anti-correlated feature we have not identified. It could point to a residual data artefact. | Fit a per-RBP model of the logit on a wide feature battery (dinucleotide and 3-mer frequencies, repeat/low-complexity annotation, distance to splice sites, conservation, mappability) and check whether the inversion disappears in the residual; then test whether the surviving feature differs between classes. |
| **U2** | How far does CORAL's training RNA length distribution overlap 201 nt? | Determines whether length shift is a co-cause or a side issue. | E2 (needs B1). |
| **U3** | Does CORAL work on *our* RBPs at transcript level? | Decides whether this is "wrong question" or "model does not transfer". | E3. |
| **U4** | Is binding information present in CORAL's internal representations? | Decides whether to fix the head or drop the backbone. | E4. |
| **U5** | How much of the one-hot baseline's 0.709 is coverage/mappability confounding rather than binding? | The benchmark's headline baseline depends on this. | E5 (needs B3). |
| **U6** | Did CORAL learn degree/molecule-type shortcuts in training? | Affects how CORAL should be cited and used in general. | the plan's baselines on CORAL's own splits (needs B1). |
| **U7** | Homologue-level (not exact-sequence) overlap between our RBPs and CORAL's training proteins. | Refines §9.3. | MMseqs2 against the released set (needs B1). |
| **U8** | Isoform correctness of the protein inputs. | Small risk, easily excluded. | compare cell-line-specific isoform expression against the canonical choice. |

### Explicitly not claimed

I did **not** run: any training or fine-tuning; any inference on CORAL's own benchmark; any
probe or baseline on CORAL's training splits; any peak-overlap or expression-matched analysis; any
figure. Where the plan asked for those, this report states the method and the expected
interpretation instead, and the corresponding rows above are marked **[P]** or **Unresolved due to
missing information**. No number in this report is estimated, extrapolated or imputed.

---

## Appendix A — reproducible commands

All diagnostics ran as short SLURM jobs that printed to stdout and wrote nothing to disk. Python was
invoked with `-I -B` (isolated, no bytecode) from
`/storage/research/dbmr_luisierlab/temp/the collaborator/code/CS-433-RNA-LM/.conda/envs/coral/bin/python`.
I verified afterwards with `find … -newermt` that no `.pyc` or other file was created in the
environment or in either read-only tree.

CPU jobs (`--account=gratis --partition=epyc2 --nodes=1 --ntasks=1`):

| Job name | Resources | Computed |
|---|---|---|
| `rrb-coral-diag` | 8 cpu, 48 G, 30 min | alignment check, score distribution, per-RBP summary (§6.8, §8.2) |
| `rrb-coral-diag2` | 16 cpu, 64 G, 50 min | composition by class, Spearman(logit, feature), unsupervised feature AUROC, GC-quintile stratification, cell-line/region stratification, within-gene paired AUROC, η² decomposition, identical-window cross-protein spread, supervised baselines with 5-fold `GroupKFold` by gene (§1.5, §6.5, §6.7, §7.6, §12.4, §14.2) |
| `rrb-coral-diag3` | 8 cpu, 32 G, 20 min | 3-mer entropy, longest homopolymer, token-count and entropy stratification (§7.6, §12.4) |
| `rrb-coral-perrbp` | 4 cpu, 24 G, 15 min | per-RBP confusion matrices, MCC, sensitivity/specificity, oracle thresholds, Appendix B (§8.4–§8.6) |
| `rrb-coral-genome` | 2 cpu, 8 G, 15 min | genome reconstruction of 1,274 + 480 windows via FASTA random access (§6.2) |
| `rrb-coral-gff` | 2 cpu, 24 G, 15 min | coordinate convention, crosslink counts, negative distances (§6.3, §7.2, §7.3) |
| `rrb-coral-negaudit` | 4 cpu, 48 G, 20 min | cross-cell-line and other-RBP crosslink overlap (§7.4, §7.5) |

GPU job (`--partition=gpu --gres=gpu:rtx4090:1 --qos=job_gpu_preemptable`, 4 cpu, 32 G, 55 min),
environment `HF_HOME=…/CS-433-RNA-LM/.cache/huggingface HF_HUB_OFFLINE=1 TRANSFORMERS_OFFLINE=1
HF_MODULES_CACHE=$TMPDIR/hfmod_$SLURM_JOB_ID TOKENIZERS_PARALLELISM=false`, seed 42:

| Block | Content |
|---|---|
| **E0** | 3 × 3 scoring of `examples/sample_pairs.csv` (§12.5) |
| **E1** | reproduction of stored probabilities + batch-size 1/7/32 invariance, 8 RBPs × 600 sites (§1.2) |
| **E2** | context-length ablation L101/201/401/801/1001 on sites common to all lengths (§10.3) |
| **E3** | 8 × 8 protein-swap AUROC matrix, cross-protein Spearman, variance decomposition (§12.2) |
| **E4** | mononucleotide shuffle, Altschul–Erickson dinucleotide shuffle, reversal (§12.3) |
| **E5** | fresh LoRA-ESM-2 vs cached protein states for PTBP1 (§5.1) |

Model loading used in every GPU block:

```python
cfg   = CoralConfig(rna_encoder_checkpoint=f"{CORAL}/DNABERT-2-117M",
                    protein_encoder_checkpoint="facebook/esm2_t30_150M_UR50D")
model = PeftModel.from_pretrained(CoralPretraining(config=cfg),
                                  f"{CORAL}/checkpoints/coral-epoch-9"
         ).merge_and_unload().to("cuda").eval()      # float32, TF32 off
```

Note for reproduction: the `gratis` QoS has no free GPU allocation, so the GPU job must be submitted
with `--qos=job_gpu_preemptable`, which SLURM redirects to the `gpu-invest` partition.

Data sources read (never written):

- predictions `…/CORAL/results/eclip_l201_test_attention_profiles/<RBP>/part-*.parquet`
- metrics `…/CORAL/results/eclip_l201_test_classification_metrics/{metrics.csv,report.md}`
- attention `…/CORAL/results/eclip_l201_attention_localization/{metrics.csv,README.md}`
- windows `…/sequences/L{101,201,401,801,1001}/<RBP>/test.parquet`
- window reports `…/sequences/reports/L201/test/{config.yaml,summary.csv}`
- rbpkit reports `…/clip_processed/eCLIP_{HepG2,K562}/<RBP>/rep{1,2}_report.json`
- proteins `…/protein_embedding_esm2raw/data/rbp_proteins_esm2_input{.fasta,_metadata.csv}`
- protein states `…/CORAL/protein_embedding/coral_finetuned_esm2_states.pt(.json)`
- genome `/storage/research/dbmr_luisierlab/group/genomics/annotation/hg38/GENCODE/GRCh38.p14.genome.fa(.fai)`
- raw crosslinks `/storage/research/dbmr_luisierlab/group/genomics/CLIP_for_raphaelle/hg38/eCLIP/{HepG2,K652}/*.unique.single_end.xl.sum.gff`
- CORAL code, checkpoint and logs under `/storage/research/dbmr_luisierlab/temp/the collaborator/`

---

## Appendix B — full per-RBP results table

**[M]** Recomputed from the saved predictions; ROC-AUC CIs are the project's own gene-cluster
bootstrap **[R]**. "median logit +/−" is the median logit of positives and of negatives: the pair is
the clearest single view of the mild, systematic inversion. Sorted by ROC-AUC.

| RBP | cell line(s) | n | AUROC [95% CI] | AUPRC | macro-F1 | bal. acc | MCC | sens | spec | frac pred + | mean P | median logit + / − |
|---|---|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| KHDRBS1 | K562 | 7308 | 0.409 [0.393, 0.425] | 0.446 | 0.361 | 0.491 | -0.041 | 0.039 | 0.943 | 0.048 | 0.159 | -2.43 / -1.93 |
| TRA2A | HepG2+K562 | 16592 | 0.419 [0.409, 0.429] | 0.447 | 0.413 | 0.456 | -0.105 | 0.185 | 0.727 | 0.229 | 0.315 | -1.18 / -0.78 |
| UCHL5 | HepG2+K562 | 10474 | 0.423 [0.410, 0.436] | 0.447 | 0.360 | 0.490 | -0.048 | 0.039 | 0.940 | 0.049 | 0.121 | -3.28 / -2.74 |
| CDC40 | HepG2 | 6482 | 0.440 [0.421, 0.458] | 0.458 | 0.433 | 0.461 | -0.086 | 0.239 | 0.683 | 0.278 | 0.318 | -1.29 / -0.81 |
| EIF3D | HepG2 | 4530 | 0.443 [0.425, 0.461] | 0.455 | 0.390 | 0.464 | -0.099 | 0.115 | 0.814 | 0.150 | 0.226 | -1.99 / -1.57 |
| NKRF | HepG2 | 5360 | 0.446 [0.429, 0.461] | 0.456 | 0.424 | 0.459 | -0.094 | 0.210 | 0.708 | 0.251 | 0.291 | -1.59 / -1.12 |
| MTPAP | K562 | 5370 | 0.447 [0.430, 0.463] | 0.455 | 0.335 | 0.498 | -0.026 | 0.003 | 0.993 | 0.005 | 0.050 | -4.28 / -3.97 |
| SF3A3 | HepG2 | 9200 | 0.448 [0.434, 0.461] | 0.453 | 0.381 | 0.472 | -0.087 | 0.088 | 0.857 | 0.115 | 0.187 | -2.40 / -2.03 |
| DDX24 | K562 | 6702 | 0.449 [0.433, 0.464] | 0.472 | 0.458 | 0.482 | -0.040 | 0.272 | 0.692 | 0.290 | 0.374 | -0.63 / -0.43 |
| DDX6 | HepG2+K562 | 17624 | 0.450 [0.440, 0.459] | 0.471 | 0.418 | 0.489 | -0.030 | 0.139 | 0.839 | 0.150 | 0.285 | -1.15 / -0.96 |
| CPSF6 | K562 | 8494 | 0.451 [0.437, 0.465] | 0.461 | 0.362 | 0.492 | -0.038 | 0.041 | 0.942 | 0.049 | 0.143 | -2.63 / -2.32 |
| PPIG | HepG2 | 5614 | 0.453 [0.435, 0.470] | 0.478 | 0.394 | 0.500 | +0.000 | 0.082 | 0.918 | 0.082 | 0.199 | -1.94 / -1.67 |
| GRWD1 | HepG2 | 4378 | 0.453 [0.431, 0.475] | 0.465 | 0.336 | 0.496 | -0.040 | 0.005 | 0.987 | 0.009 | 0.051 | -4.61 / -4.28 |
| METAP2 | K562 | 6900 | 0.456 [0.440, 0.471] | 0.472 | 0.430 | 0.486 | -0.037 | 0.174 | 0.798 | 0.188 | 0.266 | -1.54 / -1.21 |
| LARP7 | HepG2+K562 | 24008 | 0.456 [0.448, 0.464] | 0.471 | 0.437 | 0.475 | -0.058 | 0.215 | 0.736 | 0.239 | 0.319 | -1.09 / -0.84 |
| BCCIP | HepG2 | 9268 | 0.457 [0.442, 0.473] | 0.463 | 0.421 | 0.472 | -0.070 | 0.174 | 0.770 | 0.202 | 0.268 | -1.60 / -1.30 |
| GTF2F1 | HepG2+K562 | 16042 | 0.457 [0.447, 0.466] | 0.466 | 0.444 | 0.474 | -0.060 | 0.244 | 0.704 | 0.270 | 0.310 | -1.46 / -1.11 |
| YWHAG | K562 | 9584 | 0.457 [0.441, 0.471] | 0.468 | 0.348 | 0.496 | -0.025 | 0.019 | 0.973 | 0.023 | 0.096 | -3.34 / -3.03 |
| CSTF2 | HepG2 | 7742 | 0.457 [0.442, 0.472] | 0.476 | 0.405 | 0.492 | -0.026 | 0.109 | 0.874 | 0.118 | 0.269 | -1.21 / -1.02 |
| HNRNPA1 | HepG2+K562 | 17184 | 0.458 [0.447, 0.469] | 0.465 | 0.472 | 0.473 | -0.055 | 0.516 | 0.430 | 0.543 | 0.517 | 0.08 / 0.37 |
| NPM1 | K562 | 11328 | 0.459 [0.437, 0.477] | 0.464 | 0.407 | 0.478 | -0.061 | 0.132 | 0.823 | 0.154 | 0.209 | -2.36 / -2.06 |
| ZNF622 | K562 | 5278 | 0.459 [0.441, 0.475] | 0.468 | 0.407 | 0.473 | -0.072 | 0.139 | 0.808 | 0.166 | 0.230 | -1.98 / -1.66 |
| DDX55 | HepG2+K562 | 14106 | 0.460 [0.450, 0.470] | 0.477 | 0.419 | 0.486 | -0.038 | 0.147 | 0.825 | 0.161 | 0.297 | -1.06 / -0.90 |
| LSM11 | HepG2+K562 | 14132 | 0.460 [0.449, 0.471] | 0.469 | 0.375 | 0.487 | -0.049 | 0.063 | 0.911 | 0.076 | 0.145 | -2.88 / -2.63 |
| SRSF7 | HepG2+K562 | 16764 | 0.461 [0.449, 0.471] | 0.479 | 0.470 | 0.474 | -0.053 | 0.391 | 0.557 | 0.417 | 0.439 | -0.37 / -0.18 |
| SUPV3L1 | HepG2 | 10096 | 0.462 [0.449, 0.475] | 0.465 | 0.363 | 0.489 | -0.047 | 0.044 | 0.935 | 0.054 | 0.182 | -1.92 / -1.75 |
| TROVE2 | HepG2+K562 | 16564 | 0.462 [0.451, 0.473] | 0.468 | 0.473 | 0.473 | -0.054 | 0.497 | 0.449 | 0.524 | 0.489 | -0.01 / 0.16 |
| U2AF2 | HepG2+K562 | 16096 | 0.462 [0.451, 0.475] | 0.474 | 0.470 | 0.471 | -0.058 | 0.414 | 0.529 | 0.442 | 0.442 | -0.40 / -0.14 |
| GNL3 | K562 | 10794 | 0.464 [0.449, 0.478] | 0.464 | 0.351 | 0.489 | -0.056 | 0.027 | 0.951 | 0.038 | 0.097 | -3.59 / -3.31 |
| DGCR8 | K562 | 9622 | 0.464 [0.449, 0.478] | 0.472 | 0.405 | 0.483 | -0.050 | 0.121 | 0.844 | 0.139 | 0.202 | -2.33 / -2.07 |
| IGF2BP1 | HepG2+K562 | 13166 | 0.465 [0.453, 0.476] | 0.483 | 0.464 | 0.475 | -0.053 | 0.331 | 0.618 | 0.357 | 0.379 | -0.91 / -0.64 |
| SND1 | HepG2+K562 | 13506 | 0.465 [0.454, 0.475] | 0.468 | 0.397 | 0.478 | -0.065 | 0.112 | 0.844 | 0.134 | 0.211 | -2.03 / -1.78 |
| XRCC6 | HepG2+K562 | 15156 | 0.466 [0.455, 0.477] | 0.471 | 0.414 | 0.481 | -0.051 | 0.143 | 0.820 | 0.162 | 0.232 | -1.87 / -1.64 |
| SRSF1 | HepG2+K562 | 12378 | 0.466 [0.452, 0.478] | 0.479 | 0.478 | 0.478 | -0.045 | 0.481 | 0.475 | 0.503 | 0.480 | -0.10 / 0.11 |
| EIF4G2 | K562 | 9244 | 0.467 [0.448, 0.485] | 0.461 | 0.363 | 0.473 | -0.098 | 0.057 | 0.889 | 0.084 | 0.152 | -2.76 / -2.56 |
| PPIL4 | K562 | 6610 | 0.468 [0.450, 0.488] | 0.486 | 0.365 | 0.502 | +0.013 | 0.038 | 0.967 | 0.035 | 0.101 | -3.46 / -3.22 |
| XRN2 | HepG2+K562 | 17412 | 0.469 [0.459, 0.478] | 0.474 | 0.369 | 0.494 | -0.028 | 0.050 | 0.937 | 0.056 | 0.131 | -2.92 / -2.70 |
| KHSRP | K562 | 6144 | 0.469 [0.450, 0.488] | 0.472 | 0.370 | 0.490 | -0.042 | 0.054 | 0.925 | 0.065 | 0.134 | -2.91 / -2.69 |
| GPKOW | K562 | 9930 | 0.469 [0.457, 0.481] | 0.474 | 0.411 | 0.482 | -0.051 | 0.136 | 0.828 | 0.154 | 0.223 | -2.01 / -1.77 |
| HNRNPM | HepG2+K562 | 23524 | 0.470 [0.460, 0.481] | 0.469 | 0.378 | 0.483 | -0.061 | 0.072 | 0.894 | 0.089 | 0.159 | -2.69 / -2.51 |
| HNRNPUL1 | HepG2+K562 | 16456 | 0.470 [0.459, 0.482] | 0.481 | 0.374 | 0.497 | -0.015 | 0.053 | 0.940 | 0.057 | 0.137 | -2.71 / -2.50 |
| GRSF1 | HepG2 | 9390 | 0.471 [0.458, 0.484] | 0.478 | 0.349 | 0.498 | -0.017 | 0.020 | 0.976 | 0.022 | 0.075 | -3.93 / -3.75 |
| HNRNPU | HepG2+K562 | 17672 | 0.471 [0.463, 0.480] | 0.497 | 0.416 | 0.506 | +0.019 | 0.114 | 0.898 | 0.108 | 0.208 | -1.93 / -1.73 |
| NSUN2 | K562 | 12864 | 0.472 [0.462, 0.483] | 0.477 | 0.402 | 0.488 | -0.036 | 0.108 | 0.868 | 0.120 | 0.236 | -1.54 / -1.37 |
| CSTF2T | HepG2+K562 | 13696 | 0.472 [0.460, 0.485] | 0.495 | 0.460 | 0.497 | -0.007 | 0.234 | 0.761 | 0.237 | 0.346 | -0.68 / -0.56 |
| RBFOX2 | HepG2+K562 | 15272 | 0.473 [0.460, 0.485] | 0.492 | 0.477 | 0.478 | -0.044 | 0.514 | 0.442 | 0.536 | 0.509 | 0.05 / 0.22 |
| AKAP8L | K562 | 6390 | 0.473 [0.458, 0.488] | 0.487 | 0.404 | 0.499 | -0.004 | 0.100 | 0.898 | 0.101 | 0.202 | -1.97 / -1.79 |
| RBM15 | HepG2+K562 | 15230 | 0.473 [0.463, 0.482] | 0.488 | 0.371 | 0.500 | +0.002 | 0.046 | 0.954 | 0.046 | 0.143 | -2.49 / -2.34 |
| PUS1 | K562 | 9786 | 0.473 [0.460, 0.487] | 0.476 | 0.352 | 0.496 | -0.023 | 0.024 | 0.968 | 0.028 | 0.087 | -3.54 / -3.39 |
| NONO | K562 | 7190 | 0.475 [0.457, 0.492] | 0.494 | 0.484 | 0.484 | -0.031 | 0.446 | 0.522 | 0.462 | 0.466 | -0.35 / -0.12 |
| NOL12 | HepG2 | 8544 | 0.476 [0.462, 0.489] | 0.478 | 0.350 | 0.494 | -0.036 | 0.024 | 0.964 | 0.030 | 0.103 | -3.35 / -3.21 |
| DDX3X | HepG2+K562 | 16186 | 0.477 [0.467, 0.488] | 0.493 | 0.455 | 0.501 | +0.002 | 0.211 | 0.790 | 0.210 | 0.267 | -1.65 / -1.49 |
| HLTF | K562 | 7940 | 0.479 [0.464, 0.495] | 0.482 | 0.419 | 0.487 | -0.036 | 0.146 | 0.828 | 0.159 | 0.237 | -1.72 / -1.63 |
| FKBP4 | HepG2 | 10180 | 0.480 [0.467, 0.492] | 0.476 | 0.361 | 0.488 | -0.052 | 0.042 | 0.935 | 0.053 | 0.112 | -3.42 / -3.31 |
| EFTUD2 | HepG2+K562 | 16876 | 0.480 [0.470, 0.492] | 0.477 | 0.343 | 0.494 | -0.039 | 0.015 | 0.974 | 0.020 | 0.088 | -3.54 / -3.42 |
| AGGF1 | HepG2+K562 | 14074 | 0.481 [0.469, 0.494] | 0.503 | 0.418 | 0.508 | +0.027 | 0.115 | 0.901 | 0.107 | 0.194 | -2.14 / -1.95 |
| IGF2BP2 | K562 | 5512 | 0.481 [0.464, 0.498] | 0.502 | 0.470 | 0.489 | -0.024 | 0.302 | 0.676 | 0.313 | 0.334 | -1.24 / -1.00 |
| FXR1 | K562 | 5794 | 0.483 [0.468, 0.499] | 0.491 | 0.397 | 0.502 | +0.009 | 0.084 | 0.921 | 0.081 | 0.189 | -1.99 / -1.89 |
| DDX42 | K562 | 9284 | 0.484 [0.471, 0.496] | 0.497 | 0.437 | 0.501 | +0.004 | 0.163 | 0.839 | 0.162 | 0.293 | -1.02 / -0.98 |
| SRSF9 | HepG2 | 8836 | 0.485 [0.472, 0.500] | 0.502 | 0.402 | 0.507 | +0.026 | 0.087 | 0.927 | 0.080 | 0.173 | -2.25 / -2.17 |
| TARDBP | K562 | 10596 | 0.486 [0.473, 0.499] | 0.492 | 0.422 | 0.495 | -0.015 | 0.141 | 0.848 | 0.146 | 0.240 | -1.65 / -1.58 |
| DDX59 | HepG2 | 7912 | 0.487 [0.473, 0.502] | 0.495 | 0.391 | 0.502 | +0.006 | 0.076 | 0.927 | 0.074 | 0.173 | -2.13 / -2.05 |
| FMR1 | K562 | 6638 | 0.490 [0.470, 0.509] | 0.493 | 0.426 | 0.499 | -0.003 | 0.142 | 0.856 | 0.143 | 0.200 | -2.35 / -2.37 |
| FXR2 | K562 | 5140 | 0.493 [0.471, 0.514] | 0.511 | 0.427 | 0.507 | +0.022 | 0.132 | 0.883 | 0.125 | 0.216 | -1.81 / -1.79 |
| FUBP3 | HepG2 | 11454 | 0.494 [0.482, 0.505] | 0.496 | 0.364 | 0.498 | -0.010 | 0.038 | 0.958 | 0.040 | 0.107 | -3.18 / -3.11 |
| SFPQ | HepG2 | 13226 | 0.494 [0.479, 0.508] | 0.498 | 0.495 | 0.496 | -0.008 | 0.548 | 0.444 | 0.552 | 0.538 | 0.32 / 0.35 |
| BUD13 | HepG2+K562 | 12002 | 0.495 [0.484, 0.506] | 0.495 | 0.347 | 0.499 | -0.010 | 0.016 | 0.981 | 0.018 | 0.064 | -4.32 / -4.29 |
| SBDS | K562 | 11698 | 0.495 [0.482, 0.508] | 0.511 | 0.354 | 0.504 | +0.026 | 0.023 | 0.984 | 0.019 | 0.036 | -6.35 / -6.28 |
| AARS | K562 | 13120 | 0.498 [0.484, 0.510] | 0.514 | 0.360 | 0.507 | +0.046 | 0.028 | 0.985 | 0.022 | 0.049 | -5.27 / -5.19 |
| SMNDC1 | HepG2+K562 | 19230 | 0.498 [0.488, 0.507] | 0.506 | 0.433 | 0.508 | +0.024 | 0.145 | 0.872 | 0.137 | 0.195 | -2.44 / -2.38 |
| NCBP2 | HepG2+K562 | 16776 | 0.498 [0.488, 0.508] | 0.504 | 0.363 | 0.501 | +0.008 | 0.035 | 0.968 | 0.034 | 0.095 | -3.27 / -3.27 |
| FTO | K562 | 7928 | 0.499 [0.487, 0.512] | 0.500 | 0.508 | 0.508 | +0.016 | 0.494 | 0.522 | 0.486 | 0.470 | -0.02 / -0.09 |
| RBM22 | HepG2+K562 | 19050 | 0.500 [0.491, 0.510] | 0.507 | 0.431 | 0.507 | +0.019 | 0.142 | 0.872 | 0.135 | 0.205 | -2.11 / -2.11 |
| IGF2BP3 | HepG2 | 6024 | 0.502 [0.485, 0.518] | 0.530 | 0.496 | 0.498 | -0.004 | 0.440 | 0.556 | 0.442 | 0.434 | -0.37 / -0.35 |
| QKI | HepG2+K562 | 21756 | 0.502 [0.492, 0.512] | 0.504 | 0.503 | 0.503 | +0.006 | 0.527 | 0.479 | 0.524 | 0.481 | 0.10 / 0.09 |
| RPS5 | HepG2+K562 | 20676 | 0.502 [0.492, 0.513] | 0.510 | 0.347 | 0.503 | +0.024 | 0.014 | 0.991 | 0.012 | 0.029 | -6.03 / -6.06 |
| DKC1 | HepG2 | 10890 | 0.503 [0.484, 0.522] | 0.501 | 0.404 | 0.499 | -0.003 | 0.100 | 0.898 | 0.101 | 0.177 | -2.27 / -2.33 |
| HNRNPC | HepG2 | 5842 | 0.503 [0.485, 0.521] | 0.503 | 0.435 | 0.497 | -0.009 | 0.167 | 0.826 | 0.170 | 0.280 | -1.19 / -1.18 |
| U2AF1 | HepG2+K562 | 14834 | 0.504 [0.492, 0.516] | 0.506 | 0.387 | 0.502 | +0.007 | 0.070 | 0.934 | 0.068 | 0.217 | -1.51 / -1.52 |
| SF3B4 | HepG2+K562 | 18132 | 0.506 [0.496, 0.517] | 0.503 | 0.348 | 0.499 | -0.008 | 0.017 | 0.981 | 0.018 | 0.075 | -3.62 / -3.64 |
| FASTKD2 | HepG2+K562 | 16126 | 0.506 [0.496, 0.517] | 0.503 | 0.349 | 0.499 | -0.010 | 0.019 | 0.978 | 0.021 | 0.056 | -4.60 / -4.68 |
| ZRANB2 | K562 | 11096 | 0.506 [0.493, 0.520] | 0.509 | 0.379 | 0.505 | +0.024 | 0.055 | 0.955 | 0.050 | 0.113 | -3.28 / -3.32 |
| TAF15 | HepG2+K562 | 14458 | 0.510 [0.498, 0.522] | 0.508 | 0.491 | 0.506 | +0.013 | 0.678 | 0.334 | 0.672 | 0.564 | 0.39 / 0.36 |
| LARP4 | HepG2+K562 | 17938 | 0.514 [0.502, 0.526] | 0.514 | 0.503 | 0.508 | +0.016 | 0.410 | 0.607 | 0.401 | 0.424 | -0.22 / -0.27 |
| SAFB2 | K562 | 6900 | 0.517 [0.501, 0.534] | 0.518 | 0.390 | 0.504 | +0.018 | 0.072 | 0.937 | 0.067 | 0.157 | -2.27 / -2.38 |
| RPS11 | K562 | 10726 | 0.518 [0.504, 0.532] | 0.534 | 0.376 | 0.510 | +0.053 | 0.047 | 0.973 | 0.037 | 0.056 | -5.59 / -5.70 |
| YBX3 | K562 | 4168 | 0.520 [0.495, 0.544] | 0.524 | 0.504 | 0.516 | +0.033 | 0.358 | 0.673 | 0.343 | 0.385 | -0.50 / -0.62 |
| SLBP | K562 | 10692 | 0.521 [0.508, 0.534] | 0.515 | 0.415 | 0.504 | +0.012 | 0.115 | 0.893 | 0.111 | 0.171 | -2.55 / -2.76 |
| SERBP1 | K562 | 11690 | 0.525 [0.505, 0.544] | 0.519 | 0.400 | 0.501 | +0.003 | 0.091 | 0.911 | 0.090 | 0.161 | -2.50 / -2.75 |
| AUH | HepG2+K562 | 19296 | 0.527 [0.518, 0.536] | 0.524 | 0.334 | 0.500 | -0.008 | 0.001 | 0.999 | 0.001 | 0.013 | -5.85 / -6.01 |
| SUB1 | HepG2 | 8924 | 0.532 [0.516, 0.551] | 0.531 | 0.416 | 0.512 | +0.043 | 0.107 | 0.918 | 0.094 | 0.148 | -2.88 / -3.17 |
| ILF3 | HepG2+K562 | 15010 | 0.533 [0.522, 0.543] | 0.519 | 0.508 | 0.518 | +0.037 | 0.378 | 0.658 | 0.360 | 0.402 | -0.34 / -0.46 |
| TIA1 | HepG2+K562 | 15524 | 0.538 [0.526, 0.550] | 0.539 | 0.432 | 0.518 | +0.058 | 0.128 | 0.909 | 0.110 | 0.172 | -2.43 / -2.75 |
| LIN28B | HepG2+K562 | 16004 | 0.540 [0.530, 0.550] | 0.546 | 0.531 | 0.533 | +0.066 | 0.476 | 0.589 | 0.443 | 0.457 | -0.15 / -0.53 |
| HNRNPK | HepG2+K562 | 20598 | 0.546 [0.537, 0.556] | 0.545 | 0.423 | 0.518 | +0.063 | 0.111 | 0.925 | 0.093 | 0.199 | -1.77 / -2.01 |
| PCBP2 | HepG2 | 10530 | 0.549 [0.537, 0.563] | 0.552 | 0.413 | 0.519 | +0.073 | 0.094 | 0.944 | 0.075 | 0.152 | -2.41 / -2.69 |
| EWSR1 | K562 | 9476 | 0.574 [0.559, 0.589] | 0.566 | 0.458 | 0.529 | +0.084 | 0.891 | 0.167 | 0.862 | 0.794 | 2.46 / 2.02 |
| PTBP1 | HepG2+K562 | 20066 | 0.581 [0.571, 0.590] | 0.574 | 0.484 | 0.540 | +0.107 | 0.211 | 0.870 | 0.170 | 0.266 | -1.13 / -1.58 |

**Macro over 98 RBPs:** ROC-AUC 0.4821 (median 0.4740), AUPRC 0.4905, macro-F1 0.4118, balanced
accuracy 0.4943, MCC −0.0157, sensitivity 0.1708, specificity 0.8178.
**Pooled over 1,170,024 windows:** ROC-AUC 0.4874, AUPRC 0.4931, macro-F1 0.4389.

*Per-RBP supervised-baseline comparisons (GC, mononucleotide, 3-mer, 4-mer, positional one-hot,
centre nucleotide, and CORAL's AUROC within GC quintiles) were computed for all 98 RBPs in the
`rrb-coral-diag2` job; the macro summary is in §1.5. The highest one-hot values are HNRNPM 0.866,
BCCIP 0.849, SRSF9 0.826, IGF2BP3 0.803 and HLTF 0.800 — all against a CORAL value of 0.457–0.502
for the same RBPs.*

---

*End of report. Nothing outside this file was created or modified during the investigation.*
