# Input data: rbpkit-processed CLIP

What `cfg.paths.clip_dir` contains, checked on 2026-12-01. Facts marked *checked* were
verified on the data; the rest comes from the rbpkit `rep*_report.json` files.

## Provenance

- Produced by rbpkit 0.1.0 (`git_commit` not recorded), 2026-11-28, from
  `/storage/research/dbmr_luisierlab/temp/misaac/results/rbpkit_hg38_eclip_usable_rigorous_no_gc/`.
- Code: `python -m rbpkit.prepare` in `/storage/research/dbmr_luisierlab/temp/misaac/code/rbpkit`
  (not a git repo; job `temp/misaac/jobs/rbpkit_prepare_usable_array.sbatch`). Positives:
  `src/rbpkit/RBP.py` `_process_gene`; negatives and output rows: `src/rbpkit/kit.py`.
- Reference: GRCh38.p14 (`.../annotation/hg38/GENCODE/GRCh38.p14.genome.fa`), GENCODE v44
  annotation, region BEDs from `.../temp/mjopiti/rbpkit/GENECODE_ANNOTATIONS_BED`.
- Raw inputs: crosslink-count GFFs in `.../group/genomics/CLIP_for_raphaelle/hg38/`.
  eCLIP = ENCODE (`<RBP>_<rep>_<ENCSR>_..._.xl.sum.gff`; the K562 folder is spelled `K652`).
  iCLIP = CLIPZ-style `group_<id>_..._sum_G_hg38...gff`, one file per RBP, often several
  experiments merged.
- All 299 reports use identical parameters (see below).

## Layout

```
clip_processed/<dataset>/<RBP>/
  rep<N>_{train,val,test}.parquet   sites per gene (see "Tables")
  rep<N>_report.json                parameters, counts, QC
  gtfs/rep<N>_{train,val,test}.gtf  same sites as the parquet files
  gtfs/<RBP>.gtf                    all sites of all replicates
```

| dataset | RBPs | replicates | cell line | size |
|---|---|---|---|---|
| `eCLIP_HepG2` | 63 | 1, 2 | HepG2 | 38 GB |
| `eCLIP_K562` | 77 | 1, 2 (HNRNPU: 1 only) | K562 | 47 GB |
| `iCLIP` | 20 | 1 | mostly HeLa or Flp-In 293; SmB: Cal51; HNRNPC, PTBP1, TDP43: not in file name | 7 GB |

- 42 RBPs are in both HepG2 and K562; 98 distinct eCLIP RBPs; 111 RBP names overall.
- iCLIP uses other names: `HUR`=ELAVL1, `TDP43`=TARDBP, `U2AF65`=U2AF2, `SMB`=SNRPB,
  `CGI99` (mapped to NUDT21 in the embedding metadata, see Open questions). With aliases,
  TARDBP and U2AF2 are also in eCLIP.
- Protein embeddings, ESM-2 (`protein_embedding_esm2raw/esm2_t33_650M/embedding_metadata.csv`,
  `paths.protein_embedding_dir`): one row per CLIP RBP name, matched by `rbp_label` (111/111).
  `gene_symbol` holds the HGNC symbol. The RBP FASTA and metadata both stages read are in
  `protein_embedding_esm2raw/data/` (`paths.protein_data_dir`).
- Protein embeddings, ProtT5 (`protein_embedding_prott5/prot_t5_xl_uniref50/`,
  `paths.protein_prott5_dir`): the same 111 RBPs in MuSIC's format, one
  `embeddings/<p_id>_protein_features.npz` per protein holding an `(L_P, 1024)` float32
  matrix (one row per residue, keyed by `p_id` = `HUMAN_<rbp_label>`), plus
  `rbp_sequences.tsv` (the `p_id`/`protein` table MuSIC reads), `embedding_metadata.csv` and
  `run.json` (model, method, device, date). 230 MB. `TARDBP`/`TDP43` and `U2AF2`/`U2AF65` are
  bit-identical pairs: 111 labels, 109 distinct proteins. Produced by
  `python -m src.embedding.prott5 +embedding=prott5`; look at them with
  `python scripts/peek_prott5.py`.

## Tables (`rep<N>_<split>.parquet`)

Same schema in all 897 files (*checked*).

| column | type | meaning |
|---|---|---|
| `gene_id` | str | GENCODE v44 gene id with version, e.g. `ENSG00000230021.10` |
| `seq_col` | str | full gene sequence (pre-mRNA, introns included), DNA alphabet, uppercase as in the FASTA, some `N` (AUH rep1 train: 13 of 10,123 genes), 5'→3' of the gene (reverse complement on −) |
| `full_coordinates` | str | `chrom:start:end:strand`, 0-based half-open gene span |
| `exon_coordinates`, `intron_coordinates` | list of `[start, end]` | genomic, 0-based half-open; union over transcripts |
| `utr5_coordinates`, `utr3_coordinates` | list of str | `chrom:start:end:strand` |
| `pos_col` | list of int | site index in `seq_col` (0-based) |
| `chrom_col`, `strand_col` | list of str | site chromosome and strand (= gene's) |
| `start_col`, `end_col` | list of int | site genomic position, 0-based half-open, 1 nt |
| `region_col` | list of str | `intron`, `CDS`, `five_prime_UTR`, `three_prime_UTR` |
| `RBP` | list of str | RBP name (= folder name) |
| `is_crosslinked` | list of bool | True = crosslink site (positive), False = matched negative |

**Two rows per gene** (*checked*): one row holds all positives of the gene, the other all
its negatives, with identical gene-level columns. Genes whose sites were all dropped keep
two empty rows (AUH rep1 val: 385 of 1,316 genes; iCLIP FUS: 36 of 1,139).

Coordinate rules (*checked* on AUH, HNRNPU K562, FUS iCLIP; confirmed in the rbpkit code,
`RBP.py` lines 3-12, 247-299 and `kit.py` 1812-1815; walk-through in
`notebooks/train_file_exploration.ipynb`):

- `seq_col` = genome[`start`:`end`], reverse-complemented on −: 150/150 genes exact.
- `pos_col = start_col − gene_start` on +, `gene_end − end_col` on −: all sites.
- `seq_col[pos_col]` = genome base at the site (oriented): 300/300.
- GTF `start` = `end` = parquet `end_col` (1-based).
- `region_col` is from the region BEDs, not from `exon/intron_coordinates`: about 3% of
  `intron` sites fall inside an exon interval of the gene (alternative exons), and a few
  CDS/UTR sites inside an intron interval. Use `region_col` as the label.

## Positives and negatives

Parameters (same for all): `seed 42`, `split_by gene`, `splits 80/10/10`, `max_pos 150000`,
`positive_selection random`, `min_score null`, `match_per_gene true`,
`match_per_gene_region true`, `match_center_base true`, `match_region_position 10`,
`neg_exclusion_nt 512`, `backfill false`, `replicate_sites separate`.

- Positives: crosslink sites from the GFF in annotated regions, randomly sampled. No score
  filter: most sites have a crosslink count of 1.
- Negatives: for each positive, one site in the same gene and region type, with the same
  center base, ≥ 512 nt from crosslink sites. Exactly 1:1 per gene and region (*checked*).
  Nearest positive in the same file is 513 nt or more away (*checked*).
- Positives without a matching negative are dropped. This removes most CDS/UTR positives
  (AUH rep1: 1,216 of 10,135 CDS kept), so the data are ~93% intronic (median; min 38%).
- Per RBP and replicate: 19.7k–70.1k positives (median ~42k), val and test ≥ 1.9k each.
- The center base cannot separate classes; window composition still differs slightly
  (report `confounders`).

## Splits

- By gene, 80/10/10. No gene in two splits (*checked*). A gene is in the same split in both
  replicates (AUH: 12,071/12,071, *checked*), so replicates can be pooled without leakage.
- Homologous genes cross splits (AUH rep1: 3,397 cross-split links; report `split_leakage`).
- Replicates are processed separately; raw-site overlap between them is low (AUH Jaccard 0.03).

## Things to handle in preprocessing

- Duplicate sites: a site in two overlapping same-strand genes appears twice, same label
  (AUH rep1 train: 64 sites).
- Gene ends: negatives sit near gene ends more often than positives (within 50 nt: 0.24% vs
  0.03%, AUH rep1 train). Windows cut from `seq_col` need padding there, which would give
  away the label; take flanks from the genome instead.
- Gene length 63 nt to 2.47 Mb, so keep `seq_col` out of site tables written to disk.
