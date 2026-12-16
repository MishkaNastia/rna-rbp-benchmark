# Input data: rbpkit-processed CLIP

What `cfg.paths.clip_dir` contains, checked on 2026-12-01. Facts marked *checked* were
verified on the data; the rest comes from the rbpkit `rep*_report.json` files.

## Provenance

- Produced by rbpkit 0.1.0 on 2026-11-28, with `python -m rbpkit.prepare`, one RBP per SLURM
  array task. All 299 reports record `git_commit: null`, because the copy that ran was not a git
  checkout; its `src/` is **byte-identical** to public commit
  `e93aef9b087de534f46739480b4eae177e50834f` of `AI-for-RNA-Biology/rbpkit` (established by
  diffing the two trees, not recorded by the run). Positives: `src/rbpkit/RBP.py` `_process_gene`;
  negatives and output rows: `src/rbpkit/kit.py`. Only step 1 (`prepare`) of rbpkit was used.
- Reference: GRCh38.p14 (`GRCh38.p14.genome.fa`) and **`gencode.v44.chr_patch_hapl_scaff.annotation.gtf`**
  — the patches/haplotypes/scaffolds flavour of GENCODE v44, not the primary-assembly file that
  `conf/paths/default.yaml` uses for our own transcript models. Region BEDs (CDS 965,218;
  5'UTR 188,154; 3'UTR 225,921; intron 1,512,055 intervals) were built from that same GTF on
  2026-06-30 by a `GENECODE_feature_extractor.py` that is no longer on disk.
- Raw inputs: crosslink-count GFFs in `.../group/genomics/CLIP_for_raphaelle/hg38/`.
  eCLIP = ENCODE (`<RBP>_<rep>_<ENCSR>_<ENCFF>_<ENCFF>.unique.single_end.xl.sum.gff`; both
  replicates of an RBP share the ENCSR, so the accessions are recoverable from the file names;
  the K562 folder is spelled `K652`). iCLIP = CLIPZ-style
  `group_<id>_..._sum_G_hg38...gff`, one file per RBP, often several experiments merged.
- **The hg38 coordinates are lift-overs, not native alignments.** The GFFs were produced from
  hg19 files with CrossMap and the chain `hg19ToHg38.over.chain` (`liftOver_script.sh` next to
  them, 2026-01-08); a `*.unmap` sidecar beside each GFF records the sites that failed to lift.
  Neither the CrossMap version nor the unmapped counts are recorded anywhere.
- The ENCODE release, download date and file checksums are **not recorded anywhere**; the
  ENCSR/ENCFF accessions in the file names are the only link back to the portal.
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
- Protein embeddings (`protein_embedding/esm2_t33_650M/embedding_metadata.csv`): one row per
  CLIP RBP name, matched by `rbp_label` (111/111). `gene_symbol` holds the HGNC symbol.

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
`RBP.py` lines 3-12, 247-299 and `kit.py` 1812-1815; walk-through and proof in Part 2 of
`notebooks/01_dataset.ipynb`, which runs `src.verify.genome.check_gene_sequences`):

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
`neg_exclusion_nt 512`, `backfill false`, `replicate_sites separate`,
`match_composition null` (GC is **not** matched), `preserve_region_mix true`,
`sample_spacing_nt null`, `n_workers 8`, `multiRBP false`.

The two production configs also carry an `rbp_filter` list, which is not reproduced here
because it is derivable from the committed registry: the hg38 eCLIP rows of
`metadata/rbp_registry/rbp_manifest_availability.csv` for the cell line, intersected with the
111 RBP labels of `rbp_proteins_esm2_input_metadata.csv`, give exactly the 63 HepG2 and 77
K562 labels of the configs (*checked*, both sets equal with no differences; their union is the
98 RBPs of the benchmark).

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
- Each RBP and cell line has its own split (shared by its replicates): across RBPs and cell
  lines the splits are independent. A gene in two rep1 files is in the same split 65–68% of
  the time (all 9,730 pairs of the 140 files; QKI HepG2 vs K562: 66%), as independent
  80/10/10 splits give (*checked*). So a test gene of one RBP that another RBP's file also
  holds is a training gene there about 80% of the time, and RBPs share test genes only by
  chance (about 9%).

## Things to handle in preprocessing

- Duplicate sites: a site in two overlapping same-strand genes appears twice, same label
  (AUH rep1 train: 64 sites).
- Gene ends: negatives sit near gene ends more often than positives (within 50 nt: 0.24% vs
  0.03%, AUH rep1 train). Windows cut from `seq_col` need padding there, which would give
  away the label; take flanks from the genome instead.
- Gene length 63 nt to 2.47 Mb, so keep `seq_col` out of site tables written to disk.
