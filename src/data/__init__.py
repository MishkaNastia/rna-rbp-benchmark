"""Data module: load the processed CLIP files and reshape them for models.

- ``discover``: list the split files under ``clip_dir`` with metadata from their paths.
- ``clip``: find and read the split files (gene-level tables).
- ``sites``: check and clean the row tables, then one row per site.
- ``gtf``: read a GTF file (rbpkit's ``gtfs/`` tracks) into a table.
- ``windows``: sequence windows around each site on the row tables, then one row per site.
- ``labels``: 0/1 model labels.
- ``metadata``: cell line, replicate and split from the source path.
- ``identifiers``: stable ``site_id``/``seq_id`` and duplicate reports.
- ``schema``: columns and dtypes of the final site table.
- ``pipeline``: steps 1-7 on whole files, one file at a time, and incremental Parquet writing.
- ``prepare``: build, validate and save one sequence set (``prepare_sequences(cfg)``); run it
  with ``python scripts/prepare_sequences.py``.
- ``sequence_set``: layout of a prepared sequence set (``<RBP>/<split>.parquet`` per RBP and
  a report folder) and its loader.
- ``validation``: source files, a complete sequence set, consistency across lengths.
- ``checks``: validation of each step on real data.
- ``profiling``: time and memory of a step.
"""

from src.data.checks import (
    check_clean_rows,
    check_experiment_metadata,
    check_files_unchanged,
    check_identifiers,
    check_ids_across_windows,
    check_input_rows,
    check_labels,
    check_processed_files,
    check_same_sites,
    check_sequence_files,
    check_window_sites,
    check_windows,
    require_checks,
)
from src.data.clip import RBPKIT_COLUMNS, load_split, split_path
from src.data.discover import (
    SplitFileInfo,
    SplitFiles,
    cell_line_of,
    dataset_dirs,
    discover_split_files,
    format_tree,
    parse_split_path,
    rbp_overlap,
    select_files,
    summarize_split_files,
)
from src.data.gtf import GTF_COLUMNS, read_gtf
from src.data.identifiers import (
    EXPERIMENT_FIELDS,
    GENOMIC_SITE_FIELDS,
    SITE_ID_FIELDS,
    SITE_ID_SCHEME,
    add_identifiers,
    duplicate_summary,
    find_duplicate_observations,
    find_identical_windows,
    find_shared_genomic_sites,
    make_site_id,
    site_id_payload,
)
from src.data.labels import add_binary_label
from src.data.metadata import METADATA_DTYPES, add_experiment_metadata
from src.data.pipeline import (
    ProcessedFile,
    ProcessedFiles,
    file_fingerprints,
    iter_process_files,
    process_file,
    process_files,
    summary_row,
    write_site_tables,
)
from src.data.prepare import (
    PreparedSequences,
    existing_outputs,
    prepare_sequences,
    select_source_files,
)
from src.data.profiling import StepStats, memory_gb, profile, reset_peak_memory
from src.data.schema import FINAL_DTYPES, arrow_schema, empty_site_table, schema_matches
from src.data.sequence_set import (
    REPORT_FILES,
    SequenceSet,
    load_sequence_set,
    rbp_file,
    rbp_files,
    read_report_csv,
)
from src.data.sites import (
    GENE_SPAN_FIELDS,
    SITE_LIST_COLS,
    check_sites_aligned,
    clean_gene_rows,
    drop_rows_without_sites,
    expected_site_offset,
    explode_sites,
    gene_spans,
)
from src.data.validation import check_across_lengths, check_sequence_set, check_source_files
from src.data.windows import (
    WINDOW_LIST_COLS,
    WindowSites,
    add_windows,
    explode_windows,
    extract_window,
    mark_site,
    shifted_window_rows,
    window_radius,
    window_summary,
)

__all__ = [
    "EXPERIMENT_FIELDS",
    "FINAL_DTYPES",
    "GENE_SPAN_FIELDS",
    "GENOMIC_SITE_FIELDS",
    "GTF_COLUMNS",
    "METADATA_DTYPES",
    "RBPKIT_COLUMNS",
    "REPORT_FILES",
    "SITE_ID_FIELDS",
    "SITE_ID_SCHEME",
    "SITE_LIST_COLS",
    "WINDOW_LIST_COLS",
    "PreparedSequences",
    "ProcessedFile",
    "ProcessedFiles",
    "SequenceSet",
    "SplitFileInfo",
    "SplitFiles",
    "StepStats",
    "WindowSites",
    "add_binary_label",
    "add_experiment_metadata",
    "add_identifiers",
    "add_windows",
    "arrow_schema",
    "cell_line_of",
    "check_across_lengths",
    "check_clean_rows",
    "check_experiment_metadata",
    "check_files_unchanged",
    "check_identifiers",
    "check_ids_across_windows",
    "check_input_rows",
    "check_labels",
    "check_processed_files",
    "check_same_sites",
    "check_sequence_files",
    "check_sequence_set",
    "check_sites_aligned",
    "check_source_files",
    "check_window_sites",
    "check_windows",
    "clean_gene_rows",
    "dataset_dirs",
    "discover_split_files",
    "drop_rows_without_sites",
    "duplicate_summary",
    "empty_site_table",
    "existing_outputs",
    "expected_site_offset",
    "explode_sites",
    "explode_windows",
    "extract_window",
    "file_fingerprints",
    "find_duplicate_observations",
    "find_identical_windows",
    "find_shared_genomic_sites",
    "format_tree",
    "gene_spans",
    "iter_process_files",
    "load_sequence_set",
    "load_split",
    "make_site_id",
    "mark_site",
    "memory_gb",
    "parse_split_path",
    "prepare_sequences",
    "process_file",
    "process_files",
    "profile",
    "rbp_file",
    "rbp_files",
    "rbp_overlap",
    "read_gtf",
    "read_report_csv",
    "require_checks",
    "reset_peak_memory",
    "schema_matches",
    "select_files",
    "select_source_files",
    "shifted_window_rows",
    "site_id_payload",
    "split_path",
    "summarize_split_files",
    "summary_row",
    "window_radius",
    "window_summary",
    "write_site_tables",
]
