"""Per-site features of P4 (stages 4, 6, 7): length and context, sequence, motifs, crosslinks.

:func:`prepare_site_features` (once) writes the GENCODE transcript models of the evaluation
genes, the parsed RBP motifs and, per training set, a composition model of the training RNAs
(logistic regression of the pair label on the RNA's k-mer frequencies). :func:`rbp_features`
(per RBP) writes ``<paths.failure_analysis_dir>/site_features/<RBP>.parquet``: one row per site
and window length of the stage-1 windows, with

- **context** (stage 4): ``gene_length`` (the pre-mRNA ``seq_col`` rbpkit cut the windows from:
  the source sequence, equal to the gene's genomic span), ``exon_union_length`` (rbpkit's merged
  exons), ``max_mature_length``/``n_transcripts`` (GENCODE transcripts of the gene),
  ``site_mature_length`` (median mature length of the transcripts with an exon holding the
  site, for sites in an exonic stage-1 region: 5'UTR, CDS or 3'UTR; NaN for intronic sites and
  for sites in no exon), ``site_exonic_any`` (the site lies in an exon of at least one GENCODE
  transcript of its gene: for an intronic site, a retained intron or an exon missing from
  rbpkit's annotation), ``site_transcript_span`` (median genomic span of the transcripts holding
  the site), ``region_length`` (length of the merged exon or intron holding
  the site), ``relative_position``, ``distance_5p``, ``distance_3p``, ``boundary_distance``,
  ``splice_distance`` (to the nearest exon-intron boundary), and per length
  ``retained_fraction`` (window / source length), ``splice_in_window`` and ``window_regions``
  (region classes overlapping the window: 5'UTR and 3'UTR of rbpkit's gene table, CDS of
  GENCODE's CDS records of all isoforms, intron, and non-coding exon: exonic bases outside the
  CDS and both UTRs, such as a retained intron or a non-coding isoform's exon).
- **sequence** (stage 6): base and dinucleotide frequencies, ``gc``, ``au``, ``gu``, CpG
  observed/expected, Shannon entropy of bases and of 3-mers, DUST score (:func:`dust_score`:
  the mean over the window's 64-nt stretches, so its scale does not change with the window
  length), longest homopolymer,
  share in homopolymers of at least 5, ``repeat_fraction`` (RepeatMasker), ``repeat_at_site``
  and ``repeat_family`` at the site (from the element's RepeatMasker class and family in
  ``paths.rmsk_classes``, :func:`repeat_family`), and ``composition_<training>`` (the training composition
  model's log-odds for the window).
- **motifs** (stage 6, RBPs with a motif in ``paths.rbp_motif_meme``): relative PWM score
  (0 = worst, 1 = best possible) of the best motif position in the window (``motif_max``), within
  ``site_features.motif_flank`` nt of the crosslink site (``motif_site_max``), hits at or above
  ``site_features.motif_threshold`` per kb, and the distance from the site to the nearest hit.
  Motifs are scored on the longest window and placed at their centre; a shorter window counts
  the motifs centred inside it, so a motif can reach up to half its width past the window's ends.
- **crosslinks** (stage 7.2): crosslink positions of the same RBP and cell line (every replicate
  of the raw GFFs in ``paths.clip_gff_dir``) inside the window other than the site itself
  (``xl_in_window``, ``xl_reads_in_window``), the distance to the nearest other crosslink
  (``xl_nearest``), and for negatives the overlap of the window with the window of the nearest
  positive of their rbpkit cell (``partner_overlap``).
"""

from __future__ import annotations

import json
import logging
import re
import warnings
from itertools import product
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from omegaconf import DictConfig

from src.failure_analysis.baseline import baseline_rbps, rbp_tables, unify_tables
from src.failure_analysis.similarity import covered_before, gene_tables, merge_intervals
from src.failure_analysis.training import training_sets, training_tables
from src.failure_analysis.transcripts import read_cds, read_transcripts

log = logging.getLogger(__name__)

BASES = "ACGT"
DINUCLEOTIDES = tuple("".join(p) for p in product(BASES, repeat=2))
#: Repeat families of the strata from an element's RepeatMasker class and family (first
#: match; ``?`` of uncertain calls dropped), else ``other``.
REPEAT_FAMILIES = (
    ("Alu", "SINE", "Alu"),
    ("MIR", "SINE", "MIR"),
    ("L1", "LINE", "L1"),
    ("L2", "LINE", "L2"),
    ("LTR/ERV", "LTR", None),
    ("DNA", "DNA", None),
    ("simple/low complexity", "Simple_repeat", None),
    ("simple/low complexity", "Low_complexity", None),
)
REGION_CLASSES = ("utr5", "cds", "utr3", "intron", "nc_exon")
#: Motif columns, absent for an RBP without a motif in ``paths.rbp_motif_meme``.
MOTIF_COLUMNS = ("motif_site_max", "n_motifs", "motif_max", "motif_hits_per_kb", "motif_distance")


def site_features_dir(cfg: DictConfig) -> Path:
    """``<paths.failure_analysis_dir>/site_features``."""
    return Path(cfg.paths.failure_analysis_dir) / "site_features"


def site_features_file(cfg: DictConfig, rbp: str) -> Path:
    """Per-site features of one RBP."""
    return site_features_dir(cfg) / "rbps" / f"{rbp}.parquet"


# ---------------------------------------------------------------------------------------------
# Motifs
# ---------------------------------------------------------------------------------------------


def read_meme(path: str | Path) -> dict[str, np.ndarray]:
    """Letter-probability matrices (``[width, 4]``, ACGT) of a MEME file, by motif name."""
    motifs: dict[str, np.ndarray] = {}
    name, rows, reading = None, [], False
    with open(path, encoding="utf-8") as handle:
        for line in handle:
            text = line.strip()
            if text.startswith("MOTIF"):
                if name is not None and rows:
                    motifs[name] = np.array(rows, float)
                name, rows, reading = text.split()[1], [], False
            elif text.startswith("letter-probability"):
                reading = True
            elif reading and text and re.match(r"^[0-9.eE+-]+(\s+[0-9.eE+-]+){3}$", text):
                rows.append([float(v) for v in text.split()])
            elif reading and not text:
                reading = False
    if name is not None and rows:
        motifs[name] = np.array(rows, float)
    return motifs


def rbp_motifs(motifs: dict[str, np.ndarray], rbp: str) -> dict[str, np.ndarray]:
    """The motifs of one RBP (names ``<RBP>_...``)."""
    return {name: matrix for name, matrix in motifs.items() if name.split("_")[0] == rbp}


def log_odds(matrix: np.ndarray, pseudo: float = 0.01) -> np.ndarray:
    """``[width, 5]`` log2 odds against a uniform background; column 4 (N) is the row minimum."""
    p = (1 - pseudo) * matrix / matrix.sum(1, keepdims=True) + pseudo / 4
    lo = np.log2(p / 0.25)
    return np.hstack([lo, lo.min(1, keepdims=True)])


def encode(sequences: list[str], length: int) -> np.ndarray:
    """``[sequences, length]`` codes A0 C1 G2 T3, anything else 4 (right-padded with 4)."""
    table = np.full(256, 4, np.int8)
    for code, base in enumerate(BASES):
        table[ord(base)] = code
        table[ord(base.lower())] = code
    table[ord("U")] = table[ord("u")] = 3
    out = np.full((len(sequences), length), 4, np.int8)
    for i, s in enumerate(sequences):
        raw = np.frombuffer(s.encode("ascii"), np.uint8)[:length]
        out[i, : len(raw)] = table[raw]
    return out


def motif_track(codes: np.ndarray, motifs: dict[str, np.ndarray]) -> np.ndarray:
    """``[sequences, length]`` best relative motif score centred at each position (-1: none).

    The relative score of a motif at a position is ``(S - S_min) / (S_max - S_min)`` of its
    log-odds sum ``S``; a motif of width ``w`` starting at ``p`` is placed at ``p + w // 2``.
    """
    n, length = codes.shape
    track = np.full((n, length), -1.0, np.float32)
    for matrix in motifs.values():
        lo = log_odds(matrix)
        width = lo.shape[0]
        if width > length:
            continue
        low, high = lo[:, :4].min(1).sum(), lo[:, :4].max(1).sum()
        span = length - width + 1
        score = np.zeros((n, span), np.float32)
        for k in range(width):
            score += lo[k][codes[:, k : k + span]].astype(np.float32)
        rel = (score - low) / (high - low)
        centre = width // 2
        np.maximum(track[:, centre : centre + span], rel, out=track[:, centre : centre + span])
    return track


# ---------------------------------------------------------------------------------------------
# Sequence composition
# ---------------------------------------------------------------------------------------------


def kmer_counts(codes: np.ndarray, k: int) -> np.ndarray:
    """``[sequences, 4**k]`` counts of the k-mers without N."""
    n, length = codes.shape
    if length < k:
        return np.zeros((n, 4**k))
    index = np.zeros((n, length - k + 1), np.int64)
    valid = np.ones((n, length - k + 1), bool)
    for j in range(k):
        part = codes[:, j : j + length - k + 1].astype(np.int64)
        valid &= part < 4
        index = index * 4 + np.minimum(part, 3)
    rows = np.repeat(np.arange(n), length - k + 1)
    counts = np.zeros((n, 4**k))
    np.add.at(counts, (rows[valid.ravel()], index.ravel()[valid.ravel()]), 1)
    return counts


def dust_score(codes: np.ndarray, window: int = 64, step: int = 32) -> np.ndarray:
    """Mean DUST score of each row's ``window``-nt stretches.

    The stretches start every ``step`` nt, and one more ends at the row's end. A stretch's score
    is ``sum_t c_t (c_t - 1) / 2 / (l - 1)`` over its 3-mers ``t`` (``c_t`` their counts, ``l``
    the valid 3-mers): about 0.5 for a random sequence, 31 for a homopolymer. A score over the
    whole window grows with its length (about ``(L - 2) / 128`` for a random sequence), so fixed
    bins would mean different things at different lengths; the mean over stretches of one size
    does not. Stretches with fewer than half their 3-mers valid (N, padding) are left out; NaN
    if none is left.

    Parameters
    ----------
    codes : numpy.ndarray
        Base codes of :func:`encode` (rows of equal width).
    window : int
        Stretch length (64, as in DUST).
    step : int
        Distance between stretch starts.

    Returns
    -------
    numpy.ndarray
        One score per row.
    """
    n, width = codes.shape
    size = min(window, width)
    starts = list(range(0, width - size + 1, step))
    if starts[-1] + size < width:
        starts.append(width - size)
    scores = np.full((n, len(starts)), np.nan)
    for j, start in enumerate(starts):
        tri = kmer_counts(codes[:, start : start + size], 3)
        total = tri.sum(1)
        ok = total >= (size - 2) / 2
        score = (tri * (tri - 1) / 2).sum(1) / np.maximum(total - 1, 1)
        scores[ok, j] = score[ok]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)  # rows without a valid stretch
        return np.nanmean(scores, 1)


def composition(sequences: list[str], length: int) -> pd.DataFrame:
    """Composition features of the sequences (module docstring, sequence part)."""
    codes = encode(sequences, length)
    lengths = np.array([min(len(s), length) for s in sequences])
    valid = codes < 4
    n_valid = np.maximum(valid.sum(1), 1)
    out: dict[str, np.ndarray] = {}
    for code, base in enumerate(BASES):
        out[base.lower()] = (codes == code).sum(1) / n_valid
    out["gc"] = out["g"] + out["c"]
    out["au"] = out["a"] + out["t"]
    out["gu"] = out["g"] + out["t"]
    out["n_fraction"] = 1 - valid.sum(1) / np.maximum(lengths, 1)
    di = kmer_counts(codes, 2)
    di_total = np.maximum(di.sum(1, keepdims=True), 1)
    for j, name in enumerate(DINUCLEOTIDES):
        out[f"di_{name.replace('T', 'U')}"] = di[:, j] / di_total[:, 0]
    expected = out["c"] * out["g"]
    out["cpg_oe"] = np.where(
        expected > 0, out["di_CG"] / np.where(expected > 0, expected, 1), np.nan
    )
    p = np.stack([out[b.lower()] for b in BASES], 1)
    with np.errstate(divide="ignore", invalid="ignore"):
        out["entropy"] = -np.nansum(np.where(p > 0, p * np.log2(p), 0), 1)
        tri = kmer_counts(codes, 3)
        q = tri / np.maximum(tri.sum(1, keepdims=True), 1)
        out["entropy3"] = -np.nansum(np.where(q > 0, q * np.log2(q), 0), 1) / 6.0
    out["dust"] = dust_score(codes)
    change = np.ones(codes.shape, bool)
    change[:, 1:] = codes[:, 1:] != codes[:, :-1]
    longest = np.zeros(len(codes), np.int64)
    in_runs = np.zeros(len(codes), np.int64)
    for i in range(len(codes)):
        starts = np.flatnonzero(change[i, : lengths[i]])
        runs = np.diff(np.r_[starts, lengths[i]])
        bases = codes[i, starts]
        runs = runs[bases < 4]
        longest[i] = runs.max() if len(runs) else 0
        in_runs[i] = runs[runs >= 5].sum()
    out["longest_homopolymer"] = longest
    out["homopolymer_fraction"] = in_runs / np.maximum(lengths, 1)
    return pd.DataFrame(out)


def fit_composition_model(cfg: DictConfig) -> dict[str, Any]:
    """Per training set, a logistic regression of the pair label on the RNA's k-mer frequencies.

    Grouped cross-validation (folds by RNA) gives the out-of-sample AUROC on the training pairs:
    how much composition alone tells positives from negatives in CORAL's training data.
    """
    from sklearn.linear_model import LogisticRegression
    from sklearn.metrics import roc_auc_score
    from sklearn.model_selection import GroupKFold

    s = cfg.site_features
    k = int(s.kmer)
    t = training_tables(cfg)
    rnas = pd.read_parquet(t["rnas"], columns=["key", "sequence"]).set_index("key")
    pairs = pd.read_parquet(t["pairs"], columns=["training", "rna_key", "label"])
    keys = rnas.index.tolist()
    counts = np.vstack([kmer_counts(encode([seq], len(seq)), k) for seq in rnas["sequence"]])
    freq = counts / np.maximum(counts.sum(1, keepdims=True), 1)
    row = {key: i for i, key in enumerate(keys)}
    models: dict[str, Any] = {}
    for training in training_sets(cfg):
        part = pairs[pairs["training"] == training]
        x = freq[part["rna_key"].map(row).to_numpy()]
        y = part["label"].to_numpy()
        mean, sd = x.mean(0), x.std(0) + 1e-9
        z = (x - mean) / sd
        groups = part["rna_key"].to_numpy()
        predictions = np.zeros(len(y))
        for train, test in GroupKFold(int(s.composition_folds)).split(z, y, groups):
            model = LogisticRegression(C=float(s.composition_c), max_iter=2000)
            model.fit(z[train], y[train])
            predictions[test] = model.decision_function(z[test])
        model = LogisticRegression(C=float(s.composition_c), max_iter=2000).fit(z, y)
        models[training] = {
            "k": k,
            "mean": mean.tolist(),
            "sd": sd.tolist(),
            "coef": model.coef_[0].tolist(),
            "intercept": float(model.intercept_[0]),
            "cv_auroc": float(roc_auc_score(y, predictions)),
            "pairs": len(y),
        }
    return models


def composition_score(codes: np.ndarray, model: dict[str, Any]) -> np.ndarray:
    """The composition model's log-odds for each encoded sequence."""
    counts = kmer_counts(codes, int(model["k"]))
    freq = counts / np.maximum(counts.sum(1, keepdims=True), 1)
    z = (freq - np.asarray(model["mean"])) / np.asarray(model["sd"])
    return z @ np.asarray(model["coef"]) + float(model["intercept"])


def read_repeat_classes(path: str | Path) -> dict[str, tuple[str, str]]:
    """RepeatMasker class and family of each element name (``paths.rmsk_classes``).

    The file is UCSC's ``rmsk`` table reduced to its distinct ``repName``, ``repClass`` and
    ``repFamily`` (tab-separated, header ``name class family``). A name listed with a certain
    and an uncertain (``?``) class keeps the certain one.
    """
    table = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
    table["uncertain"] = table["class"].str.endswith("?")
    table = table.sort_values(["name", "uncertain"]).drop_duplicates("name")
    return {
        n: (c, f) for n, c, f in zip(table["name"], table["class"], table["family"], strict=True)
    }


def repeat_family(name: str, classes: dict[str, tuple[str, str]]) -> str:
    """Stratum family of a RepeatMasker element (:data:`REPEAT_FAMILIES`), else ``other``.

    Parameters
    ----------
    name : str
        The element's name (``repName``, as in ``paths.rmsk_gtf``).
    classes : dict
        :func:`read_repeat_classes`; a name missing from it is ``other``.
    """
    repeat_class, family = classes.get(str(name), ("", ""))
    repeat_class, family = repeat_class.rstrip("?"), family.rstrip("?")
    for stratum, wanted_class, wanted_family in REPEAT_FAMILIES:
        if repeat_class == wanted_class and wanted_family in (None, family):
            return stratum
    return "other"


def subtract_intervals(
    starts: np.ndarray, ends: np.ndarray, cut_starts: np.ndarray, cut_ends: np.ndarray
) -> tuple[np.ndarray, np.ndarray]:
    """The parts of half-open intervals outside other intervals (both merged first)."""
    a_s, a_e = merge_intervals(np.asarray(starts, np.int64), np.asarray(ends, np.int64))
    b_s, b_e = merge_intervals(np.asarray(cut_starts, np.int64), np.asarray(cut_ends, np.int64))
    out_s, out_e = [], []
    j = 0
    for s, e in zip(a_s.tolist(), a_e.tolist(), strict=True):
        while j < len(b_s) and b_e[j] <= s:
            j += 1
        k, cursor = j, s
        while k < len(b_s) and b_s[k] < e:
            if b_s[k] > cursor:
                out_s.append(cursor)
                out_e.append(int(b_s[k]))
            cursor = max(cursor, int(b_e[k]))
            k += 1
        if cursor < e:
            out_s.append(cursor)
            out_e.append(e)
    return np.asarray(out_s, np.int64), np.asarray(out_e, np.int64)


# ---------------------------------------------------------------------------------------------
# Gene structure
# ---------------------------------------------------------------------------------------------


def to_gene(
    start: np.ndarray, end: np.ndarray, gene_start: int, gene_end: int, strand: str
) -> tuple[np.ndarray, np.ndarray]:
    """Genomic half-open intervals in gene coordinates (offsets in the pre-mRNA)."""
    start, end = np.asarray(start, np.int64), np.asarray(end, np.int64)
    if strand == "-":
        return gene_end - end, gene_end - start
    return start - gene_start, end - gene_start


def _intervals(pairs: Any) -> tuple[np.ndarray, np.ndarray]:
    array = np.asarray([list(p) for p in pairs], np.int64).reshape(-1, 2)
    return array[:, 0], array[:, 1]


def _utr(strings: Any) -> tuple[np.ndarray, np.ndarray]:
    rows = [str(s).split(":") for s in strings]
    return np.asarray([int(r[1]) for r in rows], np.int64), np.asarray(
        [int(r[2]) for r in rows], np.int64
    )


def gene_structure(gene: pd.Series) -> dict[str, tuple[np.ndarray, np.ndarray]]:
    """Exons, introns, UTRs (and CDS by difference) of one gene, in gene coordinates, sorted."""
    out = {}
    for name, column, reader in (
        ("exon", "exon_coordinates", _intervals),
        ("intron", "intron_coordinates", _intervals),
        ("utr5", "utr5_coordinates", _utr),
        ("utr3", "utr3_coordinates", _utr),
    ):
        s, e = (
            reader(gene[column])
            if len(gene[column])
            else (np.zeros(0, np.int64), np.zeros(0, np.int64))
        )
        a, b = to_gene(s, e, int(gene["start"]), int(gene["end"]), str(gene["strand"]))
        order = np.argsort(a)
        out[name] = (a[order], b[order])
    return out


def overlaps(starts: np.ndarray, ends: np.ndarray, a: np.ndarray, b: np.ndarray) -> np.ndarray:
    """Whether each query ``[a, b)`` overlaps any interval ``[starts, ends)``."""
    if len(starts) == 0:
        return np.zeros(len(a), bool)
    reach = np.maximum.accumulate(ends)
    i = np.searchsorted(starts, b, side="left") - 1
    return (i >= 0) & (reach[np.maximum(i, 0)] > a)


def containing_length(starts: np.ndarray, ends: np.ndarray, x: np.ndarray) -> np.ndarray:
    """Length of the interval holding each position ``x`` (NaN if none; sorted, disjoint)."""
    if len(starts) == 0:
        return np.full(len(x), np.nan)
    i = np.searchsorted(starts, x, side="right") - 1
    ok = (i >= 0) & (ends[np.maximum(i, 0)] > x)
    return np.where(ok, (ends - starts)[np.maximum(i, 0)], np.nan)


def nearest_distance(points: np.ndarray, x: np.ndarray) -> np.ndarray:
    """Distance from each ``x`` to the nearest of the sorted ``points`` (NaN if none)."""
    if len(points) == 0:
        return np.full(len(x), np.nan)
    i = np.searchsorted(points, x)
    left = np.abs(x - points[np.clip(i - 1, 0, len(points) - 1)])
    right = np.abs(points[np.clip(i, 0, len(points) - 1)] - x)
    return np.minimum(left, right).astype(float)


# ---------------------------------------------------------------------------------------------
# Crosslinks
# ---------------------------------------------------------------------------------------------


def crosslink_files(cfg: DictConfig, rbp: str, cell_line: str) -> list[Path]:
    """Raw crosslink GFFs of every replicate of one RBP and cell line."""
    folder = (
        Path(cfg.paths.clip_gff_dir)
        / str(cfg.data.protocol)
        / str(cfg.site_features.cell_folders.get(cell_line, cell_line))
    )
    return sorted(p for p in folder.glob(f"{rbp}_*.xl.sum.gff") if p.name.split("_")[0] == rbp)


def read_crosslinks(paths: list[Path]) -> dict[tuple[str, str], tuple[np.ndarray, np.ndarray]]:
    """Crosslink positions (1-based) and summed counts per chromosome and strand."""
    parts = [
        pd.read_csv(
            p,
            sep="\t",
            header=None,
            usecols=[0, 3, 5, 6],
            names=["chrom", "pos", "count", "strand"],
            comment="#",
        )
        for p in paths
    ]
    if not parts:
        return {}
    table = pd.concat(parts).groupby(["chrom", "strand", "pos"], as_index=False)["count"].sum()
    return {
        (str(c), str(s)): (part["pos"].to_numpy(np.int64), part["count"].to_numpy(float))
        for (c, s), part in table.groupby(["chrom", "strand"], sort=False)
    }


def count_in(
    positions: np.ndarray, counts: np.ndarray, low: np.ndarray, high: np.ndarray
) -> tuple[np.ndarray, np.ndarray]:
    """Positions and summed counts in ``[low, high]`` (1-based, inclusive), per query."""
    cumulative = np.r_[0.0, np.cumsum(counts)]
    i, j = (
        np.searchsorted(positions, low, side="left"),
        np.searchsorted(positions, high, side="right"),
    )
    return (j - i).astype(np.int64), cumulative[j] - cumulative[i]


# ---------------------------------------------------------------------------------------------
# Steps
# ---------------------------------------------------------------------------------------------


def prepare_paths(cfg: DictConfig) -> dict[str, Path]:
    """Outputs of :func:`prepare_site_features`."""
    out = site_features_dir(cfg)
    return {
        "transcripts": out / "transcripts.parquet",
        "exons": out / "exons.parquet",
        "cds": out / "cds.parquet",
        "composition": out / "composition_models.json",
    }


def prepare_site_features(cfg: DictConfig, overwrite: bool = False) -> dict[str, Path]:
    """GENCODE transcripts of the evaluation genes and the training composition models."""
    paths = prepare_paths(cfg)
    paths["transcripts"].parent.mkdir(parents=True, exist_ok=True)
    if overwrite or not paths["transcripts"].is_file():
        genes = pd.read_parquet(gene_tables(cfg)["genes"], columns=["gene_id"])
        transcripts, exons = read_transcripts(cfg.paths.gencode_gtf, genes["gene_id"])
        mature = (exons["end"] - exons["start"] + 1).groupby(exons["transcript_id"]).sum()
        transcripts["mature_length"] = transcripts["transcript_id"].map(mature)
        transcripts.to_parquet(paths["transcripts"], index=False)
        exons.to_parquet(paths["exons"], index=False)
    if overwrite or not paths["cds"].is_file():
        genes = pd.read_parquet(gene_tables(cfg)["genes"], columns=["gene_id"])
        read_cds(cfg.paths.gencode_gtf, genes["gene_id"]).to_parquet(paths["cds"], index=False)
    if overwrite or not paths["composition"].is_file():
        paths["composition"].write_text(json.dumps(fit_composition_model(cfg), indent=1) + "\n")
    return paths


def window_sequences(cfg: DictConfig, rbp: str, lengths: Any) -> pd.DataFrame:
    """``site_id``, ``length``, ``sequence``: the prepared windows (rbpkit's ``seq``) of one RBP.

    The stage-1 tables keep only each window's position (``clip_index``); its sequence is read
    from the prepared file of each length (:func:`src.failure_analysis.unify.prepared_file`).
    """
    from src.failure_analysis.unify import prepared_file

    parts = []
    for length in sorted(int(v) for v in lengths):
        part = pd.read_parquet(prepared_file(cfg, length, rbp), columns=["site_id", "seq"])
        if part["site_id"].duplicated().any():
            raise ValueError(f"{rbp}: a site_id occurs twice in the {length}-nt windows")
        parts.append(part.rename(columns={"seq": "sequence"}).assign(length=np.int32(length)))
    return pd.concat(parts, ignore_index=True)


def rbp_features(cfg: DictConfig, rbp: str) -> pd.DataFrame:
    """Every feature of the module docstring for one RBP's sites, one row per site and length."""
    s = cfg.site_features
    tables = unify_tables(cfg)
    columns = [
        "site_id",
        "gene_id",
        "pos_col",
        "chrom_col",
        "end_col",
        "strand_col",
        "cell_line",
        "label",
        "match_cell",
        "region_col",
    ]
    sites = pd.read_parquet(tables["sites"], columns=columns, filters=[("RBP", "==", rbp)])
    windows = pd.read_parquet(
        rbp_tables(cfg, rbp)["windows"], columns=["site_id", "length", "clip_index"]
    )
    windows = windows[windows["site_id"].isin(set(sites["site_id"]))]
    windows = windows.merge(window_sequences(cfg, rbp, windows["length"].unique()), how="left")
    if windows["sequence"].isna().any():
        raise ValueError(f"{rbp}: {int(windows['sequence'].isna().sum())} windows lack a sequence")
    genes = pd.read_parquet(gene_tables(cfg)["genes"])
    genes = genes[genes["gene_id"].isin(set(sites["gene_id"]))].set_index("gene_id")
    repeats = pd.read_parquet(gene_tables(cfg)["repeats"])
    repeats = repeats[repeats["gene_id"].isin(set(sites["gene_id"]))]
    prep = prepare_paths(cfg)
    transcripts = pd.read_parquet(prep["transcripts"])
    transcripts = transcripts[transcripts["gene_id"].isin(set(sites["gene_id"]))]
    exons = pd.read_parquet(prep["exons"])
    exons = exons[exons["transcript_id"].isin(set(transcripts["transcript_id"]))]
    cds = pd.read_parquet(prep["cds"])
    cds_by_gene = {g: part for g, part in cds.groupby("gene_id", sort=False)}
    classes = read_repeat_classes(cfg.paths.rmsk_classes)
    models = json.loads(prep["composition"].read_text())
    motifs = rbp_motifs(read_meme(cfg.paths.rbp_motif_meme), rbp)
    # --- site-level context (length-independent)
    site = sites.copy()
    site["gene_length"] = site["gene_id"].map(genes["length"]).astype(np.int64)
    pos = site["pos_col"].to_numpy(np.int64)
    glen = site["gene_length"].to_numpy(np.int64)
    site["relative_position"] = pos / np.maximum(glen - 1, 1)
    site["distance_5p"], site["distance_3p"] = pos, glen - 1 - pos
    site["boundary_distance"] = np.minimum(pos, glen - 1 - pos)
    site["exon_union_length"] = np.nan
    site["region_length"] = np.nan
    site["splice_distance"] = np.nan
    site["max_mature_length"] = site["gene_id"].map(
        transcripts.groupby("gene_id")["mature_length"].max()
    )
    site["n_transcripts"] = (
        site["gene_id"].map(transcripts.groupby("gene_id").size()).fillna(0).astype(np.int64)
    )
    site["site_mature_length"] = np.nan
    site["site_exonic_any"] = False
    site["site_transcript_span"] = np.nan
    # the stage-1 region is balanced within rbpkit's cells; an intronic site inside some
    # GENCODE exon is more often a positive, so its mature length would depend on the label
    region_exonic = site["region_col"].to_numpy() != "intron"
    site["repeat_at_site"] = False
    site["repeat_family"] = "none"
    structures: dict[str, dict[str, tuple[np.ndarray, np.ndarray]]] = {}
    tx_by_gene = {g: part for g, part in transcripts.groupby("gene_id", sort=False)}
    ex_by_tx = {t: part for t, part in exons.groupby("transcript_id", sort=False)}
    rep_by_gene = {g: part for g, part in repeats.groupby("gene_id", sort=False)}
    for gene_id, rows in site.groupby("gene_id", sort=False).indices.items():
        gene = genes.loc[gene_id]
        st = gene_structure(gene)
        part_cds = cds_by_gene.get(gene_id)
        if part_cds is not None and len(part_cds):
            # GENCODE 1-based inclusive to half-open, then gene coordinates, merged
            c_s, c_e = to_gene(
                part_cds["start"].to_numpy(np.int64) - 1,
                part_cds["end"].to_numpy(np.int64),
                int(gene["start"]),
                int(gene["end"]),
                str(gene["strand"]),
            )
            st["cds"] = merge_intervals(c_s, c_e)
        else:
            st["cds"] = (np.zeros(0, np.int64), np.zeros(0, np.int64))
        st["nc_exon"] = subtract_intervals(
            *st["exon"],
            np.r_[st["cds"][0], st["utr5"][0], st["utr3"][0]],
            np.r_[st["cds"][1], st["utr5"][1], st["utr3"][1]],
        )
        structures[gene_id] = st
        p = pos[rows]
        ex_s, ex_e = st["exon"]
        in_s, in_e = st["intron"]
        site.iloc[rows, site.columns.get_loc("exon_union_length")] = float((ex_e - ex_s).sum())
        both_s, both_e = np.r_[ex_s, in_s], np.r_[ex_e, in_e]
        order = np.argsort(both_s)
        site.iloc[rows, site.columns.get_loc("region_length")] = containing_length(
            both_s[order], both_e[order], p
        )
        boundaries = np.unique(np.r_[ex_s, ex_e])
        boundaries = boundaries[(boundaries > 0) & (boundaries < int(gene["length"]))]
        site.iloc[rows, site.columns.get_loc("splice_distance")] = nearest_distance(boundaries, p)
        genomic = site["end_col"].to_numpy(np.int64)[rows]  # 1-based site position
        tx = tx_by_gene.get(gene_id)
        if tx is not None:
            spans = (tx["end"] - tx["start"] + 1).to_numpy(float)
            holds = (tx["start"].to_numpy()[None, :] <= genomic[:, None]) & (
                tx["end"].to_numpy()[None, :] >= genomic[:, None]
            )
            index = {t: k for k, t in enumerate(tx["transcript_id"])}
            ex = pd.concat([ex_by_tx[t] for t in tx["transcript_id"] if t in ex_by_tx])
            in_exon = (ex["start"].to_numpy()[None, :] <= genomic[:, None]) & (
                ex["end"].to_numpy()[None, :] >= genomic[:, None]
            )
            owner = np.zeros((len(ex), len(tx)))
            owner[np.arange(len(ex)), ex["transcript_id"].map(index).to_numpy()] = 1.0
            exonic = (in_exon.astype(float) @ owner) > 0
            site.iloc[rows, site.columns.get_loc("site_exonic_any")] = exonic.any(1)
            mature_at = exonic & region_exonic[rows][:, None]
            mature = tx["mature_length"].to_numpy(float)
            with warnings.catch_warnings():
                warnings.simplefilter("ignore", RuntimeWarning)  # sites in no transcript
                site.iloc[rows, site.columns.get_loc("site_transcript_span")] = np.nanmedian(
                    np.where(holds, spans[None, :], np.nan), axis=1
                )
                site.iloc[rows, site.columns.get_loc("site_mature_length")] = np.nanmedian(
                    np.where(mature_at, mature[None, :], np.nan), axis=1
                )
        rep = rep_by_gene.get(gene_id)
        if rep is not None and len(rep):
            r_s, r_e = rep["start"].to_numpy(np.int64), rep["end"].to_numpy(np.int64)
            hit = (r_s[None, :] <= p[:, None]) & (r_e[None, :] > p[:, None])
            any_hit = hit.any(1)
            site.iloc[rows, site.columns.get_loc("repeat_at_site")] = any_hit
            names = rep["name"].to_numpy()
            fam = np.array(
                [repeat_family(names[h.argmax()], classes) if h.any() else "none" for h in hit],
                object,
            )
            site.iloc[rows, site.columns.get_loc("repeat_family")] = fam
    # --- crosslinks of the RBP per cell line
    site["xl_nearest"] = np.nan
    xl_by_cell = {}
    for cell_line in site["cell_line"].unique():
        files = crosslink_files(cfg, rbp, str(cell_line))
        xl_by_cell[cell_line] = read_crosslinks(files)
        if not files:
            log.warning("%s %s: no crosslink files", rbp, cell_line)
    for (cell_line, chrom, strand), rows in site.groupby(
        ["cell_line", "chrom_col", "strand_col"], sort=False
    ).indices.items():
        found = xl_by_cell[cell_line].get((str(chrom), str(strand)))
        if found is None:
            continue
        positions = found[0]
        g = site["end_col"].to_numpy(np.int64)[rows]
        i = np.searchsorted(positions, g)
        left = np.where(i > 0, g - positions[np.maximum(i - 1, 0)], np.inf)
        j = np.searchsorted(positions, g, side="right")
        right = np.where(
            j < len(positions), positions[np.minimum(j, len(positions) - 1)] - g, np.inf
        )
        # left (strictly before) and right (strictly after) skip the site's own position
        dist = np.minimum(left, right)
        site.iloc[rows, site.columns.get_loc("xl_nearest")] = np.where(
            np.isfinite(dist), dist, np.nan
        )
    # --- per length
    parts = []
    lengths = sorted(windows["length"].unique())
    longest = max(lengths)
    track = None
    if motifs:
        w_long = windows[windows["length"] == longest].set_index("site_id").reindex(site["site_id"])
        ok_long = w_long["sequence"].notna().to_numpy()
        if not ok_long.all():
            log.warning(
                "%s: %d sites without a %d-nt window: no motif features at any length",
                rbp,
                int((~ok_long).sum()),
                longest,
            )
        codes_long = encode(w_long["sequence"].fillna("").tolist(), int(longest))
        track = motif_track(codes_long, motifs)
        clip_long = w_long["clip_index"].to_numpy(float)
        flank = int(s.motif_flank)
        site_max = np.full(len(site), np.nan)
        for i in np.flatnonzero(ok_long):
            c = int(clip_long[i])
            site_max[i] = track[i, max(c - flank, 0) : c + flank + 1].max()
        site["motif_site_max"] = site_max
        site["n_motifs"] = len(motifs)
    threshold = float(s.motif_threshold)
    xl_by_key = {}
    for length in lengths:
        w = windows[windows["length"] == length].set_index("site_id").reindex(site["site_id"])
        ok = w["sequence"].notna().to_numpy()
        part = site.loc[ok].copy()
        wins = w.loc[ok]
        clip = wins["clip_index"].to_numpy(np.int64)
        p = part["pos_col"].to_numpy(np.int64)
        a = p - clip
        b = np.minimum(a + int(length), part["gene_length"].to_numpy(np.int64))
        part["length"] = int(length)
        part["retained_fraction"] = np.minimum(
            1.0, int(length) / part["gene_length"].to_numpy(float)
        )
        comp = composition(wins["sequence"].tolist(), int(length))
        comp.index = part.index
        part = pd.concat([part, comp], axis=1)
        codes = encode(wins["sequence"].tolist(), int(length))
        for training, model in models.items():
            part[f"composition_{training}"] = composition_score(codes, model)
        splice = np.zeros(len(part), bool)
        regions = np.zeros(len(part), np.int64)
        repeat_fraction = np.zeros(len(part))
        for gene_id, rows in part.groupby("gene_id", sort=False).indices.items():
            st = structures[gene_id]
            ex_s, ex_e = st["exon"]
            boundaries = np.unique(np.r_[ex_s, ex_e])
            ra, rb = a[rows], b[rows]
            k0, k1 = (
                np.searchsorted(boundaries, ra, side="right"),
                np.searchsorted(boundaries, rb, side="left"),
            )
            splice[rows] = (k1 - k0) > 0
            present = np.zeros((len(rows), len(REGION_CLASSES)), bool)
            present[:, 0] = overlaps(*st["utr5"], ra, rb)
            present[:, 1] = overlaps(*st["cds"], ra, rb)
            present[:, 2] = overlaps(*st["utr3"], ra, rb)
            present[:, 3] = overlaps(*st["intron"], ra, rb)
            present[:, 4] = overlaps(*st["nc_exon"], ra, rb)
            regions[rows] = present.sum(1)
            rep = rep_by_gene.get(gene_id)
            if rep is not None and len(rep):
                ms, me = merge_intervals(rep["start"].to_numpy(), rep["end"].to_numpy())
                repeat_fraction[rows] = (
                    covered_before(ms, me, rb) - covered_before(ms, me, ra)
                ) / np.maximum(rb - ra, 1)
        part["splice_in_window"] = splice
        part["window_regions"] = regions
        part["repeat_fraction"] = repeat_fraction
        if track is not None:
            # the window inside the longest window (both cut from the gene; shifted alike at its ends)
            clip_long_part = clip_long[ok] if len(clip_long) == len(site) else None
            offset = (clip_long_part - clip).astype(np.int64)
            idx = offset[:, None] + np.arange(int(length))[None, :]
            rows_ok = np.flatnonzero(ok)
            valid = (
                np.isfinite(clip_long_part) & (offset >= 0) & (offset + int(length) <= int(longest))
            )
            sub = np.full((len(part), int(length)), -1.0, np.float32)
            sub[valid] = np.take_along_axis(track[rows_ok[valid]], idx[valid], axis=1)
            part["motif_max"] = np.where(valid, sub.max(1), np.nan)
            hits = sub >= threshold
            part["motif_hits_per_kb"] = np.where(valid, hits.sum(1) / int(length) * 1000, np.nan)
            dist = np.where(
                hits,
                np.abs(np.arange(int(length))[None, :] - clip[:, None]),
                np.iinfo(np.int64).max,
            )
            nearest = dist.min(1).astype(float)
            part["motif_distance"] = np.where(valid & hits.any(1), nearest, np.nan)
        # crosslinks in the window (genomic, 1-based), the site itself left out
        # NaN where the cell line has no crosslink file (unknown, not zero)
        known = part["cell_line"].map(lambda c: bool(xl_by_cell[c])).to_numpy(bool)
        xl_count = np.where(known, 0.0, np.nan)
        xl_reads = np.where(known, 0.0, np.nan)
        gstart = part["gene_id"].map(genes["start"]).to_numpy(np.int64)
        gend = part["gene_id"].map(genes["end"]).to_numpy(np.int64)
        minus = part["strand_col"].to_numpy() == "-"
        low = np.where(minus, gend - b + 1, gstart + a + 1)
        high = np.where(minus, gend - a, gstart + b)
        site_pos = part["end_col"].to_numpy(np.int64)
        for (cell_line, chrom, strand), rows in part.groupby(
            ["cell_line", "chrom_col", "strand_col"], sort=False
        ).indices.items():
            key = (cell_line, str(chrom), str(strand))
            if key not in xl_by_key:
                xl_by_key[key] = xl_by_cell[cell_line].get((str(chrom), str(strand)))
            found = xl_by_key[key]
            if found is None:
                continue
            n_in, r_in = count_in(found[0], found[1], low[rows], high[rows])
            self_n, self_r = count_in(found[0], found[1], site_pos[rows], site_pos[rows])
            xl_count[rows] = n_in - self_n
            xl_reads[rows] = r_in - self_r
        part["xl_in_window"] = xl_count
        part["xl_reads_in_window"] = xl_reads
        # negatives: overlap with the window of the nearest positive of their cell
        overlap = np.full(len(part), np.nan)
        lab = part["label"].to_numpy()
        for rows in part.groupby("match_cell", sort=False).indices.values():
            pos_rows = rows[lab[rows] == 1]
            neg_rows = rows[lab[rows] == 0]
            if not len(pos_rows) or not len(neg_rows):
                continue
            pa, pb = a[pos_rows], b[pos_rows]
            for r in neg_rows:
                inter = np.maximum(0, np.minimum(pb, b[r]) - np.maximum(pa, a[r]))
                overlap[r] = inter.max() / max(b[r] - a[r], 1)
        part["partner_overlap"] = overlap
        parts.append(part)
    out = pd.concat(parts, ignore_index=True)
    drop = [
        "gene_id",
        "pos_col",
        "chrom_col",
        "end_col",
        "strand_col",
        "cell_line",
        "label",
        "match_cell",
        "region_col",
    ]
    return out.drop(columns=drop)


def site_features(cfg: DictConfig) -> Path:
    """Run ``site_features.step``: ``prepare``, ``rbps`` (one with ``rbp_index``, else all) or ``all``."""
    s = cfg.site_features
    step = str(s.step)
    if step not in ("all", "prepare", "rbps"):
        raise ValueError(f"site_features.step={step}: use all, prepare or rbps")
    if step in ("all", "prepare"):
        prepare_site_features(cfg, bool(s.overwrite))
        if step == "prepare":
            return site_features_dir(cfg)
    names = baseline_rbps(cfg)
    chosen = names if s.rbp_index is None else [names[int(s.rbp_index)]]
    for rbp in chosen:
        path = site_features_file(cfg, rbp)
        if path.is_file() and not bool(s.overwrite):
            continue
        path.parent.mkdir(parents=True, exist_ok=True)
        rbp_features(cfg, rbp).to_parquet(path, index=False)
        log.info("%s: site features written", rbp)
    return site_features_dir(cfg) / "rbps"
