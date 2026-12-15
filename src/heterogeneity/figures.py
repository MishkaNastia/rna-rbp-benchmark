"""The eight figures of the performance-heterogeneity analysis.

Every panel is drawn from a saved table or from the RBP-level table; nothing is recomputed
here except the running means that guide the eye.
"""

from __future__ import annotations

from pathlib import Path

import matplotlib
import numpy as np
import pandas as pd
from omegaconf import DictConfig

matplotlib.use("Agg")

import matplotlib.pyplot as plt

STYLE = {
    "figure.dpi": 150,
    "savefig.dpi": 300,
    "savefig.bbox": "tight",
    "font.family": "DejaVu Sans",
    "font.size": 9,
    "axes.labelsize": 9,
    "axes.titlesize": 9.5,
    "axes.titleweight": "bold",
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.linewidth": 0.8,
    "xtick.labelsize": 8,
    "ytick.labelsize": 8,
    "legend.fontsize": 8,
    "legend.frameon": False,
    "axes.grid": True,
    "grid.alpha": 0.25,
    "grid.linewidth": 0.5,
}

#: Run -> (label, colour). The colours are the colour-blind-safe Okabe-Ito palette.
RUNS = {
    "pretrained_dnabert2_l1001": ("Released CORAL, 1001 nt", "#0072B2"),
    "frozen_dnabert2_l1001": ("Frozen DNABERT-2", "#009E73"),
    "frozen_rna_fm_l1001": ("Frozen RNA-FM", "#D55E00"),
    "frozen_rinalmo_l1001": ("Frozen RiNALMo", "#CC79A7"),
}

REGIONS = ["five_prime_UTR", "CDS", "three_prime_UTR", "intron"]
REGION_LABELS = {
    "five_prime_UTR": "5′UTR",
    "CDS": "CDS",
    "three_prime_UTR": "3′UTR",
    "intron": "intron",
}
TERTILES = ["low", "mid", "high"]
IDENTITY_BANDS = ["<30", "30-60", "60-90", "90-100", "exact"]

#: F8: RBP-level variable -> short label, in the order of the heatmap.
HEATMAP_VARIABLES = {
    "log_gene_length_mean": "pre-mRNA length",
    "log_region_length_mean": "region length",
    "retained_fraction_mean": "window / RNA coverage",
    "frac_intron": "intron share",
    "frac_cds": "CDS share",
    "gc_mean": "GC",
    "dust_mean": "DUST complexity",
    "entropy_mean": "entropy",
    "repeat_fraction_mean": "repeat fraction",
    "longest_homopolymer_mean": "homopolymer",
    "splice_distance_mean": "splice distance",
    "composition_training_pos": "composition ≈ training",
    "rna_verbatim_coverage_pos": "verbatim training coverage",
    "max_identity": "protein identity to training",
    "log1p_train_pairs": "training frequency",
    "exact_pos_fraction": "training positive share",
    "log_protein_length": "protein length",
    "n_rbd_domains": "RBD count",
    "rep_jaccard": "replicate reproducibility",
    "score_frac_gt1": "reads > 1 share",
    "log_xl_reads_pos": "crosslink reads",
    "xl_in_window_pos": "local crosslink density",
    "log_xl_nearest_neg": "negative distance to crosslink",
    "gc_pos_minus_neg": "GC gap, pos − neg",
    "log_n_sites": "sites evaluated",
    "neg_yield": "negative-sampling yield",
    "auroc": "AUROC",
}

FOREST_BLOCKS = ["RNA", "RNA-similarity", "Protein", "Pair/motif", "Experimental"]


def figures(cfg: DictConfig) -> None:
    """Draw F1-F8 as PNG (300 dpi) and PDF.

    Parameters
    ----------
    cfg : omegaconf.DictConfig
        Composed ``conf/heterogeneity.yaml``. Reads the RBP-level table, the pair table and
        ``T2``, ``T4``, ``T6`` and ``T7``, writes to ``paths.heterogeneity_figures_dir``.
    """
    settings = cfg.heterogeneity
    q_threshold = settings.q_threshold
    data_dir = Path(cfg.paths.heterogeneity_data_dir)
    tables_dir = Path(cfg.paths.heterogeneity_tables_dir)
    figures_dir = Path(cfg.paths.heterogeneity_figures_dir)
    figures_dir.mkdir(parents=True, exist_ok=True)
    plt.rcParams.update(STYLE)
    order = list(RUNS)

    rbp = pd.read_csv(data_dir / "rbp_level_table.csv")
    assoc = pd.read_csv(tables_dir / "T2_associations_rbp_level.csv")
    pair = pd.read_parquet(data_dir / "matched_pairs.parquet")
    marginal = pd.read_csv(tables_dir / "T6_confounding_marginal.csv")
    categorical = pd.read_csv(tables_dir / "T4_categorical_permutation.csv")

    def save(fig: plt.Figure, name: str) -> None:
        for extension in ("png", "pdf"):
            fig.savefig(figures_dir / f"{name}.{extension}")
        plt.close(fig)
        print("wrote", name)

    def scatter_panel(
        ax: plt.Axes,
        d: pd.DataFrame,
        column: str,
        run: str,
        xlabel: str,
        title: str | None = None,
    ) -> None:
        """AUROC against one variable, one point per RBP, with the saved rho and q."""
        x = d[column].to_numpy(float)
        y = d["auroc"].to_numpy(float)
        finite = np.isfinite(x) & np.isfinite(y)
        x, y = x[finite], y[finite]
        label, colour = RUNS[run]
        ax.axhline(0.5, color="0.35", lw=0.9, ls="--", zorder=1)
        ax.scatter(x, y, s=16, alpha=0.75, color=colour, edgecolor="white", lw=0.4, zorder=3)
        if len(x) > 8 and np.std(x) > 0:
            saved = assoc[
                (assoc["run"] == run)
                & (assoc["scope"] == "all_RBPs")
                & (assoc["feature"] == column)
            ]
            ascending = np.argsort(x)
            width = max(9, len(x) // 6) | 1
            smoothed = pd.Series(y[ascending]).rolling(width, center=True, min_periods=3).mean()
            ax.plot(x[ascending], smoothed, color="0.15", lw=1.4, zorder=4)
            if len(saved):
                r = saved.iloc[0]
                q = r["q_bh"]
                q_text = "q < 0.001" if q < 1e-3 else f"q = {q:.3f}"
                ax.text(
                    0.03,
                    0.97,
                    f"ρ = {r['rho']:+.2f} [{r['ci_low']:+.2f}, {r['ci_high']:+.2f}]\n"
                    f"{q_text}   n = {int(r['n_rbps'])} RBPs",
                    transform=ax.transAxes,
                    va="top",
                    ha="left",
                    fontsize=7.2,
                    bbox={"fc": "white", "ec": "0.8", "lw": 0.5, "pad": 2.2, "alpha": 0.92},
                )
        ax.set_xlabel(xlabel)
        ax.set_title(label if title is None else title, color=colour)

    # ---------------------------------------------------------------- F1 length
    fig, axes = plt.subplots(2, 4, figsize=(11.6, 5.4), sharey=True)
    for j, run in enumerate(order):
        d = rbp[rbp["run"] == run]
        scatter_panel(axes[0, j], d, "log_gene_length_mean", run, "Pre-mRNA length (log₁₀ mean nt)")
        scatter_panel(
            axes[1, j], d, "log_protein_length", run, "Protein length (log₁₀ aa)", title=""
        )
    for ax in axes[:, 0]:
        ax.set_ylabel("AUROC (per RBP)")
    fig.suptitle(
        "AUROC against RNA and protein length, one point per RBP "
        "(top: pre-mRNA length; bottom: protein length)",
        y=1.0,
        fontsize=10.5,
        fontweight="bold",
    )
    save(fig, "F1_auroc_vs_rna_and_protein_length")

    # ---------------------------------------------------------------- F2 training similarity
    fig, axes = plt.subplots(2, 4, figsize=(11.6, 5.4), sharey=True)
    for j, run in enumerate(order):
        d = rbp[rbp["run"] == run]
        scatter_panel(
            axes[0, j], d, "max_identity", run, "Best blastp identity to a\ntraining protein (%)"
        )
        rna_column = (
            "rna_verbatim_coverage_pos"
            if "rna_verbatim_coverage_pos" in d.columns
            else "composition_training_pos"
        )
        scatter_panel(
            axes[1, j],
            d,
            rna_column,
            run,
            "Verbatim coverage of the window\nby a training RNA",
            title="",
        )
    for ax in axes[:, 0]:
        ax.set_ylabel("AUROC (per RBP)")
    fig.suptitle(
        "AUROC against similarity to CORAL's training sequences "
        "(top: protein identity; bottom: RNA coverage)",
        y=1.0,
        fontsize=10.5,
        fontweight="bold",
    )
    save(fig, "F2_auroc_vs_training_similarity")

    # ---------------------------------------------------------------- F3 region
    by_region = marginal[
        (marginal["variable"] == "region")
        & (marginal["contrast"] == "Region type vs repeat content")
    ]
    fig, ax = plt.subplots(figsize=(7.4, 3.9))
    width = 0.2
    for i, run in enumerate(order):
        label, colour = RUNS[run]
        sub = by_region[by_region["run"] == run].set_index("level").reindex(REGIONS)
        xs = np.arange(len(REGIONS)) + (i - 1.5) * width
        ax.errorbar(
            xs,
            sub["concordance"],
            yerr=[
                sub["concordance"] - sub["ci_low"],
                sub["ci_high"] - sub["concordance"],
            ],
            fmt="o",
            ms=5.5,
            color=colour,
            lw=1.3,
            capsize=2.6,
            label=label,
        )
    ax.axhline(0.5, color="0.35", ls="--", lw=0.9)
    ax.set_xticks(np.arange(len(REGIONS)))
    ax.set_xticklabels(
        [
            f"{REGION_LABELS[r]}\nn = "
            f"{int(by_region[by_region['level'] == r]['n_pairs'].iloc[0]):,} pairs"
            for r in REGIONS
        ]
    )
    ax.set_ylabel("Within-pair concordance\n(positive scored above its matched negative)")
    ax.set_title(
        "Matched-pair discrimination by genomic region\nmean over RBPs, 95% RBP-bootstrap interval"
    )
    ax.legend(loc="upper right", ncol=2)
    save(fig, "F3_auroc_by_genomic_region")

    # ---------------------------------------------------------------- F4 protein family
    fig, axes = plt.subplots(1, 4, figsize=(12.2, 4.0), sharey=True)
    family_order = (
        rbp[rbp["run"] == order[0]]
        .groupby("rbd_family_main")["auroc"]
        .agg(["mean", "size"])
        .query("size >= 3")
        .sort_values("mean")
        .index.tolist()
    )
    for j, run in enumerate(order):
        ax = axes[j]
        d = rbp[rbp["run"] == run].copy()
        d["fam"] = np.where(d["rbd_family_main"].isin(family_order), d["rbd_family_main"], "other")
        families = family_order + ["other"]
        label, colour = RUNS[run]
        for i, family in enumerate(families):
            values = d.loc[d["fam"] == family, "auroc"].dropna().to_numpy()
            if not len(values):
                continue
            # The jitter is cosmetic, so it gets its own generator per column.
            jitter = np.random.default_rng(i).normal(0, 0.07, len(values))
            ax.scatter(
                np.full(len(values), i) + jitter,
                values,
                s=14,
                alpha=0.6,
                color=colour,
                edgecolor="white",
                lw=0.3,
            )
            ax.plot([i - 0.3, i + 0.3], [values.mean()] * 2, color="0.1", lw=2)
        ax.axhline(0.5, color="0.35", ls="--", lw=0.9)
        ax.set_xticks(range(len(families)))
        ax.set_xticklabels(
            [f"{f}\n(n={int((d['fam'] == f).sum())})" for f in families],
            rotation=35,
            ha="right",
            fontsize=7.2,
        )
        test = categorical[
            (categorical["run"] == run) & (categorical["variable"] == "rbd_family_main")
        ]
        text = (
            f"permutation p = {test['p_perm'].iloc[0]:.3f}\nη² = {test['eta_squared'].iloc[0]:.3f}"
            if len(test)
            else ""
        )
        ax.text(
            0.03,
            0.03,
            text,
            transform=ax.transAxes,
            fontsize=7.2,
            va="bottom",
            bbox={"fc": "white", "ec": "0.8", "lw": 0.5, "pad": 2},
        )
        ax.set_title(label, color=colour)
    axes[0].set_ylabel("AUROC (per RBP)")
    fig.suptitle(
        "AUROC by RNA-binding-domain family; black bars are group means",
        y=1.02,
        fontsize=10.5,
        fontweight="bold",
    )
    save(fig, "F4_auroc_by_protein_family")

    # ---------------------------------------------------------------- F5 repeat content
    fig, axes = plt.subplots(1, 2, figsize=(10.4, 4.0))
    ax = axes[0]
    for run in order:
        d = rbp[rbp["run"] == run]
        label, colour = RUNS[run]
        x = d["repeat_fraction_mean"].to_numpy(float)
        y = d["auroc"].to_numpy(float)
        finite = np.isfinite(x) & np.isfinite(y)
        ax.scatter(
            x[finite],
            y[finite],
            s=14,
            alpha=0.6,
            color=colour,
            edgecolor="white",
            lw=0.3,
            label=label,
        )
        ascending = np.argsort(x[finite])
        ax.plot(
            x[finite][ascending],
            pd.Series(y[finite][ascending]).rolling(17, center=True, min_periods=4).mean(),
            color=colour,
            lw=1.6,
        )
    ax.axhline(0.5, color="0.35", ls="--", lw=0.9)
    ax.set_xlabel("Repeat fraction of the window (mean over the RBP's sites)")
    ax.set_ylabel("AUROC (per RBP)")
    ax.set_title("Between RBPs")
    ax.legend(loc="lower left", fontsize=7.4)
    ax = axes[1]
    for i, run in enumerate(order):
        label, colour = RUNS[run]
        sub = (
            marginal[(marginal["variable"] == "repeat_t") & (marginal["run"] == run)]
            .drop_duplicates("level")
            .set_index("level")
            .reindex(TERTILES)
        )
        xs = np.arange(len(TERTILES)) + (i - 1.5) * 0.18
        ax.errorbar(
            xs,
            sub["concordance"],
            yerr=[sub["concordance"] - sub["ci_low"], sub["ci_high"] - sub["concordance"]],
            fmt="s",
            ms=5,
            color=colour,
            lw=1.3,
            capsize=2.6,
            label=label,
        )
    ax.axhline(0.5, color="0.35", ls="--", lw=0.9)
    ax.set_xticks(range(len(TERTILES)))
    ax.set_xticklabels([f"{t}\nrepeat tertile" for t in TERTILES])
    ax.set_ylabel("Within-pair concordance")
    ax.set_title("Within matched pairs")
    fig.suptitle(
        "AUROC and matched-pair discrimination against repeat content",
        y=1.02,
        fontsize=10.5,
        fontweight="bold",
    )
    save(fig, "F5_auroc_vs_repeat_content")

    # ---------------------------------------------------------------- F6 joint similarity
    bands = rbp[rbp["run"] == order[0]][["rbp", "identity_group"]]
    pair = pair.merge(bands.rename(columns={"rbp": "RBP"}), on="RBP", how="left")
    pair["rna_band"] = pd.qcut(
        pair["rna_verbatim_cov_mean"].rank(method="first"),
        4,
        labels=["Q1 (lowest)", "Q2", "Q3", "Q4 (highest)"],
    )
    fig, axes = plt.subplots(1, 4, figsize=(13.2, 3.7))
    for j, run in enumerate(order):
        ax = axes[j]
        d = pair.dropna(subset=["identity_group", "rna_band", f"correct_{run}"])
        per_rbp = (
            d.groupby(["RBP", "identity_group", "rna_band"], observed=True)[f"correct_{run}"]
            .mean()
            .reset_index()
        )
        matrix = per_rbp.pivot_table(
            index="identity_group", columns="rna_band", values=f"correct_{run}", observed=True
        ).reindex([b for b in IDENTITY_BANDS if b in per_rbp["identity_group"].unique()])
        counts = (
            d.groupby(["identity_group", "rna_band"], observed=True)
            .size()
            .unstack()
            .reindex(matrix.index)[matrix.columns]
        )
        image = ax.imshow(matrix.to_numpy(), cmap="RdBu_r", vmin=0.42, vmax=0.58, aspect="auto")
        for a in range(matrix.shape[0]):
            for b in range(matrix.shape[1]):
                value = matrix.to_numpy()[a, b]
                if np.isfinite(value):
                    ax.text(
                        b,
                        a,
                        f"{value:.3f}\n{int(counts.to_numpy()[a, b]):,}",
                        ha="center",
                        va="center",
                        fontsize=6.3,
                        color="white" if abs(value - 0.5) > 0.045 else "0.1",
                    )
        ax.set_xticks(range(matrix.shape[1]))
        ax.set_xticklabels(matrix.columns, rotation=30, ha="right", fontsize=7)
        ax.set_yticks(range(matrix.shape[0]))
        ax.set_yticklabels(matrix.index, fontsize=7)
        ax.set_title(RUNS[run][0], color=RUNS[run][1])
        ax.grid(False)
        if j == 0:
            ax.set_ylabel("Protein identity to\nCORAL training set")
        ax.set_xlabel("Verbatim RNA coverage\nby a training RNA")
    colourbar = fig.colorbar(image, ax=axes, fraction=0.016, pad=0.012)
    colourbar.set_label("Within-pair concordance\n(mean over RBPs)", fontsize=7.5)
    fig.suptitle(
        "Joint RNA × protein similarity to CORAL's training data; cells show "
        "concordance and the number of matched pairs",
        y=1.04,
        fontsize=10.5,
        fontweight="bold",
    )
    save(fig, "F6_joint_rna_protein_training_similarity")

    # ---------------------------------------------------------------- F7 forest plot
    forest = assoc[(assoc["scope"] == "all_RBPs") & (assoc["run"].isin(order))].copy()
    significant = forest.groupby("feature")["q_bh"].apply(lambda s: (s < q_threshold).sum())
    forest = forest[forest["feature"].isin(significant[significant >= 1].index)]
    forest = forest[forest["block"].isin(FOREST_BLOCKS)]
    forest["block"] = pd.Categorical(forest["block"], FOREST_BLOCKS, ordered=True)
    rows = (
        forest.groupby(["block", "feature", "description"], observed=True)["rho"]
        .mean()
        .reset_index()
        .sort_values(["block", "rho"])
    )
    fig, ax = plt.subplots(figsize=(8.6, 0.30 * len(rows) + 1.6))
    positions: dict[str, float] = {}
    labels, boundaries = [], []
    y = 0.0
    for block in FOREST_BLOCKS:
        sub = rows[rows["block"] == block]
        if sub.empty:
            continue
        boundaries.append((y - 0.5, block))
        for _, r in sub.iterrows():
            positions[r["feature"]] = y
            labels.append(r["description"])
            y += 1
        y += 0.6
    for i, run in enumerate(order):
        label, colour = RUNS[run]
        s = forest[forest["run"] == run]
        yy = s["feature"].map(positions).to_numpy(float) + (i - 1.5) * 0.17
        ax.errorbar(
            s["rho"],
            yy,
            xerr=[s["rho"] - s["ci_low"], s["ci_high"] - s["rho"]],
            fmt="o",
            ms=3.6,
            lw=1.0,
            color=colour,
            capsize=1.6,
            label=label,
        )
        marked = s[s["q_bh"] < q_threshold]
        ax.scatter(
            marked["rho"],
            marked["feature"].map(positions).to_numpy(float) + (i - 1.5) * 0.17,
            s=26,
            facecolor="none",
            edgecolor=colour,
            lw=1.1,
            zorder=5,
        )
    ax.axvline(0, color="0.3", lw=1.0)
    for boundary, block in boundaries:
        ax.axhline(boundary, color="0.85", lw=0.7)
        ax.text(
            -0.97, boundary + 0.25, block.upper(), fontsize=7.4, fontweight="bold", color="0.35"
        )
    ax.set_yticks([positions[f] for f in rows["feature"]])
    ax.set_yticklabels(labels, fontsize=7.2)
    ax.set_ylim(-1.2, y - 0.4)
    ax.set_xlim(-1.0, 1.0)
    ax.invert_yaxis()
    ax.set_xlabel("Spearman ρ with AUROC across RBPs (95% RBP-bootstrap interval)")
    ax.set_title(
        "Effect sizes of candidate explanations for AUROC heterogeneity\n"
        "rings mark BH q < 0.05 within arm; only features significant in at least one arm",
        fontsize=9.5,
    )
    ax.legend(loc="lower right", ncol=2, fontsize=7.4)
    save(fig, "F7_forest_effect_sizes")

    # ---------------------------------------------------------------- F8 correlation heatmap
    d = rbp[rbp["run"] == "frozen_dnabert2_l1001"]
    columns = [c for c in HEATMAP_VARIABLES if c in d.columns]
    correlation = d[columns].corr(method="spearman")
    fig, ax = plt.subplots(figsize=(8.6, 7.4))
    image = ax.imshow(correlation.to_numpy(), cmap="RdBu_r", vmin=-1, vmax=1)
    ax.set_xticks(range(len(columns)))
    ax.set_yticks(range(len(columns)))
    ax.set_xticklabels([HEATMAP_VARIABLES[c] for c in columns], rotation=55, ha="right", fontsize=7)
    ax.set_yticklabels([HEATMAP_VARIABLES[c] for c in columns], fontsize=7)
    for a in range(len(columns)):
        for b in range(len(columns)):
            value = correlation.to_numpy()[a, b]
            if np.isfinite(value) and abs(value) >= 0.45 and a != b:
                ax.text(
                    b,
                    a,
                    f"{value:.2f}",
                    ha="center",
                    va="center",
                    fontsize=5.6,
                    color="white" if abs(value) > 0.7 else "0.15",
                )
    ax.grid(False)
    fig.colorbar(image, ax=ax, fraction=0.035, label="Spearman ρ between RBP-level variables")
    ax.set_title(
        f"Dependence among the candidate explanatory variables ({d['rbp'].nunique()} RBPs)\n"
        "values shown where |ρ| ≥ 0.45; AUROC is the last row and column"
    )
    save(fig, "F8_explanatory_correlation_heatmap")
    print("all figures written")
