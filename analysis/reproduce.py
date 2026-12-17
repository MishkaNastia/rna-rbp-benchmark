"""Regenerate every table, statistic and figure from the saved results in figures/.

    python analysis/reproduce.py

Checks the saved CSVs against conf/figures.sha256 and recomputes the summaries and consistency
checks (verify.py, tables.py), the statistical tests (statistical_tests.py), the LaTeX tables
(latex_tables.py, figures/tables/) and all figures (figures.py). CPU only, offline.

If a local, untracked report/ folder exists, the manuscript's tables and figures are copied
into it; the repository itself never depends on it.
"""

import shutil

import figures
import latex_tables
import statistical_tests
import verify


def sync_report():
    """Copy the manuscript's tables and figures into report/ when it exists locally."""
    report = figures.INPUT.parent / "report"
    if not report.is_dir():
        return
    for folder in ("tables", "figures"):
        (report / folder).mkdir(exist_ok=True)
    for tex in latex_tables.OUT.glob("*.tex"):
        shutil.copy2(tex, report / "tables" / tex.name)
    for name in figures.REPORT_FIGURES:
        for ext in ("pdf", "png"):
            shutil.copy2(figures.OUT / f"{name}.{ext}", report / "figures" / f"{name}.{ext}")
    print(f"Copied the manuscript tables and figures into {report}.")


if __name__ == "__main__":
    verify.verify()
    statistical_tests.main()
    latex_tables.main()
    for plot in figures.ALL:
        plot()
    sync_report()
    print("Regenerated figures/ and figures/tables/.")
