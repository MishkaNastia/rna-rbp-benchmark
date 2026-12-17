"""Regenerate every summary table, statistic and figure from the saved results in figures/.

    python analysis/reproduce.py

Checks the saved input CSVs against conf/figures.sha256, recomputes the summaries and
consistency checks (verify.py, tables.py) and the statistical tests (statistical_tests.py), and
draws all figures (figures.py). CPU only, offline, under a minute. It never trains, scores or
embeds anything and fails if an input CSV is missing or altered.
"""

import statistical_tests

import figures
import verify

if __name__ == "__main__":
    verify.verify()
    statistical_tests.main()
    for plot in figures.ALL:
        plot()
    print("Regenerated the derived CSVs and figures in figures/.")
