"""Locations of every input and output, relative to the repository root.

Every script of this repository imports this module and builds its file names with the functions below, so the
scripts can be started from any working directory:

    python -I -B code/figure1/plot_figure1.py

    data(...)          data/processed/   processed input tables shipped with the repository
    external(...)      data/external/    published third-party tables that the reader downloads (see README)
    large(...)         data/large/       large inputs deposited with the mass-spectrometry data (see data/LARGE_FILES.tsv)
    asset(...)         assets/           rendered structure images and drawings that panels embed
    intermediate(...)  output/intermediate/   tables written by one script and read by another
    figure(...)        output/figures/
    table(...)         output/tables/
    statistic(...)     output/statistics/

Three environment variables move a location without editing any script:
    YEAG_EXTERNAL_DATA   folder to use in place of data/external/
    YEAG_LARGE_DATA      folder to use in place of data/large/
    YEAG_OUTPUT          folder to use in place of output/
"""
import os
import sys

ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
CODE = os.path.join(ROOT, "code")
DATA = os.path.join(ROOT, "data", "processed")
EXTERNAL = os.path.abspath(os.environ.get("YEAG_EXTERNAL_DATA", os.path.join(ROOT, "data", "external")))
LARGE = os.path.abspath(os.environ.get("YEAG_LARGE_DATA", os.path.join(ROOT, "data", "large")))
ASSETS = os.path.join(ROOT, "assets")
OUTPUT = os.path.abspath(os.environ.get("YEAG_OUTPUT", os.path.join(ROOT, "output")))
INTERMEDIATE = os.path.join(OUTPUT, "intermediate")
FIGURES = os.path.join(OUTPUT, "figures")
TABLES = os.path.join(OUTPUT, "tables")
STATISTICS = os.path.join(OUTPUT, "statistics")

for _d in (INTERMEDIATE, FIGURES, TABLES, STATISTICS):
    os.makedirs(_d, exist_ok=True)


def _must_exist(path, what, hint):
    if not os.path.exists(path):
        raise FileNotFoundError(f"{what} not found: {path}\n{hint}")
    return path


def data(*parts):
    """A processed input table shipped in data/processed/."""
    return os.path.join(DATA, *parts)


def external(*parts):
    """A published third-party file under data/external/ (not redistributed; the README says where to get it)."""
    return _must_exist(os.path.join(EXTERNAL, *parts), "External published file",
                       "Download it as described in the README (section 'External published data') and place it "
                       "under data/external/, or set YEAG_EXTERNAL_DATA.")


def large(*parts):
    """A large input listed in data/LARGE_FILES.tsv (deposited with the mass-spectrometry data)."""
    return _must_exist(os.path.join(LARGE, *parts), "Large input file",
                       "It is listed in data/LARGE_FILES.tsv; place it under data/large/ or set YEAG_LARGE_DATA.")


def asset(*parts):
    """A rendered image or drawing in assets/."""
    return os.path.join(ASSETS, *parts)


def intermediate(*parts):
    """A table written by one script of this repository and read by another (output/intermediate/)."""
    return os.path.join(INTERMEDIATE, *parts)


def need(path):
    """Return path if it exists; otherwise stop with the name of the missing intermediate (run the earlier steps first)."""
    return _must_exist(path, "Intermediate table", "Run the earlier steps first (see run_all.sh for the order).")


def figure(*parts):
    return os.path.join(FIGURES, *parts)


def table(*parts):
    return os.path.join(TABLES, *parts)


def statistic(*parts):
    return os.path.join(STATISTICS, *parts)


def use(*folders):
    """Put code/<folder> on the module search path (python -I leaves the script directory out)."""
    for f in folders:
        p = os.path.join(CODE, f)
        if p not in sys.path:
            sys.path.insert(0, p)
