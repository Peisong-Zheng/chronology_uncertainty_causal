"""Redraw all 45 existing 02/03 figures from saved results, without fitting.

Run from the project root with the production Python environment. The 01 and
02_2 notebooks have no saved results here and are not executed. The 04 branches
are outside this publication-style redraw.
"""

from pathlib import Path
import os
import subprocess
import sys


ROOT = Path(__file__).resolve().parents[1]
SCRIPTS = ["redraw_main_figures.py", "redraw_sensitivity_figures.py",
           "redraw_notebook_figures.py", "redraw_branch_figures.py"]


def main():
    environment = os.environ.copy()
    for name in ["OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS",
                 "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS", "BLIS_NUM_THREADS"]:
        environment[name] = "1"
    environment["MPLBACKEND"] = "Agg"
    environment["PYTHONUTF8"] = "1"
    environment["PYTHONIOENCODING"] = "utf-8"
    for name in SCRIPTS:
        print(f"Redrawing saved figures: {name}", flush=True)
        subprocess.run([sys.executable, "-u", str(ROOT / "agent" / name)],
                       cwd=ROOT, env=environment, check=True)
    print("Redrew 45 saved 02/03 figures as plot-only PDFs and captioned PNGs. "
          "The 01/02_2 calculations and all 04 figures were left untouched.",
          flush=True)


if __name__ == "__main__":
    main()
