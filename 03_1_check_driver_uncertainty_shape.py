"""Does the shape of uncertainty in Z affect the inferred X–Y link at matched RMS?

X and Y retain accurate dates. The accurate and constant-shape cases share
exact fits with 03. --prepare-only writes inputs and the Z chronology design
figure. --figures-only reads committed fits.
"""

from importlib import import_module
from pathlib import Path

main_study = import_module("03_check_common_driver")
from toolbox.common_driver_inputs import prepare_inputs

core = main_study.core
DRIVER_SHAPES = ["C", "L", "E", "JA"]
ASSIGNMENTS = [("accurate", "accurate", ()), *[("z_only", shape, ("z",)) for shape in DRIVER_SHAPES]]
STUDY = Path(__file__).stem
DATA = core.PROCESSED / STUDY / "one_step"
FIGURES = core.ROOT / "figures" / STUDY
NOTES = core.ROOT / "agent" / "figure_notes" / STUDY


def main(*, prepare_only=False, figures_only=False):
    cases, diagnostics, profiles, _ = prepare_inputs(core.SCIENCE, main_study.MODEL, ASSIGNMENTS,
                                                     core.DATA_DIR, DATA)
    from toolbox.common_driver_figures import plot_shape_design, plot_shape_results
    design = dict(envelopes=profiles, target_rms_years=core.SCIENCE["levels"][core.MAIN_LEVEL],
                  analysis_bounds=(core.SCIENCE["analysis_old"], core.SCIENCE["analysis_young"]))
    if prepare_only:
        plot_shape_design(diagnostics, DATA, FIGURES, NOTES, **design)
        return
    from toolbox.common_driver_jobs import run_analyses
    _, outcomes = run_analyses(cases, DATA, main_study.FITS, core.SCIENCE["methods"],
                               workers=core.N_WORKERS, figures_only=figures_only)
    plot_shape_results(outcomes, diagnostics, DATA, FIGURES, NOTES, **design)


if __name__ == "__main__":
    main_study.cli(main, __doc__)
