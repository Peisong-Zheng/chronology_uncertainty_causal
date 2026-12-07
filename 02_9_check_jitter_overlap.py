"""Compare jitter in the same three age intervals in both records with jitter in different intervals."""

from importlib import import_module
from pathlib import Path

core = import_module("02_check_causal_pipeline")
from toolbox.one_step_experiments import run_cli, run_study

# Each row names the ordered pair, then the shape of uncertainty for X and for Y.
SHAPE_PAIRS = [
    ("JAJA", "JA", "JA"), ("JBJB", "JB", "JB"),
    ("JAJB", "JA", "JB"), ("JBJA", "JB", "JA"),
]
SCIENCE = {**core.SCIENCE, "pairs": SHAPE_PAIRS}
STUDY = Path(__file__).stem
DATA_DIR = core.PROCESSED / STUDY / "one_step"
FIGURE_DIR = core.ROOT / "figures" / STUDY
NOTES_DIR = core.ROOT / "agent/figure_notes" / STUDY


def main(prepare_only=False):
    return run_study(SCIENCE, DATA_DIR, FIGURE_DIR, NOTES_DIR, core.N_WORKERS,
                     sources=core.FIT_SOURCES, prepare_only=prepare_only or core.PREPARE_ONLY, fit=core.RUN_CAUSAL)


if __name__ == "__main__":
    run_cli(__doc__, main, SCIENCE, DATA_DIR, FIGURE_DIR, NOTES_DIR)
