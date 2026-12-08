"""Shared exports for the two matched-chronology experiments."""

from io import BytesIO
import json
import string
from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np

from sync_manuscript_figures import sync_after_export, write_changed
from toolbox.plotting import _save_captioned_png

ROOT = Path(__file__).resolve().parents[1]


def figure_metadata_directory(data_dir, metadata_dir=None):
    if metadata_dir is not None:
        return Path(metadata_dir)
    directory = Path(data_dir)
    study = directory.parent.name if directory.name == "matched_shapes" else directory.name
    return ROOT / "agent" / "figure_notes" / study


def project_path(path):
    resolved = Path(path).resolve()
    return resolved.relative_to(ROOT).as_posix() if resolved.is_relative_to(ROOT) else resolved.as_posix()


def write_catalog(notes, entries):
    (notes / "captions.json").write_text(
        json.dumps(dict(sorted(entries.items())), indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    lines = ["# Figure captions", "", "PDFs contain the plots. PNGs include the captions below.", ""]
    for name, item in sorted(entries.items()):
        lines.extend([f"## {name}", ""])
        if item["caption"].startswith(item["title"].rstrip(".") + "."):
            lines.extend([item["caption"], ""])
        else:
            lines.extend([item["title"], "", item["caption"], ""])
    (notes / "captions.md").write_text("\n".join(lines), encoding="utf-8")


def export_figure(fig, axes, output_dir, stem, title, caption, data_dir, metadata_dir=None):
    """Write a plot-only PDF, a PNG with its caption and a searchable caption entry."""
    output = Path(output_dir)
    notes = figure_metadata_directory(data_dir, metadata_dir)
    output.mkdir(parents=True, exist_ok=True)
    notes.mkdir(parents=True, exist_ok=True)
    panels = np.asarray(axes, dtype=object).ravel().tolist()
    for letter, ax in zip(string.ascii_lowercase, panels, strict=False):
        if not any(item.get_gid() == "panel-label" for item in ax.texts):
            ax.annotate(letter, (0, 1), xycoords="axes fraction", xytext=(-7, 3),
                        textcoords="offset points", ha="right", va="bottom", annotation_clip=False,
                        fontsize=12, fontweight="bold", color="black", gid="panel-label")
    entry = {"title": title, "caption": caption, "source_directory": project_path(data_dir),
             "pdf": f"{stem}.pdf", "png": f"{stem}.png"}
    try:
        with mpl.rc_context({"pdf.fonttype": 42, "ps.fonttype": 42}):
            buffer = BytesIO()
            fig.savefig(buffer, format="pdf", bbox_inches="tight", pad_inches=.15, facecolor="white")
            write_changed(output / entry["pdf"], buffer.getvalue())
        _save_captioned_png(fig, output / entry["png"], entry)
    finally:
        plt.close(fig)
    catalog = notes / "captions.json"
    entries = json.loads(catalog.read_text(encoding="utf-8")) if catalog.is_file() else {}
    entries[stem] = entry
    write_catalog(notes, entries)
    sync_after_export(output / entry["pdf"])
    return stem

