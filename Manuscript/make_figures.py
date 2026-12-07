"""Assemble the article figures from the clean, numbered experiment PDFs."""

import argparse
from contextlib import ExitStack
from hashlib import sha256
from io import BytesIO
from pathlib import Path
from string import ascii_lowercase
from tempfile import NamedTemporaryFile

from fontTools import subset
from fontTools.ttLib import TTFont
import matplotlib
import pymupdf as pdf


PAPER = Path(__file__).resolve().parent
SOURCES = PAPER.parent / "figures"
MAIN = "02_check_causal_pipeline"
LEVELS = "02_3_check_uncertainty_escalation"
GRANGER = "02_3_1_check_granger_order_sensitivity"
DRIVER = "03_check_common_driver"

# Paths are listed in reading order. Each tuple makes one manuscript page.
FIGURES = {
    "f01": (f"{MAIN}/00_model_truth", f"{DRIVER}/00_system_design"),
    "f02": (f"{MAIN}/01_where_dating_error_falls", f"{MAIN}/06_how_far_records_drift_apart"),
    "f03": (f"{MAIN}/07_shape_recovery",),
    "f04": ("02_10_check_jitter_assignment/01_record_assignment",),
    "f05": (f"{LEVELS}/04_linear_shape_response",),
    "f06": (f"{GRANGER}/00_why_exact_recovery_rises_under_constant_uncertainty",),
    "f07": (f"{DRIVER}/02_xy_recovery_with_and_without_z",),
    "f08": ("03_1_check_driver_uncertainty_shape/01_xy_decisions_by_shape_of_z_uncertainty",),
    "fa01": (f"{MAIN}/08_experiment_workflow",),
    "fd01": ("02_9_check_jitter_overlap/01_window_overlap",),
    "fd02": ("02_12_check_jitter_window_width/00_how_window_width_redistributes_error",),
    "fe01": (f"{GRANGER}/02_exact_recovery_with_one_or_two_lags",),
    "fe02": (f"{LEVELS}/05_nonlinear_shape_response",),
    "fe03": (f"{LEVELS}/06_independent_shape_response",),
    "ff01": ("02_11_check_causal_lag_sensitivity/01_exact_recovery_by_delay",),
    "ff02": ("02_13_check_process_memory/01_forward_reconstruction_and_reverse_timing",),
    "fg01": (f"{DRIVER}/03_wrong_arrows_and_unresolved_decisions",),
}


def panel_font():
    path = Path(matplotlib.get_data_path()) / "fonts/ttf/DejaVuSans-Bold.ttf"
    with TTFont(path, recalcTimestamp=False) as font:
        options = subset.Options()
        options.drop_tables += ["FFTM"]
        subsetter = subset.Subsetter(options)
        subsetter.populate(text="(" + ascii_lowercase + ")")
        subsetter.subset(font)
        buffer = BytesIO()
        font.save(buffer)
    return buffer.getvalue()


def spans(page):
    for block in page.get_text("dict", flags=pdf.TEXTFLAGS_DICT & ~pdf.TEXT_PRESERVE_IMAGES)["blocks"]:
        for line in block.get("lines", []):
            yield from line["spans"]


def relabel_panels(page, source, offset, font_data):
    """Replace the native Matplotlib panel letters while keeping the artwork vector."""
    labels = sorted(
        (s for s in spans(page) if s["font"] == "DejaVuSans-Bold" and s["size"] == 12
         and len(s["text"].strip()) == 1 and s["text"].strip() in ascii_lowercase),
        key=lambda s: s["text"].strip(),
    )
    expected = ascii_lowercase[:len(labels)]
    if not labels or "".join(s["text"].strip() for s in labels) != expected:
        raise ValueError(f"{source}: expected consecutive native panel letters starting at a")
    for label in labels:
        box = pdf.Rect(label["bbox"])
        centre = (box.tl + box.br) / 2
        # A point inside a glyph removes just that text character, even near a heading.
        page.add_redact_annot(pdf.Rect(centre.x - .3, centre.y - .3,
                                       centre.x + .3, centre.y + .3), fill=False)
    page.apply_redactions(images=pdf.PDF_REDACT_IMAGE_NONE, graphics=pdf.PDF_REDACT_LINE_ART_NONE)

    page.insert_font(fontname="PaperPanel", fontbuffer=font_data)
    font = pdf.Font(fontbuffer=font_data)
    for i, label in enumerate(labels, start=offset):
        x, y = label["origin"]
        left = font.text_length("(", fontsize=label["size"])
        # The shape-profile headings begin immediately to the right of the old letters.
        if source == f"{MAIN}/01_where_dating_error_falls":
            left *= 2
        page.insert_text((x - left, y), f"({ascii_lowercase[i]})", fontsize=label["size"],
                         fontname="PaperPanel", color=(0, 0, 0))
    return len(labels)


def stack_pages(parts, equal_width, gap=12):
    """Stack whole vector pages, centering each plate and preserving its aspect ratio."""
    width = max(doc[0].rect.width for doc in parts)
    sizes = []
    for doc in parts:
        rect = doc[0].rect
        scale = width / rect.width if equal_width else 1
        sizes.append((rect.width * scale, rect.height * scale))
    out = pdf.open()
    canvas = out.new_page(width=width, height=sum(h for _, h in sizes) + gap * (len(parts) - 1))
    y = 0
    for doc, (w, h) in zip(parts, sizes):
        x = (width - w) / 2
        canvas.show_pdf_page(pdf.Rect(x, y, x + w, y + h), doc, 0)
        y += h + gap
    return out


def assemble(name, font_data):
    with ExitStack() as opened:
        parts = []
        count = 0
        for source in FIGURES[name]:
            doc = opened.enter_context(pdf.open(SOURCES / (source + ".pdf")))
            if len(doc) != 1:
                raise ValueError(f"{source}: expected one source page")
            count += relabel_panels(doc[0], source, count, font_data)
            parts.append(doc)
        if len(parts) == 1:
            out = parts[0]
        else:
            out = opened.enter_context(stack_pages(parts, equal_width=(name == "f01")))
        letters = [s["text"].strip() for s in spans(out[0]) if s["font"] == "DejaVuSans-Bold"
                   and s["text"].strip().startswith("(") and len(s["text"].strip()) == 3]
        required = [f"({c})" for c in ascii_lowercase[:count]]
        if sorted(letters) != required:
            raise ValueError(f"{name}: expected manuscript labels {required}, found {letters}")
        return out.tobytes(garbage=4, deflate=True, no_new_id=True)


def write_changed(path, content):
    if path.is_file() and path.read_bytes() == content:
        return
    with NamedTemporaryFile(dir=path.parent, delete=False) as temporary:
        temporary.write(content)
    Path(temporary.name).replace(path)


def refresh_checksums(directory):
    path = PAPER / "figure_manifest.md"
    head, marker, _ = path.read_text(encoding="utf-8").partition("~~~text\n")
    if not marker:
        raise ValueError(f"{path}: checksum block missing")
    rows = [f"{key}.pdf  {sha256((directory / (key + '.pdf')).read_bytes()).hexdigest()}"
            for key in FIGURES]
    write_changed(path, (head + marker + "\n".join(rows) + "\n~~~\n").encode())


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--only", nargs="+", choices=FIGURES, metavar="ID",
                        help="Build selected figure IDs, e.g. f01 f02. Default: all.")
    parser.add_argument("--output-dir", type=Path, default=PAPER / "figures")
    args = parser.parse_args()
    directory = args.output_dir.resolve()
    directory.mkdir(parents=True, exist_ok=True)
    font_data = panel_font()
    for name in args.only or FIGURES:
        data = assemble(name, font_data)
        write_changed(directory / (name + ".pdf"), data)
        print(f"{name}.pdf <- {', '.join(FIGURES[name])}")
    if directory == PAPER / "figures" and all((directory / (k + ".pdf")).is_file() for k in FIGURES):
        refresh_checksums(directory)


if __name__ == "__main__":
    main()
