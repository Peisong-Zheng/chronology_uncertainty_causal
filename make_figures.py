"""Assemble the article figures from the clean, numbered experiment PDFs."""

import argparse
from contextlib import ExitStack, nullcontext
from io import BytesIO
from pathlib import Path
from string import ascii_lowercase
from sync_manuscript_figures import publication_lock, publish_pdf, refresh_checksums, write_changed


ROOT = Path(__file__).resolve().parent
PAPER = ROOT / "Manuscript"
SOURCES = ROOT / "figures"
OUTPUT = SOURCES / Path(__file__).stem
MAIN = "02_check_causal_pipeline"
LEVELS = "02_3_check_uncertainty_escalation"
GRANGER = "02_3_1_check_granger_order_sensitivity"
DRIVER = "03_check_common_driver"

# Paths are listed in reading order. Each tuple makes one manuscript page.
FIGURES = {
    "f01": (f"{MAIN}/00_model_truth", f"{DRIVER}/04_common_driver_networks"),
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

# Each bivariate column is one panel. The common-driver panels keep their
# established letters in the paper when the three response curves share a–c.
FIGURE_ONE_PANELS = {
    f"{MAIN}/00_model_truth": "abc",
    f"{DRIVER}/04_common_driver_networks": "gh",
}


def panel_font():
    from fontTools import subset
    from fontTools.ttLib import TTFont
    import matplotlib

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
    import pymupdf as pdf

    for block in page.get_text("dict", flags=pdf.TEXTFLAGS_DICT & ~pdf.TEXT_PRESERVE_IMAGES)["blocks"]:
        for line in block.get("lines", []):
            yield from line["spans"]


def relabel_panels(page, source, offset, font_data, target_letters=None):
    """Replace the native Matplotlib panel letters while keeping the artwork vector."""
    import pymupdf as pdf

    labels = sorted(
        (s for s in spans(page) if s["font"] == "DejaVuSans-Bold" and s["size"] == 12
         and len(s["text"].strip()) == 1 and s["text"].strip() in ascii_lowercase),
        key=lambda s: s["text"].strip(),
    )
    expected = ascii_lowercase[:len(labels)]
    if not labels or "".join(s["text"].strip() for s in labels) != expected:
        raise ValueError(f"{source}: expected consecutive native panel letters starting at a")
    if target_letters is None:
        target_letters = ascii_lowercase[offset:offset + len(labels)]
    if len(target_letters) != len(labels):
        raise ValueError(f"{source}: found {len(labels)} native panels for labels {target_letters!r}")
    for label in labels:
        box = pdf.Rect(label["bbox"])
        centre = (box.tl + box.br) / 2
        # A point inside a glyph removes just that text character, even near a heading.
        page.add_redact_annot(pdf.Rect(centre.x - .3, centre.y - .3,
                                       centre.x + .3, centre.y + .3), fill=False)
    page.apply_redactions(images=pdf.PDF_REDACT_IMAGE_NONE, graphics=pdf.PDF_REDACT_LINE_ART_NONE)

    page.insert_font(fontname="PaperPanel", fontbuffer=font_data)
    font = pdf.Font(fontbuffer=font_data)
    for letter, label in zip(target_letters, labels):
        x, y = label["origin"]
        left = font.text_length("(", fontsize=label["size"])
        # The shape-profile headings begin immediately to the right of the old letters.
        if source == f"{MAIN}/01_where_dating_error_falls":
            left *= 2
        page.insert_text((x - left, y), f"({letter})", fontsize=label["size"],
                         fontname="PaperPanel", color=(0, 0, 0))
    return target_letters


def stack_pages(parts, equal_width, gap=12):
    """Stack whole vector pages, centering each plate and preserving its aspect ratio."""
    import pymupdf as pdf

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


def omit_bivariate_equation_row(page):
    """Keep the equations on the diagnostic plot and remove its footer in the article."""
    import pymupdf as pdf

    blocks = page.get_text("blocks")
    footer = max(blocks, key=lambda block: block[3])
    text = "".join(footer[4].split())
    if not (text.startswith("Xt=") and "Yt=" in text):
        return
    page.add_redact_annot(pdf.Rect(footer[:4]), fill=False)
    page.apply_redactions(images=pdf.PDF_REDACT_IMAGE_NONE, graphics=pdf.PDF_REDACT_LINE_ART_NONE)
    bounds = page.rect
    # Give the last axis label the same bottom margin the native footer had.
    bounds.y1 = max(block[3] for block in blocks if block != footer) + (bounds.y1 - footer[3])
    page.set_cropbox(bounds)


def assemble(name, font_data):
    import pymupdf as pdf

    with ExitStack() as opened:
        parts = []
        panel_letters = ""
        for source in FIGURES[name]:
            doc = opened.enter_context(pdf.open(SOURCES / (source + ".pdf")))
            if len(doc) != 1:
                raise ValueError(f"{source}: expected one source page")
            if name == "f01" and source == f"{MAIN}/00_model_truth":
                omit_bivariate_equation_row(doc[0])
            target = FIGURE_ONE_PANELS[source] if name == "f01" else None
            panel_letters += relabel_panels(doc[0], source, len(panel_letters), font_data, target)
            parts.append(doc)
        if len(parts) == 1:
            out = parts[0]
        else:
            out = opened.enter_context(stack_pages(parts, equal_width=(name == "f01")))
        letters = [s["text"].strip() for s in spans(out[0]) if s["font"] == "DejaVuSans-Bold"
                   and s["text"].strip().startswith("(") and len(s["text"].strip()) == 3]
        required = [f"({c})" for c in panel_letters]
        if sorted(letters) != required:
            raise ValueError(f"{name}: expected manuscript labels {required}, found {letters}")
        return out.tobytes(garbage=4, deflate=True, no_new_id=True)


def build_figures(names, directory=OUTPUT, *, defer_missing=False, check=False):
    """Rebuild selected pages from native PDFs. Publish only from the canonical directory."""
    from toolbox.manuscript_previews import captioned_png, read_preview_captions

    directory = Path(directory).resolve()
    publish = directory == OUTPUT
    if not check:
        directory.mkdir(parents=True, exist_ok=True)
    captions = read_preview_captions(PAPER / "figure_manifest.md")
    font_data = panel_font()
    stale = []
    with (publication_lock() if publish else nullcontext()):
        for name in names:
            missing = [source for source in FIGURES[name] if not (SOURCES / (source + ".pdf")).is_file()]
            if missing:
                message = f"{name} needs " + ", ".join(s + ".pdf" for s in missing)
                if defer_missing:
                    print(f"Manuscript update pending: {message}")
                    continue
                raise FileNotFoundError(message)
            data = assemble(name, font_data)
            preview = captioned_png(data, name, captions[name])
            page = directory / (name + ".pdf")
            png = directory / (name + ".png")
            if check:
                products = [(page, data), (png, preview)]
                if publish:
                    products.append((PAPER / "figures" / page.name, data))
                stale.extend(path for path, content in products
                             if not path.is_file() or path.read_bytes() != content)
            else:
                write_changed(page, data)
                write_changed(png, preview)
                if publish:
                    publish_pdf(page, PAPER / "figures")
                print(f"{name} <- {', '.join(FIGURES[name])}")
        if publish:
            if not refresh_checksums(PAPER, FIGURES, check=check):
                stale.append(PAPER / "figure_manifest.md")
    return stale


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--only", nargs="+", choices=FIGURES, metavar="ID",
                        help="Build selected figure IDs, e.g. f01 f02. Default: all.")
    parser.add_argument("--output-dir", type=Path, default=OUTPUT,
                        help="Canonical PDF/PNG directory by default; other destinations are previews only.")
    args = parser.parse_args()
    directory = OUTPUT if args.output_dir.resolve() == PAPER / "figures" else args.output_dir
    build_figures(args.only or FIGURES, directory)


if __name__ == "__main__":
    main()
