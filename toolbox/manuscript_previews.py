"""Make reading previews from the manuscript PDFs and their figure descriptions."""

from io import BytesIO
from pathlib import Path
import re


def read_preview_captions(manifest_path):
    """Read the final column of each figure row in the manuscript manifest."""
    captions = {}
    for line in Path(manifest_path).read_text(encoding="utf-8").splitlines():
        if not line.startswith("|"):
            continue
        cells = line.strip().strip("|").split("|")
        match = re.search(r"\]\(figures/(f[a-z]?\d+)\.pdf\)", cells[0])
        if match:
            key = match.group(1)
            caption = cells[-1].strip()
            if not caption or key in captions:
                raise ValueError(f"Empty or duplicate preview caption for {key} in {manifest_path}")
            captions[key] = caption
    return captions


def captioned_png(pdf_bytes, figure_id, description):
    """Render the complete vector page at 160 dpi and append the figure description."""
    import pymupdf
    from PIL import Image
    from toolbox.plotting import save_captioned_raster

    match = re.fullmatch(r"f([a-z]?)(\d+)", figure_id)
    if not match:
        raise ValueError(f"Invalid manuscript figure ID: {figure_id}")
    number = f"{match.group(1).upper()}{int(match.group(2))}"
    title = f"Figure {number}."
    dpi = 160
    with pymupdf.open(stream=pdf_bytes, filetype="pdf") as document:
        if len(document) != 1:
            raise ValueError(f"{figure_id}: expected one manuscript figure page")
        pixmap = document[0].get_pixmap(dpi=dpi, colorspace=pymupdf.csRGB, alpha=False)
        plot = Image.frombytes("RGB", (pixmap.width, pixmap.height), pixmap.samples)
    buffer = BytesIO()
    save_captioned_raster(plot, buffer, {"title": title, "caption": f"{title} {description}"}, dpi)
    return buffer.getvalue()
