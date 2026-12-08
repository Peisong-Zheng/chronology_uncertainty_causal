"""Panel labels and scoped publication exports, with captions on 02/03 PNGs."""

from pathlib import Path
from functools import lru_cache
from io import BytesIO
import json
import string

import matplotlib as mpl
import numpy as np


@lru_cache(maxsize=1)
def _publication_captions():
    """Read the reviewed 02/03 captions; other experiment exports are unchanged."""
    directory = Path(__file__).resolve().parents[1] / "agent/figure_review"
    captions = {}
    for name in ["captions_main_notebooks.json", "captions_sensitivity.json",
                 "captions_common_driver.json"]:
        path = directory / name
        if path.exists():
            entries = json.loads(path.read_text(encoding="utf-8"))
            overlap = set(captions) & set(entries)
            if overlap:
                raise ValueError(f"Duplicate figure captions: {sorted(overlap)}")
            captions.update(entries)
    return captions


def _publication_fonts(fig):
    """Use consistent typography without changing plotted data or encodings."""
    from matplotlib.text import Text

    for text in fig.findobj(match=Text):
        text.set_fontfamily("DejaVu Sans")
    for ax in fig.axes:
        ax.xaxis.label.set_fontsize(11)
        ax.yaxis.label.set_fontsize(11)
        ax.title.set_fontsize(12)
        ax.tick_params(labelsize=10, width=.8)
        for spine in ax.spines.values():
            spine.set_linewidth(.8)
        legend = ax.get_legend()
        if legend is not None:
            for text in legend.get_texts():
                text.set_fontsize(9)
            legend.get_frame().set_linewidth(.6)
    for legend in fig.legends:
        for text in legend.get_texts():
            text.set_fontsize(9)


def _caption_lines(text, draw, font, width):
    """Wrap complete caption words using their actual rendered widths."""
    lines = []
    for paragraph in text.split("\n"):
        current = ""
        for word in paragraph.split():
            candidate = f"{current} {word}" if current else word
            if current and draw.textlength(candidate, font=font) > width:
                lines.append(current)
                current = word
            else:
                current = candidate
        lines.append(current)
    return lines


def _save_captioned_png(fig, path, entry, dpi=180):
    """Append an English reading caption below the untouched plot raster."""
    from PIL import Image

    buffer = BytesIO()
    fig.savefig(buffer, format="png", dpi=dpi, bbox_inches="tight", pad_inches=.13,
                facecolor="white")
    buffer.seek(0)
    with Image.open(buffer) as rendered:
        plot = rendered.convert("RGB")
    save_captioned_raster(plot, path, entry, dpi)


def save_captioned_raster(plot, path, entry, dpi):
    """Write an RGB plot with its caption to a PNG path or binary stream."""
    from matplotlib.font_manager import FontProperties, findfont
    from PIL import Image, ImageDraw, ImageFont, PngImagePlugin

    font_path = findfont(FontProperties(family="DejaVu Sans"))
    bold_path = findfont(FontProperties(family="DejaVu Sans", weight="bold"))
    body_font = ImageFont.truetype(font_path, round(10.5 * dpi / 72))
    title_font = ImageFont.truetype(bold_path, round(11 * dpi / 72))
    margin, gap = round(.18 * dpi), round(.10 * dpi)
    width = plot.width - 2 * margin
    measure = ImageDraw.Draw(plot)
    title_lines = _caption_lines(entry["title"], measure, title_font, width)
    caption = entry["caption"]
    opening = entry["title"].rstrip(".") + "."
    if caption.startswith(opening):
        caption = caption[len(opening):].lstrip()
    body_lines = _caption_lines(caption, measure, body_font, width)
    title_height = round(title_font.size * 1.4)
    line_height = round(body_font.size * 1.45)
    extra_height = 2 * margin + gap + len(title_lines) * title_height + len(body_lines) * line_height
    canvas = Image.new("RGB", (plot.width, plot.height + extra_height), "white")
    canvas.paste(plot, (0, 0))
    draw = ImageDraw.Draw(canvas)
    draw.line((margin, plot.height + gap // 2, plot.width - margin, plot.height + gap // 2),
              fill="#D0D0D0", width=1)
    y = plot.height + margin
    for line in title_lines:
        draw.text((margin, y), line, font=title_font, fill="#111111")
        y += title_height
    y += gap
    for line in body_lines:
        draw.text((margin, y), line, font=body_font, fill="#222222")
        y += line_height
    metadata = PngImagePlugin.PngInfo()
    metadata.add_text("Title", entry["title"])
    metadata.add_text("Description", entry["caption"])
    metadata.add_text("PlotHeightPixels", str(plot.height))
    canvas.save(path, format="PNG", pnginfo=metadata, dpi=(dpi, dpi))


def add_panel_labels(axes, x=-0.10, y=1.04):
    """Label only supplied scientific axes, in their explicit reading order."""
    panels = np.asarray(axes, dtype=object).ravel().tolist()
    for ax in panels:
        for label in list(ax.texts):
            if label.get_gid() == "panel-label":
                label.remove()
    if len(panels) <= 1:
        return []
    if len(panels) > len(string.ascii_lowercase):
        raise ValueError("Specify a panel-label scheme for more than 26 panels.")
    labels = []
    for letter, ax in zip(string.ascii_lowercase, panels):
        label = ax.text(x, y, letter, transform=ax.transAxes, fontsize=14,
                        fontweight="bold", fontstyle="normal", ha="left", va="bottom",
                        color="#111111", clip_on=False, gid="panel-label")
        labels.append(label)
    return labels


def save_figure(fig, output_dir, name, axes=None):
    """Export 02/03 as plot-only PDF and captioned PNG; retain other branches."""
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    if axes is not None:
        add_panel_labels(axes)
    if output_dir.name.startswith(("02_", "03_")):
        key = f"{output_dir.name}/{name}"
        entry = _publication_captions().get(key)
        if entry is None:
            raise ValueError(f"No reviewed publication caption for {key}")
        _publication_fonts(fig)
        with mpl.rc_context({"pdf.fonttype": 42, "ps.fonttype": 42}):
            fig.savefig(output_dir / f"{name}.pdf", bbox_inches="tight", pad_inches=.13,
                        facecolor="white")
        _save_captioned_png(fig, output_dir / f"{name}.png", entry)
        return
    # Keep the chosen research canvas; do not crop to an accidental text extent.
    fig.savefig(output_dir / f"{name}.png", dpi=180)
    with mpl.rc_context({"pdf.fonttype": 42, "ps.fonttype": 42}):
        fig.savefig(output_dir / f"{name}.pdf")
