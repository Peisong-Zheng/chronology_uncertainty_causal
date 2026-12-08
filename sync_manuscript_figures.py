"""Refresh manuscript figures after a mapped experiment PDF has been exported."""

import argparse
from contextlib import closing, contextmanager
from hashlib import sha256
from pathlib import Path
import sqlite3
from tempfile import NamedTemporaryFile
import time


ROOT = Path(__file__).resolve().parent


def write_changed(path, content):
    """Replace a complete file atomically, tolerating a PDF reader's short Windows lock."""
    if path.is_file() and path.read_bytes() == content:
        return
    stream = NamedTemporaryFile(dir=path.parent, delete=False)
    temporary = Path(stream.name)
    try:
        with stream:
            stream.write(content)
        deadline = time.monotonic() + 5
        while True:
            try:
                temporary.replace(path)
                return
            except PermissionError as error:
                if getattr(error, "winerror", None) not in {5, 32, 33} or time.monotonic() >= deadline:
                    raise
                time.sleep(.05)
    finally:
        temporary.unlink(missing_ok=True)


@contextmanager
def publication_lock():
    # Two experiments can finish at once. Serialize assembly and manifest updates.
    cache = ROOT / "data" / "cache"
    cache.mkdir(parents=True, exist_ok=True)
    with closing(sqlite3.connect(cache / "manuscript_figures.lock.sqlite", timeout=120)) as db:
        db.execute("BEGIN IMMEDIATE")
        yield


def publish_pdf(source, destination):
    destination.mkdir(parents=True, exist_ok=True)
    write_changed(destination / source.name, source.read_bytes())


def refresh_checksums(paper, figures, *, check):
    path = paper / "figure_manifest.md"
    text = path.read_text(encoding="utf-8")
    head, marker, _ = text.partition("~~~text\n")
    if not marker:
        raise ValueError(f"Missing checksum block in {path}")
    rows = []
    for key in figures:
        asset = paper / "figures" / (key + ".pdf")
        if asset.is_file():
            rows.append(f"{asset.name}  {sha256(asset.read_bytes()).hexdigest()}")
    expected = head + marker + "\n".join(rows) + "\n~~~\n"
    if check:
        return expected == text
    if expected != text:
        write_changed(path, expected.encode("utf-8"))
    return True


def sync_after_export(source):
    """Rebuild just the paper pages that depend on this canonical native PDF."""
    path = Path(source).resolve()
    native = ROOT / "figures"
    if path.suffix != ".pdf" or path.parent.parent != native:
        return
    from make_figures import FIGURES, build_figures

    source_id = path.relative_to(native).with_suffix("").as_posix()
    affected = [name for name, parts in FIGURES.items() if source_id in parts]
    if affected:
        build_figures(affected, defer_missing=True)


def main():
    from make_figures import FIGURES, build_figures

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--only", nargs="+", choices=FIGURES, metavar="ID",
                        help="Refresh specific manuscript figures. The default is the full set.")
    parser.add_argument("--check", action="store_true",
                        help="Compare the canonical and manuscript outputs against the current sources.")
    args = parser.parse_args()
    stale = build_figures(args.only or FIGURES, check=args.check)
    if stale:
        parser.exit(1, "Missing or outdated:\n" + "\n".join(str(p) for p in stale) + "\n")
    if args.check:
        print("The selected manuscript figures and their canonical copies are up to date.")


if __name__ == "__main__":
    main()
