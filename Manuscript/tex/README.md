# Copernicus manuscript template

The `copernicus/` directory contains the seven unmodified files distributed together by the publisher for authors. The submission page identifies the bundle as **7.16, 3 September 2026**. The class inside this download identifies itself as **10.1.35, 8 September 2026**, and the BibTeX style as **1.6**. The SHA-256 checksum of the official ZIP downloaded on 7 December 2026 is `996038225515b56856769e7de478a7df5ef97e425e645147ea57dc72adfed4dd`. See the original copyright and license notices in the supplied files and the publisher's [bundle inventory](copernicus/README_copernicus_package_7_16.txt). [NPG submission instructions](https://www.nonlinear-processes-in-geophysics.net/submission.html) · [Publisher's ZIP](https://www.nonlinear-processes-in-geophysics.net/Copernicus_LaTeX_Package.zip) · [LaTeX Project Public License](https://www.latex-project.org/lppl/)

## Rebuilding from a local TeX installation

From the **Manuscript** directory in PowerShell, expose the bundled style directory to pdfLaTeX and BibTeX. A final path separator preserves the TeX distribution's existing search paths.

```powershell
$publisherStyles = (Resolve-Path tex/copernicus).Path.Replace('\','/')
$env:TEXINPUTS = ".;$publisherStyles;$env:TEXINPUTS;"
$env:BSTINPUTS = ".;$publisherStyles;$env:BSTINPUTS;"
pdflatex -no-shell-escape -halt-on-error main.tex
bibtex main
pdflatex -no-shell-escape -halt-on-error main.tex
pdflatex -no-shell-escape -halt-on-error main.tex
```

On Linux or macOS, the corresponding search path separator is a colon. Set `TEXINPUTS` and `BSTINPUTS` to include `./tex/copernicus` with a trailing separator before running the same four TeX and BibTeX commands. An existing full TeX Live installation provides the required system packages. The source uses the publisher's `npg,manuscript` options for a single-column review PDF with line numbering.
