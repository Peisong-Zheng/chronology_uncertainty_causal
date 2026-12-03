# Research design presentation

Prepared for the supervisory discussion on **4 December 2026**. The presentation introduces the study for readers who have not seen the project. It covers experimental design and project scope, without numerical causal-performance results. All material is in English, following the project convention.

## Open and present

- [Interactive presentation](Study_Design.html): open locally in Chrome or Edge. No internet connection or external library is needed. Use arrow keys or Space to move through the 25 slides.
- [Presentation PDF](Study_Design.pdf): fixed-layout copy for projection or sharing. Slides 1–21 form the main route, and slides 22–25 are backup details.
- [Full research map](Research_Map.svg): scalable one-page mind map. In the HTML viewer, click **Full map**, zoom or drag, then click any branch to open its explanation.
- [Map PDF](Research_Map.pdf): one-page vector copy for reading or printing.
- [Speaker notes](Speaker_Notes.md): slide explanations and links to the local scientific sources. The HTML viewer also exposes these under **Speaker notes**.

For a short introduction, use slides 1–5, 7–13, 15–16 and 21. For a longer design discussion, follow the main sequence and open the backup slides as needed. The full map is the reference for locating any branch. Press M for the map, N for notes, Esc to return, and Home to restart.

## Scientific scope

The current main study compares shape, overlap and record assignment at matched total chronology-error RMS. Its main pilot contains 999 completed inputs. The magnitude branch has 3969 prepared inputs including 999 imported main cases; 2970 additional fits remain pending as checked for this presentation. Existing sensitivity and three-variable branches retain historical settings and await any future redesign. TBK is archived. Completion labels describe execution status only.

The map distinguishes current questions from historical controls and later directions. The old 16-pair error study used unequal overall error magnitudes. Its levels are not equivalent to the new 10/20/40/80-year total-RMS targets. The production methods remain unchanged; the GPDC GPU notebook is a backend diagnostic rather than a deployed replacement.

## Editable sources

[Build source](source/build_presentation.mjs) contains the slide text, native SVG diagrams, map structure and offline controls. [Outline](source/outline.json) lists each slide and its sources. Rebuild from the workspace with the installed Node.js executable:

```powershell
& 'C:/Program Files/nodejs/node.exe' Presentations/source/build_presentation.mjs
```

The script reads saved design and status files only. It does not generate chronology curves, fit causal estimators or modify research data. PDF exports are browser print outputs from the HTML/SVG documents. The HTML contains inline vector graphics and text; it is not a PowerPoint file.
