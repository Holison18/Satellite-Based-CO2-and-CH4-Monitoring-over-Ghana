# CLAUDE.md

## Visualization Guidelines
- Styling: Minimalist, publication-grade aesthetics (Tufte / Financial Times style).
- Fonts: Use sans-serif ('Inter', 'Helvetica Neue', or system-ui).
- Spines: Despine top and right borders. Light gray (#E2E8F0) for zero lines/grid.
- Palettes: Use muted, accessible categorical palettes (e.g., ColorBrewer, Viridis, or Nord).
- Annotations: Label key peaks/outliers directly on data points instead of crowded legends.
- Legends: Where a figure needs a legend (several overlapping series, e.g. fig1, fig7, fig8), use a framed legend (white box, thin #CCCCCC border) in the top-right or bottom-left corner, placed so it never covers plotted lines or markers (`figstyle.place_legend`).
- Output: Save figures in both vector (`.svg`) and high-res raster (`.png`, 300 DPI) formats inside `./figures/`.
- Titles: No figure-level (main) title or `suptitle`; figures are captioned in the paper. Panel headings such as "(a) TROPOMI CH₄" are fine.
- Implementation: these rules live in `figstyle.py` (`apply_style`, `save_figure`, `place_legend`, `label_ends`, `zero_line`); use it for new plots rather than setting rcParams per script.
