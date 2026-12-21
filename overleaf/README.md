# Overleaf project: manuscript + supporting information

Import this GitHub repository into Overleaf (New Project → Import from GitHub).
Everything in the repo appears in the Overleaf file tree; only this folder is LaTeX.

| File | What it is |
|---|---|
| `main.tex` | The manuscript: Introduction, Results and Discussion, Methods. **Set as Main document in Overleaf.** |
| `references.bib` | Bibliography for the manuscript (`\cite{}` keys = first author + year, e.g. `larsen2021`) |
| `achemso.cls`, `achemso-esthag.cfg`, `natmove.sty`, `achemso.bst` | ACS LaTeX style package (achemso v3.14, from CTAN), configured for Environ. Sci. Technol.; needed to compile `main.tex` and to include in the ACS submission zip |
| `figures/media/` | Main-text figures `figure1_v2.png` (Fig. 1), `Figure_2a.png` (Fig. 2), `figure4_v1.png` (Fig. 3), `figure3_v2.png` (Fig. 4), and the TOC graphic `toc_graphic.png`/`.tif` (written by `notebook/manuscript/toc_graphic.qmd`; upload the TIF to ACS). Written by `notebook/manuscript/analysis_plan.qmd`; do not edit by hand |
| `supplementary/supporting_information.tex` | The Supporting Information, a standalone document. To compile it in Overleaf: Menu → *Main document* → choose this file |
| `supplementary/si_references.bib` | Bibliography of the Supporting Information (27 entries, cited with `\cite{}`) |
| `supplementary/achemso.sty`, `natmove.sty`, `achemso.bst` | ACS reference style for the Supporting Information (achemso package v3.14), the same style as `main.tex`; kept next to the SI because it compiles from this folder |
| `supplementary/figures/media/` | SI figures, written by `analysis_plan.qmd`, `appendix_s1_figures.qmd` and `connectivity.qmd`, except `figS1_dag_hypotheses.png` and `figS8_dag_connectivity_alt.png`, which are drawn by hand |

The top-level `README.md` lists which notebook draws each figure.
