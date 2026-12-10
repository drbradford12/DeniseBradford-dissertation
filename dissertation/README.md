# Dissertation draft (UNL format)

Quarto book that builds the dissertation draft with the UNL `nuthesis` class.
This is the full dissertation. It replaces the comprehensive examination
revision (`comp_exam_v2`) and the proposal revision memo.

## Build

Requirements:

- Quarto
- R with `knitr` and `rmarkdown`
- a TeX distribution with XeLaTeX (`quarto install tinytex` provides one)

From this folder, the one that holds `_quarto.yml`:

```sh
quarto render --to pdf
```

The PDF lands in `_book/`. The same build from R:

```r
quarto::quarto_render(output_format = "pdf")
```

The code chunks in the chapters are `eval: false`, so the build needs no data
packages. 
The figures are read from `figures/` as images.

Before the first build after the November 20 changes:

1. Add `04-implementation.qmd` to the chapter list in `_quarto.yml`, after
   `03-method.qmd`.
2. Append the seven entries in `new_references.bib` to `references.bib`.
   Without them the new citations render as unresolved keys.

## Files

- `index.qmd` - "About This Draft": what the document is, the chapter status
  table, and the state of the code and figures
- `01-introduction.qmd` - Chapter 1: the problem, the repair, and the plan of
  the dissertation (`@tbl-plan`)
- `02-literature-review.qmd` - Chapter 2: prior work, the research gap, the
  research questions, and the contributions
- `03-method.qmd` - Chapter 3: where the method applies, the algorithm, three
  propositions, the unified framework, boundary behavior, and the visual cue
- `04-implementation.qmd` - Chapter 4: the implementation (formerly Section
  3.12), the Palmer penguins and flea beetle applications (formerly Sections
  3.10 and 3.11), and the plan for CRAN; the sections on further applications
  and on computational benchmarking are placeholders
- Chapter 5, the setup of the human-subjects study with its test images, is
  planned and has no file yet
- `references.qmd` - the reference list
- `A-repository-guide.qmd`, `B-source-code.qmd` - appendices
- `references.bib` - the two .bib files merged (Literature Review version wins
  on shared keys), plus the seven entries from `new_references.bib`
- `partials/` - UNL title page, abstract, and front matter; `_quarto.yml` holds
  title-page fields

## State of the method, code, and figures

Two decisions of November 20, 2026 are written into Chapter 3:

- the separation parameter `sigma` lies strictly between 0 and 1;
- tied observations are placed at one spacing per axis, so the height of a band
  grows with its count, up to a ceiling set by the axis resolution.

`code/pcp_spread_ties.R` does not yet implement either. It is the November 19
version, in which every band on an axis has the same height. Until it is
updated:

- the code excerpt in Chapter 3 shows the loop as specified, not as shipped;
- every data figure in Chapters 3 and 4 shows the earlier construction. 
Each one is preceded by a `REGENERATE` comment in the source;
- the test suite checks the earlier spacing rule.

## Figures (run from this folder)

- `Rscript scripts/make_ch2_figures.R figures` - beeswarm and mtcars figures
  for Chapter 2
- `Rscript scripts/make_method_figures.R code/pcp_spread_ties.R figures` -
  iris, penguins, and flea beetle figures for Chapters 3 and 4. Rerun after
  `pcp_spread_ties.R` is updated.
- `figures/fig_worked_example.png` is a hand-drawn diagram
  (`spacing_polyline.png`), copied as is. It shows three bands of equal height
  and must be redrawn: with `sigma = 0.9` and a resolution of 0.25, the bands
  of 5, 3, and 2 observations now have heights 0.225, 0.113, and 0.056.

## Superseded material

`comprehensive_exam/` and `comprehensive_exam/revisions/` hold the proposal and
its revision logs. They are kept for the record. The dissertation no longer
follows them.
