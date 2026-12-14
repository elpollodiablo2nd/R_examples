# Peptide Analysis Toolkit (R)

A small suite of R apps for peptide analysis: physicochemical properties, sequence
alignment, visualization, and a CSV-backed peptide database prefilled with 10
well-characterized peptides.

## Layout

- `env.R` — environment definitions (paths, options). Sourced by every other script.
- `R/physchem.R` — molecular weight, GRAVY, net charge, pI, extinction coefficient, aliphatic index, composition.
- `R/alignment.R` — Needleman-Wunsch (global) and Smith-Waterman (local) alignment with % identity; scoring `simple` (+2/-1, default) or the full `BLOSUM62` matrix (default gap -8).
- `R/peptide_db.R` — peptide database: `db_init`, `db_list`, `db_add`, `db_get`, `db_remove`, persisted to `data/peptides.csv`.
- `R/visualize.R` — composition barplot, Kyte-Doolittle hydropathy, charge-vs-pH curve, database pI-vs-MW scatter (ggplot2 if installed, base graphics otherwise).
- `app.R` — interactive console menu app; run `Rscript app.R` for a non-interactive demo.
- `shiny_app.R` — Shiny web app (needs `install.packages("shiny")`): browse/add peptides, property tables, plots, and alignment with selectable scoring.
- `tools/r_syntax_check.py` — static R parser that syntax-checks all `.R` files and resolves called symbols.
- `data/peptides.csv` — prefilled database (oxytocin, vasopressin, bradykinin, angiotensin II, substance P, glucagon, somatostatin-14, melittin, insulin A/B chains).
- `tests/verify.R` — verification suite checking calculations against literature values.

## Usage in RStudio

1. Open the repo folder as the working directory (`Session > Set Working Directory > To Project Directory`, or `setwd()` to the repo root).
2. Console app: `source("app.R")` — interactively, or `Rscript app.R` for a demo.
3. Shiny app: `shiny::runApp("shiny_app.R")` (or open `shiny_app.R` in RStudio and click **Run App**).
4. Verify the calculations: `Rscript tests/verify.R` (or `source("tests/verify.R")`).

Example programmatic use:

```r
source("env.R")
source("R/physchem.R"); source("R/alignment.R"); source("R/peptide_db.R")

peptide_properties("RPPGFSPFR")          # bradykinin properties
nw_align("DRVYIHPF", "RVYIHPFHL")        # angiotensin II vs III (simple scoring)
nw_align("DRVYIHPF", "RVYIHPFHL", scoring = "blosum62")  # BLOSUM62, gap -8
db_add("My_peptide", "ACDEFGHIK")        # add to database
```

## Notes

- Molecular weights use average residue masses + H2O (ProtParam convention). Peptides with disulfide bonds (oxytocin, vasopressin, somatostatin-14) are ~2.016 Da lighter per bond; C-terminally amidated peptides (melittin) are ~0.98 Da lighter.
- pI is computed by bisection on the net charge using EMBOSS-style pKa values; values depend on the pKa set.
