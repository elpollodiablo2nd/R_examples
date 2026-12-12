options(stringsAsFactors = FALSE)
options(digits = 6)

.peptide_candidates <- unique(c(
  getwd(),
  file.path(getwd(), "peptide-analysis"),
  dirname(getwd())
))
PEPTIDE_APP_DIR <- .peptide_candidates[file.exists(file.path(.peptide_candidates, "env.R"))][1]
if (is.na(PEPTIDE_APP_DIR)) {
  stop("Could not locate the project root. Set the working directory to the repo root (setwd) and source env.R again.")
}
PEPTIDE_APP_DIR <- normalizePath(PEPTIDE_APP_DIR, winslash = "/", mustWork = TRUE)
PEPTIDE_DB_PATH <- file.path(PEPTIDE_APP_DIR, "data", "peptides.csv")
PEPTIDE_VALID_AA <- strsplit("ACDEFGHIKLMNPQRSTVWY", "")[[1]]

rm(.peptide_candidates)
