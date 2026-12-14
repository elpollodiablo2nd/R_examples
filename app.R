.app_args <- commandArgs(trailingOnly = FALSE)
.app_file <- grep("^--file=", .app_args, value = TRUE)
if (length(.app_file) == 1) {
  setwd(dirname(normalizePath(sub("^--file=", "", .app_file), mustWork = FALSE)))
}
if (!file.exists("env.R")) {
  stop("Run from the project root, e.g. setwd(\"<repo root>\") then source(\"app.R\"), or run: Rscript app.R")
}
source("env.R")
for (.f in c("R/physchem.R", "R/alignment.R", "R/peptide_db.R", "R/visualize.R")) {
  source(file.path(PEPTIDE_APP_DIR, .f))
}
rm(.app_args, .app_file, .f)

run_demo <- function() {
  db <- db_init()
  cat("=== Peptide database (prefilled) ===\n")
  print(db_list())
  cat("\n=== Physicochemical properties ===\n")
  print(db_property_table())
  cat("\n=== Alignment demo: Angiotensin II vs III ===\n")
  aln <- nw_align("DRVYIHPF", "RVYIHPFHL")
  cat(aln$aligned_a, "\n", aln$aligned_b, "\n")
  cat("score:", aln$score, " identity:", round(aln$identity_pct, 1), "%\n")
}

run_app <- function() {
  db_init()
  repeat {
    cat("\n--- Peptide analysis ---\n")
    cat("1) List peptides in database\n")
    cat("2) Add a new peptide\n")
    cat("3) Physicochemical properties of a peptide\n")
    cat("4) Align two peptides (global / local)\n")
    cat("5) Plot amino acid composition\n")
    cat("6) Plot hydropathy profile\n")
    cat("7) Plot net charge vs pH\n")
    cat("8) Plot database scatter (pI vs MW)\n")
    cat("0) Quit\n")
    choice <- trimws(readline("Select: "))
    if (choice == "0") break
    if (choice == "1") {
      print(db_list())
    } else if (choice == "2") {
      name <- trimws(readline("Name: "))
      seq <- trimws(readline("Sequence (one-letter code): "))
      note <- trimws(readline("Note (optional): "))
      tryCatch({ db_add(name, seq, note); cat("Added", name, "\n") },
               error = function(e) cat("Error:", conditionMessage(e), "\n"))
    } else if (choice == "3") {
      name <- trimws(readline("Peptide name (or raw sequence): "))
      seq <- tryCatch(db_get(name)$sequence, error = function(e) name)
      print(peptide_properties(seq))
    } else if (choice == "4") {
      a <- trimws(readline("First peptide (name or sequence): "))
      b <- trimws(readline("Second peptide (name or sequence): "))
      method <- trimws(readline("Method [global/local]: "))
      scoring <- tolower(trimws(readline("Scoring [simple/blosum62]: ")))
      if (!scoring %in% c("simple", "blosum62")) scoring <- "simple"
      gap_in <- trimws(readline("Gap penalty (blank for default): "))
      gap <- if (gap_in == "") NULL else as.numeric(gap_in)
      seq_a <- tryCatch(db_get(a)$sequence, error = function(e) a)
      seq_b <- tryCatch(db_get(b)$sequence, error = function(e) b)
      aln <- if (tolower(method) == "local") {
        sw_align(seq_a, seq_b, scoring = scoring, gap = gap)
      } else {
        nw_align(seq_a, seq_b, scoring = scoring, gap = gap)
      }
      cat(aln$aligned_a, "\n", aln$aligned_b, "\n")
      cat("score:", aln$score, " identity:", round(aln$identity_pct, 1), "%\n")
    } else if (choice == "5") {
      name <- trimws(readline("Peptide name (or sequence): "))
      seq <- tryCatch(db_get(name)$sequence, error = function(e) name)
      print(plot_composition(seq))
    } else if (choice == "6") {
      name <- trimws(readline("Peptide name (or sequence): "))
      seq <- tryCatch(db_get(name)$sequence, error = function(e) name)
      print(plot_hydropathy(seq))
    } else if (choice == "7") {
      name <- trimws(readline("Peptide name (or sequence): "))
      seq <- tryCatch(db_get(name)$sequence, error = function(e) name)
      print(plot_charge_curve(seq))
    } else if (choice == "8") {
      print(plot_db_scatter())
    } else {
      cat("Unknown choice.\n")
    }
  }
}

if (interactive()) run_app() else run_demo()
