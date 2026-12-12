BUILTIN_PEPTIDES <- data.frame(
  name = c(
    "Oxytocin", "Vasopressin", "Bradykinin", "Angiotensin_II", "Substance_P",
    "Glucagon", "Somatostatin_14", "Melittin", "Insulin_A_chain", "Insulin_B_chain"
  ),
  sequence = c(
    "CYIQNCPLG", "CYFQNCPRG", "RPPGFSPFR", "DRVYIHPF", "RPKPQQFFGLM",
    "HSQGTFTSDYSKYLDSRRAQDFVQWLMNT", "AGCKNFFWKTFTSC", "GIGAVLKVLTTGLPALISWIKRKRQQ",
    "GIVEQCCTSICSLYQLENYCN", "FVNQHLCGSHLVEALYLVCGERGFFYTPKT"
  ),
  note = c(
    "9 aa, 1 disulfide (Cys1-Cys6), posterior pituitary hormone",
    "9 aa, 1 disulfide (Cys1-Cys6), antidiuretic hormone",
    "9 aa, pro-inflammatory nonapeptide",
    "8 aa, vasoactive octapeptide",
    "11 aa, tachykinin neuropeptide",
    "29 aa, pancreatic hormone",
    "14 aa, 1 disulfide (Cys3-Cys14), hypothalamic hormone",
    "26 aa, bee venom peptide, C-terminally amidated",
    "21 aa, insulin A chain, acidic",
    "30 aa, insulin B chain"
  ),
  stringsAsFactors = FALSE
)

db_init <- function(path = PEPTIDE_DB_PATH) {
  if (!file.exists(path)) db_save(BUILTIN_PEPTIDES, path)
  db_load(path)
}

db_load <- function(path = PEPTIDE_DB_PATH) {
  if (!file.exists(path)) stop("Peptide database not found at ", path, ". Run db_init() first.")
  read.csv(path, stringsAsFactors = FALSE)
}

db_save <- function(db, path = PEPTIDE_DB_PATH) {
  dir.create(dirname(path), showWarnings = FALSE, recursive = TRUE)
  write.csv(db, path, row.names = FALSE)
  invisible(path)
}

db_add <- function(name, sequence, note = "", path = PEPTIDE_DB_PATH) {
  sequence <- validate_sequence(sequence)
  if (!file.exists(path)) db_init(path)
  db <- db_load(path)
  if (name %in% db$name) stop("peptide '", name, "' already exists in the database")
  db <- rbind(db, data.frame(name = name, sequence = sequence, note = note, stringsAsFactors = FALSE))
  db_save(db, path)
  invisible(db)
}

db_get <- function(name, path = PEPTIDE_DB_PATH) {
  db <- db_load(path)
  hit <- db[db$name == name, , drop = FALSE]
  if (nrow(hit) == 0) stop("peptide '", name, "' not found in the database")
  hit
}

db_list <- function(path = PEPTIDE_DB_PATH) db_load(path)

db_remove <- function(name, path = PEPTIDE_DB_PATH) {
  db <- db_load(path)
  if (!name %in% db$name) stop("peptide '", name, "' not found in the database")
  db_save(db[db$name != name, , drop = FALSE], path)
  invisible(db_list(path))
}
