.test_args <- commandArgs(trailingOnly = FALSE)
.test_file <- grep("^--file=", .test_args, value = TRUE)
if (length(.test_file) == 1) {
  setwd(dirname(dirname(normalizePath(sub("^--file=", "", .test_file), mustWork = FALSE))))
}
if (!file.exists("env.R")) stop("Run from the project root or via: Rscript tests/verify.R")
source("env.R")
for (.f in c("R/physchem.R", "R/alignment.R", "R/peptide_db.R", "R/visualize.R")) {
  source(file.path(PEPTIDE_APP_DIR, .f))
}
rm(.test_args, .test_file, .f)

.checks <- 0
.check <- function(label, expr) {
  .checks <<- .checks + 1
  ok <- isTRUE(expr)
  cat(sprintf("[%s] %s\n", if (ok) "PASS" else "FAIL", label))
  if (!ok) stop("verification failed: ", label, call. = FALSE)
}

.check("MW bradykinin ~ 1060.23 Da (lit.)", abs(peptide_mw("RPPGFSPFR") - 1060.23) < 0.05)
.check("MW angiotensin II ~ 1046.18 Da (lit.)", abs(peptide_mw("DRVYIHPF") - 1046.18) < 0.05)
.check("MW glucagon ~ 3482.8 Da (lit.)", abs(peptide_mw("HSQGTFTSDYSKYLDSRRAQDFVQWLMNT") - 3482.8) < 0.1)
.check("MW somatostatin-14 with 1 disulfide ~ 1637.88 Da (lit.)",
       abs(peptide_mw("AGCKNFFWKTFTSC") - DISULFIDE_H2_LOSS - 1637.88) < 0.05)
.check("MW oxytocin (reduced) ~ 1010.19 Da", abs(peptide_mw("CYIQNCPLG") - 1010.19) < 0.05)
.check("composition of AAR has 2 alanines", aa_composition("AAR")$count[aa_composition("AAR")$amino_acid == "A"] == 2)
.check("GRAVY melittin > 0 (hydrophobic)", peptide_gravy("GIGAVLKVLTTGLPALISWIKRKRQQ") > 0)
.check("GRAVY bradykinin < 0 (hydrophilic)", peptide_gravy("RPPGFSPFR") < 0)
.check("net charge bradykinin at pH 7 strongly positive", net_charge("RPPGFSPFR", 7) > 1.5)
.check("net charge insulin A chain at pH 7 negative", net_charge("GIVEQCCTSICSLYQLENYCN", 7) < -1)
.check("pI bradykinin > 11 (basic)", peptide_pi("RPPGFSPFR") > 11)
.check("pI insulin A chain < 6 (acidic)", peptide_pi("GIVEQCCTSICSLYQLENYCN") < 6)
.check("pI glucagon between 6.5 and 8.5", peptide_pi("HSQGTFTSDYSKYLDSRRAQDFVQWLMNT") > 6.5 && peptide_pi("HSQGTFTSDYSKYLDSRRAQDFVQWLMNT") < 8.5)
.check("extinction coefficient of W-only peptide", extinction_coefficient("WW") == 11000)
.check("aliphatic index of AAAA == 100", abs(aliphatic_index("AAAA") - 100) < 1e-9)
.check("NW self-alignment identity 100%", nw_align("DRVYIHPF", "DRVYIHPF")$identity_pct == 100)
.check("identity is intermediate when mismatches align, ACD vs ACG ~ 66.67%",
       abs(nw_align("ACD", "ACG")$identity_pct - 200 / 3) < 1e-9)
.check("identity 75% for AAAA vs AAGA", abs(nw_align("AAAA", "AAGA")$identity_pct - 75) < 1e-9)
.check("SW local alignment identity 100% for EFG motif", sw_align("ACDEFG", "XXEFGYY")$identity_pct == 100)
.check("NW score of identical tripeptide == 3 * match", nw_align("ACD", "ACD")$score == 6)
.check("NW aligns angiotensin II vs III with gaps", {
  aln <- nw_align("DRVYIHPF", "RVYIHPFHL")
  aln$identity_pct > 80 && nchar(aln$aligned_a) == nchar(aln$aligned_b)
})
.check("SW finds local motif EFG in XXEFGYY", sw_align("ACDEFG", "XXEFGYY")$aligned_a == "EFG")
.check("BLOSUM62 symmetric", all(BLOSUM62 == t(BLOSUM62)))
.check("BLOSUM62 diagonal A-A=4, C-C=9, W-W=11", BLOSUM62["A", "A"] == 4 && BLOSUM62["C", "C"] == 9 && BLOSUM62["W", "W"] == 11)
.check("BLOSUM62 known pairs A-R=-1, W-Y=2, D-E=2", BLOSUM62["A", "R"] == -1 && BLOSUM62["W", "Y"] == 2 && BLOSUM62["D", "E"] == 2)
.check("NW blosum62 score of ACD vs ACD == 19 (4+9+6)", nw_align("ACD", "ACD", scoring = "blosum62")$score == 19)
.check("SW blosum62 finds EFG with score 17 (5+6+6)", {
  aln <- sw_align("ACDEFG", "XXEFGYY", scoring = "blosum62")
  aln$aligned_a == "EFG" && aln$score == 17
})
.check("default gap for blosum62 is -8", nw_align("AA", "A", scoring = "blosum62")$score == 4 - 8)
.check("invalid sequence rejected", inherits(tryCatch(validate_sequence("ABZ"), error = function(e) e), "error"))

.tmp_db <- file.path(tempdir(), "peptides_test.csv")
if (file.exists(.tmp_db)) file.remove(.tmp_db)
.check("db_init creates CSV from prefill", {
  db <- db_init(.tmp_db)
  file.exists(.tmp_db) && nrow(db) == 10 && all(c("Oxytocin", "Melittin") %in% db$name)
})
.check("db_add + db_get round trip", {
  db_add("Test_peptide", "ACDEFG", "test", path = .tmp_db)
  nrow(db_get("Test_peptide", path = .tmp_db)) == 1
})
.check("db_add rejects duplicate name", inherits(tryCatch(db_add("Test_peptide", "AAAA", path = .tmp_db), error = function(e) e), "error"))
.check("db_add rejects invalid sequence", inherits(tryCatch(db_add("Bad", "AXZ", path = .tmp_db), error = function(e) e), "error"))
.check("db_remove deletes entry", {
  db_remove("Test_peptide", path = .tmp_db)
  inherits(tryCatch(db_get("Test_peptide", path = .tmp_db), error = function(e) e), "error")
})
file.remove(.tmp_db)

.check("shipped CSV parses to 3 columns x 10 rows", {
  raw <- db_load()
  ncol(raw) == 3 && nrow(raw) == 10 && all(c("name", "sequence", "note") %in% names(raw))
})
.check("db_property_table covers all prefilled peptides", {
  db_init()
  nrow(db_property_table()) == nrow(db_list())
})

cat(sprintf("\nAll %d checks passed.\n", .checks))
