AA_MASS <- c(
  A = 71.0788, R = 156.1875, N = 114.1038, D = 115.0886, C = 103.1388,
  E = 129.1155, Q = 128.1307, G = 57.0519, H = 137.1411, I = 113.1594,
  L = 113.1594, K = 128.1741, M = 131.1926, F = 147.1766, P = 97.1167,
  S = 87.0782, T = 101.1051, W = 186.2132, Y = 163.1760, V = 99.1326
)

AA_HYDROPATHY <- c(
  I = 4.5, V = 4.2, L = 3.8, F = 2.8, C = 2.5, M = 1.9, A = 1.8,
  G = -0.4, T = -0.7, S = -0.8, W = -0.9, Y = -1.3, P = -1.6,
  H = -3.2, E = -3.5, Q = -3.5, D = -3.5, N = -3.5, K = -3.9, R = -4.5
)

PKA <- list(
  N_term = 8.6,
  C_term = 3.6,
  side = c(D = 3.9, E = 4.1, H = 6.5, C = 8.5, Y = 10.0, K = 10.0, R = 12.0)
)

H2O_MASS <- 18.0153
DISULFIDE_H2_LOSS <- 2.0157

validate_sequence <- function(sequence) {
  if (!is.character(sequence) || length(sequence) != 1) stop("sequence must be a single character string")
  sequence <- toupper(trimws(sequence))
  if (nchar(sequence) == 0) stop("sequence is empty")
  chars <- strsplit(sequence, "")[[1]]
  bad <- setdiff(chars, names(AA_MASS))
  if (length(bad) > 0) stop("invalid amino acid(s): ", paste(bad, collapse = ", "))
  sequence
}

.seq_chars <- function(sequence) strsplit(validate_sequence(sequence), "")[[1]]

aa_composition <- function(sequence) {
  chars <- .seq_chars(sequence)
  counts <- table(factor(chars, levels = names(AA_MASS)))
  data.frame(
    amino_acid = names(AA_MASS),
    count = as.integer(counts),
    percent = round(100 * as.integer(counts) / length(chars), 2),
    stringsAsFactors = FALSE
  )
}

peptide_mw <- function(sequence) {
  sum(AA_MASS[.seq_chars(sequence)]) + H2O_MASS
}

peptide_gravy <- function(sequence) {
  mean(AA_HYDROPATHY[.seq_chars(sequence)])
}

net_charge <- function(sequence, pH = 7) {
  chars <- .seq_chars(sequence)
  side <- PKA$side
  pos_side <- sum(sapply(chars, function(a) if (a %in% names(side) && a %in% c("H", "K", "R")) 1 / (1 + 10^(pH - side[[a]])) else 0))
  neg_side <- sum(sapply(chars, function(a) if (a %in% names(side) && a %in% c("D", "E", "C", "Y")) 1 / (1 + 10^(side[[a]] - pH)) else 0))
  pos <- 1 / (1 + 10^(pH - PKA$N_term)) + pos_side
  neg <- 1 / (1 + 10^(PKA$C_term - pH)) + neg_side
  pos - neg
}

peptide_pi <- function(sequence) {
  lo <- 0
  hi <- 14
  for (i in 1:100) {
    mid <- (lo + hi) / 2
    if (net_charge(sequence, mid) > 0) lo <- mid else hi <- mid
  }
  (lo + hi) / 2
}

extinction_coefficient <- function(sequence) {
  chars <- .seq_chars(sequence)
  5500 * sum(chars == "W") + 1490 * sum(chars == "Y") + 125 * sum(chars == "C")
}

aliphatic_index <- function(sequence) {
  chars <- .seq_chars(sequence)
  n <- length(chars)
  100 * (sum(chars == "A") + 2.9 * sum(chars == "V") + 3.9 * (sum(chars == "I") + sum(chars == "L"))) / n
}

peptide_properties <- function(sequence) {
  sequence <- validate_sequence(sequence)
  data.frame(
    sequence = sequence,
    length = nchar(sequence),
    mw = round(peptide_mw(sequence), 2),
    gravy = round(peptide_gravy(sequence), 3),
    pI = round(peptide_pi(sequence), 2),
    charge_pH7 = round(net_charge(sequence, 7), 2),
    extinction_coeff = extinction_coefficient(sequence),
    aliphatic_index = round(aliphatic_index(sequence), 1),
    stringsAsFactors = FALSE
  )
}
