BLOSUM62_ORDER <- strsplit("ARNDCQEGHILKMFPSTWYVBZX*", "")[[1]]

BLOSUM62 <- matrix(c(
   4, -1, -2, -2,  0, -1, -1,  0, -2, -1, -1, -1, -1, -2, -1,  1,  0, -3, -2,  0, -2, -1,  0, -4,
  -1,  5,  0, -2, -3,  1,  0, -2,  0, -3, -2,  2, -1, -3, -2, -1, -1, -3, -2, -3, -1,  0, -1, -4,
  -2,  0,  6,  1, -3,  0,  0,  0,  1, -3, -3,  0, -2, -3, -2,  1,  0, -4, -2, -3,  3,  0, -1, -4,
  -2, -2,  1,  6, -3,  0,  2, -1, -1, -3, -4, -1, -3, -3, -1,  0, -1, -4, -3, -3,  4,  1, -1, -4,
   0, -3, -3, -3,  9, -3, -4, -3, -3, -1, -1, -3, -1, -2, -3, -1, -1, -2, -2, -1, -3, -3, -2, -4,
  -1,  1,  0,  0, -3,  5,  2, -2,  0, -3, -2,  1,  0, -3, -1,  0, -1, -2, -1, -2,  0,  3, -1, -4,
  -1,  0,  0,  2, -4,  2,  5, -2,  0, -3, -3,  1, -2, -3, -1,  0, -1, -3, -2, -2,  1,  4, -1, -4,
   0, -2,  0, -1, -3, -2, -2,  6, -2, -4, -4, -2, -3, -3, -2,  0, -2, -2, -3, -3, -1, -2, -1, -4,
  -2,  0,  1, -1, -3,  0,  0, -2,  8, -3, -3, -1, -2, -1, -2, -1, -2, -2,  2, -3,  0,  0, -1, -4,
  -1, -3, -3, -3, -1, -3, -3, -4, -3,  4,  2, -3,  1,  0, -3, -2, -1, -3, -1,  3, -3, -3, -2, -4,
  -1, -2, -3, -4, -1, -2, -3, -4, -3,  2,  4, -2,  2,  0, -3, -2, -1, -2, -1,  1, -4, -3, -2, -4,
  -1,  2,  0, -1, -3,  1,  1, -2, -1, -3, -2,  5, -1, -3, -1,  0, -1, -3, -2, -2,  0,  1, -1, -4,
  -1, -1, -2, -3, -1,  0, -2, -3, -2,  1,  2, -1,  5,  0, -2, -1, -1, -1, -1,  1, -3, -1, -1, -4,
  -2, -3, -3, -3, -2, -3, -3, -3, -1,  0,  0, -3,  0,  6, -4, -2, -2,  1,  3, -1, -3, -3, -1, -4,
  -1, -2, -2, -1, -3, -1, -1, -2, -2, -3, -3, -1, -2, -4,  7, -1, -1, -4, -3, -2, -2, -1, -2, -4,
   1, -1,  1,  0, -1,  0,  0,  0, -1, -2, -2,  0, -1, -2, -1,  4,  1, -3, -2, -2,  0,  0,  0, -4,
   0, -1,  0, -1, -1, -1, -1, -2, -2, -1, -1, -1, -1, -2, -1,  1,  5, -2, -2,  0, -1, -1,  0, -4,
  -3, -3, -4, -4, -2, -2, -3, -2, -2, -3, -2, -3, -1,  1, -4, -3, -2, 11,  2, -3, -4, -3, -2, -4,
  -2, -2, -2, -3, -2, -1, -2, -3,  2, -1, -1, -2, -1,  3, -3, -2, -2,  2,  7, -1, -3, -2, -1, -4,
   0, -3, -3, -3, -1, -2, -2, -3, -3,  3,  1, -2,  1, -1, -2, -2,  0, -3, -1,  4, -3, -2, -1, -4,
  -2, -1,  3,  4, -3,  0,  1, -1,  0, -3, -4,  0, -3, -3, -2,  0, -1, -4, -3, -3,  4,  1, -1, -4,
  -1,  0,  0,  1, -3,  3,  4, -2,  0, -3, -3,  1, -1, -3, -1,  0, -1, -3, -2, -2,  1,  4, -1, -4,
   0, -1, -1, -1, -2, -1, -1, -1, -1, -2, -2, -1, -1, -1, -2,  0,  0, -2, -1, -1, -1, -1, -1, -4,
  -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4,  1
), nrow = 24, byrow = TRUE, dimnames = list(BLOSUM62_ORDER, BLOSUM62_ORDER))

.scorer <- function(scoring, match, mismatch) {
  if (scoring == "blosum62") {
    function(x, y) BLOSUM62[x, y]
  } else {
    function(x, y) if (x == y) match else mismatch
  }
}

.resolve_gap <- function(scoring, gap) {
  if (missing(gap) || is.null(gap)) {
    if (scoring == "blosum62") -8 else -2
  } else {
    gap
  }
}

nw_align <- function(a, b, scoring = c("simple", "blosum62"), match = 2, mismatch = -1, gap) {
  scoring <- match.arg(scoring)
  gap <- .resolve_gap(scoring, gap)
  sc <- .scorer(scoring, match, mismatch)
  ai <- .seq_chars(a)
  bi <- .seq_chars(b)
  m <- length(ai)
  n <- length(bi)
  d <- matrix(0, nrow = m + 1, ncol = n + 1)
  for (j in 0:n) d[1, j + 1] <- gap * j
  for (i in 0:m) d[i + 1, 1] <- gap * i
  for (i in 1:m) {
    for (j in 1:n) {
      d[i + 1, j + 1] <- max(d[i, j] + sc(ai[i], bi[j]), d[i, j + 1] + gap, d[i + 1, j] + gap)
    }
  }
  i <- m
  j <- n
  aa <- character(0)
  bb <- character(0)
  while (i > 0 || j > 0) {
    if (i > 0 && j > 0 && d[i + 1, j + 1] == d[i, j] + sc(ai[i], bi[j])) {
      aa <- c(ai[i], aa); bb <- c(bi[j], bb); i <- i - 1; j <- j - 1
    } else if (i > 0 && d[i + 1, j + 1] == d[i, j + 1] + gap) {
      aa <- c(ai[i], aa); bb <- c("-", bb); i <- i - 1
    } else {
      aa <- c("-", aa); bb <- c(bi[j], bb); j <- j - 1
    }
  }
  aligned_a <- paste(aa, collapse = "")
  aligned_b <- paste(bb, collapse = "")
  aa_chr <- strsplit(aligned_a, "")[[1]]
  bb_chr <- strsplit(aligned_b, "")[[1]]
  cols <- aa_chr != "-" & bb_chr != "-"
  identity_pct <- if (any(cols)) 100 * mean(aa_chr[cols] == bb_chr[cols]) else 0
  list(score = d[m + 1, n + 1], aligned_a = aligned_a, aligned_b = aligned_b, identity_pct = identity_pct)
}

sw_align <- function(a, b, scoring = c("simple", "blosum62"), match = 2, mismatch = -1, gap) {
  scoring <- match.arg(scoring)
  gap <- .resolve_gap(scoring, gap)
  sc <- .scorer(scoring, match, mismatch)
  ai <- .seq_chars(a)
  bi <- .seq_chars(b)
  m <- length(ai)
  n <- length(bi)
  d <- matrix(0, nrow = m + 1, ncol = n + 1)
  best <- 0
  bi_max <- 0
  bj_max <- 0
  for (i in 1:m) {
    for (j in 1:n) {
      d[i + 1, j + 1] <- max(
        0,
        d[i, j] + sc(ai[i], bi[j]),
        d[i, j + 1] + gap,
        d[i + 1, j] + gap
      )
      if (d[i + 1, j + 1] > best) {
        best <- d[i + 1, j + 1]; bi_max <- i; bj_max <- j
      }
    }
  }
  i <- bi_max
  j <- bj_max
  aa <- character(0)
  bb <- character(0)
  while (i > 0 && j > 0 && d[i + 1, j + 1] > 0) {
    if (d[i + 1, j + 1] == d[i, j] + sc(ai[i], bi[j])) {
      aa <- c(ai[i], aa); bb <- c(bi[j], bb); i <- i - 1; j <- j - 1
    } else if (d[i + 1, j + 1] == d[i, j + 1] + gap) {
      aa <- c(ai[i], aa); bb <- c("-", bb); i <- i - 1
    } else {
      aa <- c("-", aa); bb <- c(bi[j], bb); j <- j - 1
    }
  }
  aligned_a <- paste(aa, collapse = "")
  aligned_b <- paste(bb, collapse = "")
  aa_chr <- strsplit(aligned_a, "")[[1]]
  bb_chr <- strsplit(aligned_b, "")[[1]]
  cols <- aa_chr != "-" & bb_chr != "-"
  identity_pct <- if (any(cols)) 100 * mean(aa_chr[cols] == bb_chr[cols]) else 0
  list(score = best, aligned_a = aligned_a, aligned_b = aligned_b, identity_pct = identity_pct)
}

alignment_identity <- function(a, b, method = c("global", "local"), ...) {
  method <- match.arg(method)
  aln <- if (method == "global") nw_align(a, b, ...) else sw_align(a, b, ...)
  aln$identity_pct
}
