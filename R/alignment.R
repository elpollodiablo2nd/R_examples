nw_align <- function(a, b, match = 2, mismatch = -1, gap = -2) {
  ai <- .seq_chars(a)
  bi <- .seq_chars(b)
  m <- length(ai)
  n <- length(bi)
  d <- matrix(0, nrow = m + 1, ncol = n + 1)
  for (j in 0:n) d[1, j + 1] <- gap * j
  for (i in 0:m) d[i + 1, 1] <- gap * i
  for (i in 1:m) {
    for (j in 1:n) {
      diag <- d[i, j] + if (ai[i] == bi[j]) match else mismatch
      d[i + 1, j + 1] <- max(diag, d[i, j + 1] + gap, d[i + 1, j] + gap)
    }
  }
  i <- m
  j <- n
  aa <- character(0)
  bb <- character(0)
  while (i > 0 || j > 0) {
    if (i > 0 && j > 0 && d[i + 1, j + 1] == d[i, j] + if (ai[i] == bi[j]) match else mismatch) {
      aa <- c(ai[i], aa); bb <- c(bi[j], bb); i <- i - 1; j <- j - 1
    } else if (i > 0 && d[i + 1, j + 1] == d[i, j + 1] + gap) {
      aa <- c(ai[i], aa); bb <- c("-", bb); i <- i - 1
    } else {
      aa <- c("-", aa); bb <- c(bi[j], bb); j <- j - 1
    }
  }
  aligned_a <- paste(aa, collapse = "")
  aligned_b <- paste(bb, collapse = "")
  cols <- aligned_a != "-" & aligned_b != "-"
  identity_pct <- if (any(cols)) 100 * mean(aligned_a[cols] == aligned_b[cols]) else 0
  list(score = d[m + 1, n + 1], aligned_a = aligned_a, aligned_b = aligned_b, identity_pct = identity_pct)
}

sw_align <- function(a, b, match = 2, mismatch = -1, gap = -2) {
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
        d[i, j] + if (ai[i] == bi[j]) match else mismatch,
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
    if (d[i + 1, j + 1] == d[i, j] + if (ai[i] == bi[j]) match else mismatch) {
      aa <- c(ai[i], aa); bb <- c(bi[j], bb); i <- i - 1; j <- j - 1
    } else if (d[i + 1, j + 1] == d[i, j + 1] + gap) {
      aa <- c(ai[i], aa); bb <- c("-", bb); i <- i - 1
    } else {
      aa <- c("-", aa); bb <- c(bi[j], bb); j <- j - 1
    }
  }
  aligned_a <- paste(aa, collapse = "")
  aligned_b <- paste(bb, collapse = "")
  cols <- aligned_a != "-" & aligned_b != "-"
  identity_pct <- if (any(cols)) 100 * mean(aligned_a[cols] == aligned_b[cols]) else 0
  list(score = best, aligned_a = aligned_a, aligned_b = aligned_b, identity_pct = identity_pct)
}

alignment_identity <- function(a, b, method = c("global", "local"), ...) {
  method <- match.arg(method)
  aln <- if (method == "global") nw_align(a, b, ...) else sw_align(a, b, ...)
  aln$identity_pct
}
