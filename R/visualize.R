hydropathy_profile <- function(sequence, window = 9) {
  chars <- .seq_chars(sequence)
  if (window %% 2 == 0) window <- window + 1
  window <- min(window, length(chars) + (length(chars) %% 2 == 0))
  h <- AA_HYDROPATHY[chars]
  n <- length(h)
  half <- window %/% 2
  data.frame(
    position = seq_len(n),
    hydropathy = vapply(seq_len(n), function(i) mean(h[max(1, i - half):min(n, i + half)]), numeric(1))
  )
}

charge_curve <- function(sequence, pH_range = c(0, 14), step = 0.1) {
  validate_sequence(sequence)
  pH <- seq(pH_range[1], pH_range[2], by = step)
  data.frame(pH = pH, net_charge = vapply(pH, function(x) net_charge(sequence, x), numeric(1)))
}

db_property_table <- function(path = PEPTIDE_DB_PATH) {
  db <- db_list(path)
  do.call(rbind, lapply(db$sequence, function(s) {
    p <- peptide_properties(s)
    p$name <- db$name[match(s, db$sequence)]
    p[, c("name", setdiff(names(p), "name"))]
  }))
}

plot_composition <- function(sequence) {
  comp <- aa_composition(sequence)
  if (requireNamespace("ggplot2", quietly = TRUE)) {
    ggplot2::ggplot(comp, ggplot2::aes(x = .data$amino_acid, y = .data$percent)) +
      ggplot2::geom_col(fill = "steelblue") +
      ggplot2::labs(title = paste("Amino acid composition:", sequence), x = "Amino acid", y = "Percent") +
      ggplot2::theme_minimal()
  } else {
    barplot(comp$percent, names.arg = comp$amino_acid, main = paste("Amino acid composition:", sequence), ylab = "Percent", col = "steelblue")
    invisible(NULL)
  }
}

plot_hydropathy <- function(sequence, window = 9) {
  prof <- hydropathy_profile(sequence, window)
  if (requireNamespace("ggplot2", quietly = TRUE)) {
    ggplot2::ggplot(prof, ggplot2::aes(x = .data$position, y = .data$hydropathy)) +
      ggplot2::geom_line(color = "darkgreen") +
      ggplot2::geom_hline(yintercept = 0, linetype = "dashed") +
      ggplot2::labs(title = paste("Kyte-Doolittle hydropathy:", sequence), x = "Position", y = "Hydropathy") +
      ggplot2::theme_minimal()
  } else {
    plot(prof$position, prof$hydropathy, type = "l", col = "darkgreen", main = paste("Kyte-Doolittle hydropathy:", sequence), xlab = "Position", ylab = "Hydropathy")
    abline(h = 0, lty = 2)
    invisible(NULL)
  }
}

plot_charge_curve <- function(sequence) {
  cc <- charge_curve(sequence)
  if (requireNamespace("ggplot2", quietly = TRUE)) {
    ggplot2::ggplot(cc, ggplot2::aes(x = .data$pH, y = .data$net_charge)) +
      ggplot2::geom_line(color = "purple") +
      ggplot2::geom_hline(yintercept = 0, linetype = "dashed") +
      ggplot2::geom_vline(xintercept = peptide_pi(sequence), linetype = "dotted", color = "red") +
      ggplot2::labs(title = paste("Net charge vs pH:", sequence), x = "pH", y = "Net charge") +
      ggplot2::theme_minimal()
  } else {
    plot(cc$pH, cc$net_charge, type = "l", col = "purple", main = paste("Net charge vs pH:", sequence), xlab = "pH", ylab = "Net charge")
    abline(h = 0, lty = 2)
    abline(v = peptide_pi(sequence), lty = 3, col = "red")
    invisible(NULL)
  }
}

plot_db_scatter <- function(path = PEPTIDE_DB_PATH) {
  props <- db_property_table(path)
  if (requireNamespace("ggplot2", quietly = TRUE)) {
    ggplot2::ggplot(props, ggplot2::aes(x = .data$pI, y = .data$mw, label = .data$name)) +
      ggplot2::geom_point(size = 3, color = "steelblue") +
      ggplot2::geom_text(vjust = -1, size = 3) +
      ggplot2::labs(title = "Peptide database: pI vs molecular weight", x = "Isoelectric point (pI)", y = "Molecular weight (Da)") +
      ggplot2::theme_minimal()
  } else {
    plot(props$pI, props$mw, pch = 19, col = "steelblue", main = "Peptide database: pI vs molecular weight", xlab = "Isoelectric point (pI)", ylab = "Molecular weight (Da)")
    text(props$pI, props$mw, labels = props$name, pos = 3)
    invisible(NULL)
  }
}
