# Shared plotting and analysis steps for the two lessons.

lesson_step <- function(title, question = "") {
  cat("\n", title, "\n", sep = "")
  if (nzchar(question)) cat(question, "\n")
  if (interactive() && isTRUE(getOption("snp.pause", TRUE))) {
    invisible(readline("Press Enter to continue. "))
  }
}

lesson_plots <- function(prefix) {
  if (!interactive()) {
    dir.create("plots", showWarnings = FALSE)
    png(file.path("plots", paste0(prefix, "-%02d.png")),
        width = 1200, height = 840, res = 135)
  }
}

snp_matrix <- function(genotypes, training, max_missing = 0.20) {
  # Learn the locus filter and imputation means from the training rows.
  reference <- genotypes[training, , drop = FALSE]
  means <- colMeans(reference, na.rm = TRUE)
  keep <- colMeans(is.na(reference)) <= max_missing & means > 0 & means < 2
  result <- genotypes[, keep, drop = FALSE]
  missing <- which(is.na(result), arr.ind = TRUE)
  result[missing] <- means[keep][missing[, 2]]
  result
}

group_colors <- function(group) {
  setNames(hcl.colors(nlevels(group), "Dark 3"), levels(group))
}

plot_spruce_locations <- function(metadata, group) {
  colors <- group_colors(group)
  aspect <- 1 / cos(mean(metadata$lat) * pi / 180)
  if (!requireNamespace("RCzechia", quietly = TRUE)) {
    plot(metadata$lon, metadata$lat, col = colors[group], pch = 19, asp = aspect,
         main = "Spruce sampling locations", xlab = "Longitude (°E)", ylab = "Latitude (°N)")
    legend("topright", levels(group), col = colors, pch = 19, bty = "n")
    return(invisible(NULL))
  }

  country <- sf::st_geometry(RCzechia::republika("low"))
  regions <- sf::st_geometry(RCzechia::kraje("low"))
  x_zoom <- range(metadata$lon) + c(-0.15, 0.15)
  y_zoom <- range(metadata$lat) + c(-0.16, 0.09)
  old_par <- par(no.readonly = TRUE)
  on.exit({
    layout(1L)
    par(old_par)
  })
  layout(matrix(1:2, nrow = 1), widths = c(1, 1.35))
  par(oma = c(0, 0, 2, 0), mar = c(3, 0.8, 2, 0.8))
  plot(country, col = "#e7eee1", border = "#5d7065", axes = FALSE, asp = aspect)
  plot(regions, add = TRUE, col = NA, border = "#b5c3b6", lwd = 0.8)
  text(15.6, 49.52, "Czechia", col = "#536860", cex = 1.05)
  points(14.42, 50.08, pch = 19, cex = 0.65, col = "#536860")
  text(14.42, 50.08, "Prague", pos = 1, col = "#536860", cex = 0.8)
  rect(x_zoom[1], y_zoom[1], x_zoom[2], y_zoom[2], border = "#254c67", lwd = 2)
  mtext("Sampling area", side = 1, line = 0.4, col = "#254c67")

  par(mar = c(4, 3.8, 2, 0.9))
  plot(NA, xlim = x_zoom, ylim = y_zoom, asp = aspect, xlab = "Longitude (°E)",
       ylab = "Latitude (°N)", xaxs = "i", yaxs = "i", las = 1)
  usr <- par("usr")
  rect(usr[1], usr[3], usr[2], usr[4], col = "#f3f5ef", border = NA)
  plot(country, add = TRUE, col = "#e7eee1", border = "#5d7065", lwd = 1.3)
  plot(regions, add = TRUE, col = NA, border = "#b5c3b6", lwd = 0.8)
  points(metadata$lon, metadata$lat, col = adjustcolor(colors[group], 0.68), pch = 19, cex = 0.65)
  altitude <- vapply(levels(group), function(label) {
    bounds <- range(metadata$ele[group == label], na.rm = TRUE)
    sprintf("%s · %.0f–%.0f m", gsub("_", " ", label), bounds[1], bounds[2])
  }, character(1))
  legend("bottomright", altitude, title = "Sample elevation",
         col = colors, pch = 19, bg = "#fcfcf8", box.col = "#cdd7ca", cex = 0.75)
  box(col = "#a9b8ad")
  mtext("Spruce SNP sampling in Czechia", side = 3, outer = TRUE, line = 0.1, font = 2, cex = 1.15)
  invisible(NULL)
}

plot_scores <- function(scores, group, title, xlab, ylab, legend_position = "topright", ellipses = FALSE) {
  colors <- group_colors(group)
  plot(scores[, 1], scores[, 2], col = colors[group], pch = 19,
       main = title, xlab = xlab, ylab = ylab)
  if (ellipses) {
    angle <- seq(0, 2 * pi, length.out = 100)
    circle <- rbind(cos(angle), sin(angle))
    for (label in levels(group)) {
      points <- scores[group == label, 1:2, drop = FALSE]
      if (nrow(points) < 3) next
      shape <- eigen(cov(points), symmetric = TRUE)
      ring <- t(shape$vectors %*% diag(sqrt(pmax(0, shape$values) * qchisq(.68, 2))) %*% circle)
      ring <- sweep(ring, 2, colMeans(points), "+")
      lines(ring, col = colors[[label]], lwd = 2)
    }
  }
  legend(legend_position, legend = levels(group), col = colors, pch = 19, bty = "n")
}

teach_pca <- function(dosage, group, title, ellipses = FALSE) {
  if (min(dim(dosage)) < 2) {
    message("PCA plot needs at least two individuals and two variable loci.")
    return(invisible(NULL))
  }
  # Center the allele dosages. Scaling to unit variance would upweight rare SNPs.
  pca <- prcomp(dosage, center = TRUE, scale. = FALSE)
  percent <- 100 * pca$sdev^2 / sum(pca$sdev^2)
  plot_scores(pca$x, group, title, sprintf("PC1 (%.1f%%)", percent[1]),
              sprintf("PC2 (%.1f%%)", percent[2]), ellipses = ellipses)
  invisible(pca)
}

teach_dapc <- function(genotypes, group, n_pcs, title, max_missing = 0.20) {
  # Hold out about 25% of each group. Fit filters, PCA and LDA on training rows.
  by_group <- split(seq_along(group), group)
  if (any(lengths(by_group) < 4)) {
    message("DAPC holdout needs at least four individuals per group.")
    return(invisible(NULL))
  }
  test <- unlist(lapply(by_group, function(rows) {
    sample(rows, max(1, floor(length(rows) / 4)))
  }), use.names = FALSE)
  train <- setdiff(seq_along(group), test)
  dosage <- snp_matrix(genotypes, train, max_missing)
  if (ncol(dosage) == 0) {
    message("DAPC skipped because the training set has no variable loci.")
    return(invisible(NULL))
  }
  train_matrix <- dosage[train, , drop = FALSE]
  # Discriminant axes depend on the groups and within-group rank.
  within <- train_matrix
  for (label in levels(group)) {
    rows <- which(group[train] == label)
    within[rows, ] <- sweep(train_matrix[rows, , drop = FALSE], 2,
                            colMeans(train_matrix[rows, , drop = FALSE]))
  }
  retained <- min(n_pcs, qr(within)$rank, nrow(train_matrix) - nlevels(group))
  if (retained < 1) {
    message("DAPC skipped because there is no within-group variation.")
    return(invisible(NULL))
  }
  fit <- adegenet::dapc(train_matrix, grp = group[train], n.pca = retained,
                        n.da = min(nlevels(group) - 1, retained), scale = FALSE)
  prediction <- predict(fit, newdata = dosage[test, , drop = FALSE])
  cat("Retained PCs:", fit$n.pca, "\n")
  confusion <- table(Observed = group[test],
                     Predicted = factor(prediction$assign, levels = levels(group)))
  print(confusion)
  cat(sprintf("Training accuracy %.1f%% | holdout accuracy %.1f%% | mean group recall %.1f%%\n",
              100 * mean(fit$assign == group[train]),
              100 * mean(prediction$assign == group[test]),
              100 * mean(diag(prop.table(confusion, margin = 1)))))
  if (ncol(prediction$ind.scores) >= 2) {
    plot_scores(prediction$ind.scores, group[test], title, "LD1", "LD2")
  } else {
    stripchart(drop(prediction$ind.scores) ~ group[test], method = "jitter",
               pch = 19, col = group_colors(group), main = title,
               xlab = "LD1", ylab = "Observed population")
  }
  invisible(fit)
}
