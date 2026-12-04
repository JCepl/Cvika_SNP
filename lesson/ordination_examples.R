# Run from the repository root to regenerate the Iris and DAPC examples.
source("ordination.R")

fit_dapc <- function(data, groups, training, testing, pcs, snps) {
  # Learn the SNP filter and imputation means from this fit's training rows.
  if (snps) data <- snp_matrix(data, training)
  model <- adegenet::dapc(data[training, , drop = FALSE], grp = groups[training],
                          n.pca = pcs, n.da = min(nlevels(groups) - 1, pcs),
                          scale = !snps)
  prediction <- predict(model, newdata = data[testing, , drop = FALSE])
  list(model = model, predicted = prediction$assign, scores = prediction$ind.scores)
}

validate_dapc <- function(data, groups, candidates, snps = FALSE) {
  set.seed(42)
  by_group <- split(seq_along(groups), groups)
  test <- unlist(lapply(by_group, function(indices) {
    sample(indices, floor(length(indices) / 4))
  }), use.names = FALSE)
  train <- setdiff(seq_along(groups), test)

  # Make one stratified five-fold split of training data and reuse it for each candidate.
  folds <- integer(nrow(data))
  for (indices in split(train, groups[train])) {
    folds[indices] <- sample(rep(1:5, length.out = length(indices)))
  }
  correct <- vapply(candidates, function(pcs) {
    sum(vapply(1:5, function(fold) {
      validation <- train[folds[train] == fold]
      fitting <- train[folds[train] != fold]
      result <- fit_dapc(data, groups, fitting, validation, pcs, snps)
      sum(result$predicted == groups[validation])
    }, integer(1)))
  }, integer(1))

  # Candidate counts are ascending, so a tie favors the smaller model.
  best <- candidates[which.max(correct)]
  final <- fit_dapc(data, groups, train, test, best, snps)
  confusion <- table(observed = groups[test], predicted = final$predicted)
  list(candidates = data.frame(pcs = candidates, accuracy = 100 * correct / length(train)),
       best = best, test_accuracy = 100 * sum(diag(confusion)) / sum(confusion),
       n_train = length(train), n_test = length(test),
       labels = levels(groups), confusion = unclass(unname(confusion)),
       observed = as.character(groups[test]), scores = unname(final$scores))
}

iris_data <- as.matrix(iris[, 1:4])
set.seed(42)
iris_by_species <- split(seq_len(nrow(iris_data)), iris$Species)
iris_holdout <- lapply(iris_by_species, sample, size = 10)
# Each batch has 10 withheld flowers, with at least three from each species.
iris_batch_ids <- unlist(lapply(seq_along(iris_holdout), function(i) (0:9 + i - 1) %% 3 + 1))
iris_batches <- lapply(split(unlist(iris_holdout), iris_batch_ids), sample)
iris_training <- setdiff(seq_len(nrow(iris_data)), unlist(iris_holdout))
iris_pca <- prcomp(iris_data[iris_training, ], scale. = TRUE)
iris_labels <- levels(iris$Species)
iris_lda <- MASS::lda(iris_data[iris_training, ], iris$Species[iris_training],
                     prior = rep(1 / length(iris_labels), length(iris_labels)))
iris_ld_scores <- predict(iris_lda)$x
iris_centers <- t(vapply(iris_labels, function(label) {
  colMeans(iris_ld_scores[iris$Species[iris_training] == label, , drop = FALSE])
}, numeric(ncol(iris_ld_scores))))
iris_example <- list(measurements = unname(iris_data[iris_training, ]),
                     features = c("Sepal length", "Sepal width", "Petal length", "Petal width"),
                     groups = as.character(iris$Species[iris_training]),
                     scores = unname(iris_pca$x),
                     loadings = unname(iris_pca$rotation),
                     variance = 100 * iris_pca$sdev^2 / sum(iris_pca$sdev^2),
                     lda = list(scores = unname(iris_ld_scores), labels = iris_labels,
                                centers = unname(iris_centers)),
                     batches = unname(lapply(iris_batches, function(rows) {
                       projected <- predict(iris_lda, newdata = iris_data[rows, ])
                       nearest <- apply(projected$x, 1, function(point) {
                         which.min(rowSums(sweep(iris_centers, 2, point)^2))
                       })
                       stopifnot(all(iris_labels[nearest] == as.character(projected$class)))
                       list(scores = unname(projected$x),
                            species = as.character(iris$Species[rows]),
                            measurements = unname(iris_data[rows, ]))
                     })))
iris_validation <- validate_dapc(iris_data, iris$Species, 1:4)

# Reuse the SNP lesson's input checks and sample-ID matching.
source("SNP_teaching.R")
spruce_validation <- validate_dapc(genotypes, group, c(2L, 10L, 30L), snps = TRUE)
# Refit on all trees for the descriptive figure after choosing the PC count.
all_trees <- seq_len(nrow(genotypes))
spruce_full <- fit_dapc(genotypes, group, all_trees, all_trees, spruce_validation$best, snps = TRUE)
png("lesson/figures/spruce-dapc-full.png", width = 1200, height = 840, res = 135)
plot_scores(spruce_full$scores, group,
            sprintf("Spruce DAPC, all trees (%d PCs)", spruce_validation$best), "LD1", "LD2", ellipses = TRUE)
invisible(dev.off())
png("lesson/figures/spruce-01.png", width = 1200, height = 840, res = 135)
plot_spruce_locations(metadata, group)
invisible(dev.off())
png("lesson/figures/spruce-elevation.png", width = 1200, height = 650, res = 135)
colors <- group_colors(group)
west <- min(metadata$lon)
km_per_degree <- 111.32 * cos(mean(metadata$lat) * pi / 180)
east_west_km <- (metadata$lon - west) * km_per_degree
par(mar = c(4, 4.2, 5, 1))
plot(metadata$lon, metadata$ele, col = adjustcolor(colors[group], .65), pch = 19,
     xlab = "Longitude (°E)", ylab = "Elevation (m)")
km <- seq(0, max(east_west_km), by = 20)
axis(3, at = west + km / km_per_degree, labels = km)
mtext("Approx. km east of westernmost sample", side = 3, line = 2.25)
legend("topleft", levels(group), pch = 19, col = colors, bty = "n")
invisible(dev.off())
png("lesson/figures/spruce-02.png", width = 1200, height = 840, res = 135)
invisible(teach_pca(dosage, group, "Spruce SNPs: PCA", ellipses = TRUE))
invisible(dev.off())

spruce_summary <- spruce_validation[setdiff(names(spruce_validation), c("observed", "scores"))]
examples <- list(iris = iris_example, irisDapc = iris_validation, spruceDapc = spruce_summary)
json <- jsonlite::toJSON(examples, auto_unbox = TRUE, digits = 7)
writeLines(paste0("const ordinationExamples = ", json, ";"), "lesson/ordination-data.js")
print(iris_validation[c("candidates", "best", "test_accuracy", "confusion")])
print(spruce_validation[c("candidates", "best", "test_accuracy", "confusion")])
