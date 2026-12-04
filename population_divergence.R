# Lesson 1. Run from the tutorial folder with source("population_divergence.R").
source("ordination.R")

seed <- 42
n_individuals <- 100L     # Diploid individuals per population (equal sizes)
n_snps <- 500L            # Independent, initially variable loci
n_generations <- 200L     # Generations after the split
mutation_rate <- 7e-9     # Per allele copy, per site, per generation
migration_rate <- 0       # Fraction from the other population each generation
dapc_pcs <- 10L

whole_numbers <- c(n_individuals, n_snps, n_generations, dapc_pcs)
stopifnot(all(is.finite(whole_numbers)), all(whole_numbers == floor(whole_numbers)),
          n_individuals >= 4, n_snps >= 1, n_generations >= 0,
          mutation_rate >= 0, mutation_rate <= 1,
          migration_rate >= 0, migration_rate <= 0.5, dapc_pcs >= 1)
set.seed(seed)
lesson_plots("divergence")
copies <- 2 * n_individuals
generation <- 0:n_generations
group <- factor(rep(c("A", "B"), each = n_individuals))

# Both populations inherit the same starting allele counts.
# Track alternate-allele copies. Randomly pair them for the diploid snapshots.
starting_counts <- round(copies * runif(n_snps, 0.1, 0.5))
counts <- cbind(A = starting_counts, B = starting_counts)
initial_counts <- counts

lesson_step("1. Divergence after a split",
            "The starting allele frequencies are identical. What makes them diverge?")
expected_mutations <- 2 * copies * n_snps * n_generations * mutation_rate
cat(sprintf("Expected allele flips across both populations: %.3f\n", expected_mutations))
observed_mutations <- 0
frequency_a <- frequency_b <- numeric(length(generation))
metrics <- matrix(NA_real_, nrow = length(generation), ncol = 5,
                  dimnames = list(NULL, c("Hs", "Ht", "Gst", "Gst_prime", "Jost_D")))

for (i in seq_along(generation)) {
  p <- counts / copies
  frequency_a[i] <- p[1, "A"]
  frequency_b[i] <- p[1, "B"]

  # Give both populations equal weight. Average heterozygosities over loci first.
  hs <- mean(2 * p * (1 - p))
  pooled <- rowMeans(p)
  ht <- mean(2 * pooled * (1 - pooled))
  gst <- if (ht > 0) (ht - hs) / ht else NA_real_
  gst_max <- (1 - hs) / (1 + hs)  # Hedrick, two populations
  metrics[i, ] <- c(hs, ht, gst, gst / gst_max, 2 * (ht - hs) / (1 - hs))

  if (i == length(generation)) break

  # Exchange a fraction of each gene pool, then sample the next generation.
  gamete_p <- (1 - migration_rate) * p + migration_rate * p[, c("B", "A")]
  sampled <- rbinom(length(counts), copies, gamete_p)

  # Symmetric mutation between the two allele states, counted explicitly.
  gains <- rbinom(length(counts), copies - sampled, mutation_rate)
  losses <- rbinom(length(counts), sampled, mutation_rate)
  observed_mutations <- observed_mutations + sum(gains + losses)
  counts[] <- sampled + gains - losses
}

cat("Simulated allele flips:", observed_mutations, "\n")
colors <- group_colors(group)
plot_type <- if (n_generations == 0) "p" else "l"
matplot(generation, cbind(frequency_a, frequency_b), type = plot_type, lty = 1, lwd = 2,
        col = colors, ylim = c(0, 1), xlab = "Generations since split",
        ylab = "Alternate-allele frequency", main = "Drift at the first SNP")
legend("topright", c("Population A", "Population B"), col = colors,
       lty = 1, lwd = 2, bty = "n")

lesson_step("2. Measure differentiation",
            "Compare the three curves. What changes if you increase population size or allow migration?")
trajectory <- data.frame(generation = generation, metrics)
print(round(trajectory[unique(c(1, nrow(trajectory))), ], 4), row.names = FALSE)
metric_columns <- c("Gst", "Gst_prime", "Jost_D")
metric_colors <- hcl.colors(3, "Dark 3")
matplot(generation, trajectory[, metric_columns], type = plot_type, lty = 1:3, pch = 1:3,
        lwd = 2, col = metric_colors, ylim = c(0, 1), xlab = "Generations since split",
        ylab = "Differentiation", main = "Differentiation across all simulated loci")
legend("topleft", c("Gst (heterozygosity Fst)", "Hedrick's G'st", "Jost's D"),
       col = metric_colors, lty = 1:3, lwd = 2, bty = "n")

diploid_snapshot <- function(allele_counts) {
  # Random pairing preserves the realized allele counts in each population.
  dosage <- matrix(0L, nrow = length(group), ncol = n_snps)
  for (population in seq_len(ncol(allele_counts))) {
    for (locus in seq_len(n_snps)) {
      count <- allele_counts[locus, population]
      alleles <- sample(rep(c(0L, 1L), c(copies - count, count)))
      dosage[group == levels(group)[population], locus] <-
        rowSums(matrix(alleles, ncol = 2))
    }
  }
  dosage
}

wc_summary <- function(dosage) {
  variable <- colMeans(dosage) > 0 & colMeans(dosage) < 2
  if (!any(variable)) return(c(Fst = NA, Fis = NA, Fit = NA))
  # hierfstat uses paired allele codes 11 (0/0), 12 (0/1), and 22 (1/1).
  codes <- dosage[, variable, drop = FALSE]
  codes[] <- c(11, 12, 22)[codes + 1]
  wc <- hierfstat::wc(data.frame(pop = as.integer(group), codes))
  c(Fst = wc$FST, Fis = wc$FIS, Fit = 1 - (1 - wc$FST) * (1 - wc$FIS))
}

initial_genotypes <- diploid_snapshot(initial_counts)
final_genotypes <- if (n_generations > 0) diploid_snapshot(counts) else initial_genotypes
cat("Weir-Cockerham F-statistics from the two diploid snapshots\n")
print(round(rbind(Initial = wc_summary(initial_genotypes),
                  Final = wc_summary(final_genotypes)), 4))

lesson_step("3. PCA and DAPC",
            "Can you see the population split without labels? How well does DAPC classify unseen individuals?")
all_rows <- seq_along(group)
initial_pca <- teach_pca(snp_matrix(initial_genotypes, all_rows), group,
                         "PCA at the split")
final_pca <- teach_pca(snp_matrix(final_genotypes, all_rows), group,
                       sprintf("PCA after %d generations", n_generations))
cat("\nDAPC at the split\n")
set.seed(seed)
initial_dapc <- teach_dapc(initial_genotypes, group, dapc_pcs, "DAPC at the split (holdout)")
cat("\nDAPC at the final generation\n")
set.seed(seed)
final_dapc <- teach_dapc(final_genotypes, group, dapc_pcs,
                         sprintf("DAPC at generation %d (holdout)", n_generations))

if (!interactive()) invisible(dev.off())
