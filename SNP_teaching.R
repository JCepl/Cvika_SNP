# Lesson 2. Run from the tutorial folder with source("SNP_teaching.R").
source("ordination.R")

data_dir <- path.expand(Sys.getenv(
  "SNP_DATA_DIR",
  unset = "~/Documents/D_MAC_2026/Cvika_Slechteni_SNP/cviceni_genetika_5"
))
max_missing <- 0.20  # Drop a locus if more than 20% of calls are missing
dapc_pcs <- 10L      # Try 2, 10, and 30 PCs for the same held-out split
set.seed(42)

lesson_step("1. Read the spruce SNPs and match sample IDs",
            "What does a dosage of 0, 1, or 2 mean? How is missing data represented?")
vcf_path <- file.path(data_dir, "10_60DP.vcf")
metadata_path <- file.path(data_dir, "eco_ext.txt")
if (!all(file.exists(vcf_path, metadata_path))) {
  stop("Set SNP_DATA_DIR to the folder containing 10_60DP.vcf and eco_ext.txt.")
}
vcf <- vcfR::read.vcfR(vcf_path, verbose = FALSE)
metadata <- read.table(metadata_path, header = TRUE, row.names = 1)
sample_ids <- colnames(vcf@gt)[-1]
ids <- as.character(metadata[[1]])
stopifnot(!anyDuplicated(ids), !anyDuplicated(sample_ids), all(sample_ids %in% ids))
metadata <- metadata[match(sample_ids, ids), , drop = FALSE]
rownames(metadata) <- sample_ids
group <- factor(metadata$subgroup)
stopifnot(!anyNA(group), nlevels(group) >= 2)

# Keep single-base REF/ALT records with one alternate allele.
is_snp <- grepl("^[ACGT]$", vcf@fix[, "REF"]) & grepl("^[ACGT]$", vcf@fix[, "ALT"])
gt <- t(vcfR::extract.gt(vcf[is_snp, ], element = "GT"))
# Phase and allele order do not affect dosage. Partial calls are missing.
dosage_key <- c("0/0" = 0, "0/1" = 1, "1/0" = 1, "1/1" = 2,
                "0|0" = 0, "0|1" = 1, "1|0" = 1, "1|1" = 2)
called <- !is.na(gt) & !grepl("[.]", gt)
stopifnot(all(gt[called] %in% names(dosage_key)))
genotypes <- matrix(unname(dosage_key[gt]), nrow = nrow(gt), dimnames = dimnames(gt))
cat(nrow(genotypes), "samples;", ncol(genotypes), "biallelic SNPs\n")
print(table(group))
print(genotypes[1:5, 1:5])

lesson_plots("spruce")
colors <- group_colors(group)
plot_spruce_locations(metadata, group)

lesson_step("2. PCA without group labels",
            "Where do the subgroups overlap? How much SNP variation do PC1 and PC2 capture?")
dosage <- snp_matrix(genotypes, seq_len(nrow(genotypes)), max_missing)
cat(ncol(dosage), "loci retained for PCA and RDA after filtering\n")
spruce_pca <- teach_pca(dosage, group, "Spruce SNPs: PCA", ellipses = TRUE)

lesson_step("3. DAPC with known subgroups",
            "Compare training and holdout accuracy. Does adding more PCs help both?")
spruce_dapc <- teach_dapc(genotypes, group, dapc_pcs, "Spruce SNPs: DAPC (holdout)",
                          max_missing)

lesson_step("4. RDA with elevation and geography",
            "How much dosage variation is associated with elevation after accounting for location?")
env <- data.frame(elevation = metadata$ele, latitude = metadata$lat,
                  longitude = metadata$lon)
complete <- complete.cases(env)
env <- env[complete, , drop = FALSE]
rda_dosage <- dosage[complete, , drop = FALSE]

# RDA fits each SNP dosage to the predictors and ordains the fitted values.
spruce_rda <- vegan::rda(rda_dosage ~ elevation + latitude + longitude, data = env)
elevation_rda <- vegan::rda(rda_dosage ~ elevation + Condition(latitude + longitude),
                            data = env)
cat("RDA with elevation, latitude, and longitude\n")
print(vegan::RsquareAdj(spruce_rda))
cat("Partial RDA for elevation after accounting for latitude and longitude\n")
print(vegan::RsquareAdj(elevation_rda))

if (spruce_rda$CCA$rank >= 2) {
  scores <- vegan::scores(spruce_rda, display = "lc", choices = 1:2)
  site_scores <- vegan::scores(spruce_rda, display = "sites", choices = 1:2)
  arrows <- vegan::scores(spruce_rda, display = "bp", choices = 1:2)
  axis_pct <- 100 * vegan::eigenvals(spruce_rda, model = "constrained") / spruce_rda$tot.chi
  # Rescale arrows for legibility while preserving their relative lengths.
  arrow_scale <- 0.65 * min(apply(abs(scores), 2, max) / apply(abs(arrows), 2, max))
  arrows <- arrows * arrow_scale
  rda_group <- droplevels(group[complete])
  x_label <- sprintf("RDA1 (%.1f%% of total)", axis_pct[1])
  y_label <- sprintf("RDA2 (%.1f%% of total)", axis_pct[2])
  plot_scores(scores, rda_group, "Spruce SNPs: fitted RDA scores",
              x_label, y_label, legend_position = "bottomleft")
  arrows(0, 0, arrows[, 1], arrows[, 2], length = 0.1)
  text(arrows, labels = rownames(arrows), pos = 3, cex = 0.8)
  plot_scores(site_scores, rda_group, "Spruce SNPs: observed dosages on the RDA axes",
              x_label, y_label)
}

if (!interactive()) invisible(dev.off())
