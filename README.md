# Population divergence, PCA, DAPC, and RDA

Start with two simulated populations that have identical allele frequencies. Follow their divergence, then ask what the same genotypes look like in PCA and DAPC. Finish with the spruce SNP data and use RDA to relate genotype variation to elevation and geography.

## Run the lessons

Open R or RStudio and run these commands. The first command sets the working directory for both scripts.

```r
setwd("~/Documents/ChatGPT/Cvika_SNP")
# One-time setup if any packages are missing:
# install.packages(c("hierfstat", "adegenet", "vcfR", "vegan"))

source("population_divergence.R")
source("SNP_teaching.R")
```

At each new section, discuss the prompt and press Enter in the console. You can also run the script one section at a time in RStudio. Set `options(snp.pause = FALSE)` to run straight through. From a terminal in this folder, run `Rscript population_divergence.R` or `Rscript SNP_teaching.R`. Terminal runs print results and save figures in `plots/`, replacing plots with the same names.

The spruce lesson reads `10_60DP.vcf` and `eco_ext.txt` from the existing `Cvika_Slechteni_SNP/cviceni_genetika_5` folder. If you have those files somewhere else, set `Sys.setenv(SNP_DATA_DIR = "/path/to/data")` before sourcing the script.

The spruce sampling map uses the Czechia outline and regions from `RCzechia`. The HTML includes the generated map. Run the SNP lesson with `RCzechia` installed and copy `plots/spruce-01.png` to `lesson/figures/spruce-01.png` to regenerate the HTML map.

## 1. Simulate a split and measure divergence

Edit the settings at the top of [population_divergence.R](population_divergence.R). Defaults are **100 diploid individuals per population, 500 independent SNPs, 200 generations, and zero migration**. Both populations start with the same counts at each SNP. This is a neutral Wright–Fisher model with two equally sized populations, independent loci, and constant population sizes. In this idealized model, the size parameter controls drift directly. The loci start polymorphic, so drift can create differentiation as soon as the populations split.

`mutation_rate` is the per-site probability that an allele copy flips in one generation. The default `7e-9` comes from an experimental estimate for *Arabidopsis thaliana* and serves as a plant-scale benchmark. At the defaults, the expected number of flips at the 500 tracked sites across the whole run is 0.28. [Ossowski et al. (2010)](https://pubmed.ncbi.nlm.nih.gov/20044577/)

| Measure | How to read it |
|---|---|
| **Hₛ** and **Hₜ** | Expected heterozygosity within populations and in their pooled allele frequencies. Both are averaged across the starting set of loci. |
| **Gₛₜ** | Heterozygosity-based Fₛₜ, calculated each generation as (Hₜ − Hₛ) / Hₜ. |
| **Hedrick’s G′ₛₜ** | Gₛₜ divided by its maximum given Hₛ for two populations. |
| **Jost’s D** | Allelic differentiation based on effective allele diversity. For two equal populations, this lesson calculates 2(Hₜ − Hₛ) / (1 − Hₛ) using mean heterozygosities. |
| **Weir–Cockerham Fₛₜ, Fᵢₛ, Fᵢₜ** | Overall estimates from the diploid genotype snapshots at the split and at the final generation. Fᵢₛ expresses a heterozygote deficit within populations and Fᵢₜ expresses it relative to the pooled total. Finite-sample estimates can be slightly negative. |

The time series uses ratios of mean heterozygosities across loci. The Weir–Cockerham estimator combines genotype-based variance components, so its Fₛₜ can differ from Gₛₜ at the same generation. [Hedrick (2005)](https://pubmed.ncbi.nlm.nih.gov/16329237/), [Jost (2008)](https://agris.fao.org/search/zh/records/65de99f44c5aef494fdca4b4), [Weir and Cockerham (1984)](https://onlinelibrary.wiley.com/doi/10.1111/j.1558-5646.1984.tb05657.x)

Change one setting at a time, then repeat with a few seeds.

1. Try `n_individuals <- 500L`. Compare the first-SNP trace with the across-locus metrics. Which shows the cleaner effect of population size?
2. Restore the defaults and try `migration_rate <- 0.01`. How does mixing 1% of the two gene pools per generation change the curves and the ordinations?
3. Try `mutation_rate <- 0`, `7e-9`, and `1e-3`. The last value is deliberately exaggerated for class. Compare the number of flips and the amount of within-population variation.
4. Compare the split and final **PCA** plots. PCA uses centered 0/1/2 allele dosages, with color added after fitting. Which axis captures the population split? Would you see the same pattern if you only looked at one SNP?
5. Compare the **DAPC** training and holdout accuracies. DAPC finds axes that separate known groups after PCA. With two groups there is only one possible discriminant axis. The holdout plots use observed labels for color and show only the individuals held out from fitting. [Jombart et al. (2010)](https://link.springer.com/article/10.1186/1471-2156-11-94)

## 2. Run the spruce SNP lesson

1. **Read and inspect.** In [SNP_teaching.R](SNP_teaching.R), match the VCF to the metadata by sample ID. Inspect the 0/1/2 dosages, the number of individuals per subgroup, and the coordinate plot.
2. **PCA.** Read the percent variation on the axes. Which groups separate visibly? Which overlap? The script drops loci with more than 20% missing calls or no variation, fills missing dosages with the locus mean, and centers each SNP.
3. **DAPC.** Compare 2, 10, and 30 PCs by editing `dapc_pcs`. The seed keeps the stratified holdout split fixed. Preprocessing, PCA, and discriminant analysis are fit on the training individuals. Read the confusion matrix and mean group recall as well as overall accuracy because subgroup sizes differ. Use this split to illustrate sensitivity to PC count. For a formal predictive comparison, select the PC count within training data and use a separate evaluation set. A random holdout here measures classification within this sampling design. Predicting a new site would call for a site-based split.
4. **RDA.** Model the SNP dosage matrix with elevation, latitude, and longitude. RDA performs a PCA on the fitted values from these multivariate regressions. Compare the plot of fitted scores with the projection of observed dosages onto the same RDA axes. Check adjusted R² alongside the plots. Then read the partial RDA estimate for elevation after accounting for latitude and longitude. These are descriptive associations, and group separation on fitted axes can reflect the sampling geography. [Legendre et al. (2011)](https://besjournals.onlinelibrary.wiley.com/doi/10.1111/j.2041-210X.2010.00078.x)

## Interactive classroom lesson

Open [the SNP practical](https://jcepl.github.io/Cvika_SNP/lesson/) in a browser. The lesson includes population divergence and migration, PCA and DAPC, the Czech spruce study, breeding-trial GWAS and a radiata pine BLAST exercise, and a postglacial spruce simulation.

To run it locally, keep the whole `lesson/` folder together and open [lesson/index.html](lesson/index.html). The BLAST step uses NCBI and needs an internet connection. Practical task ticks and saved simulation runs are stored in the current browser. Saved runs can be exported as CSV.

The R examples use separate teaching data. This repository includes the scripts and the figures used by the lesson.
