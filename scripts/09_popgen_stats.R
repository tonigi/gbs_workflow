#!/usr/bin/env Rscript
# PCA, FIS (hierfstat, 1000 bootstraps), pairwise FST (StAMPP, 9999 bootstraps, 99.5% CI) and a Mantel test
# (vegan, Pearson) of isolation by distance, as in the paper.
# How to use: Rscript scripts/09_popgen_stats.R filtered.vcf populations_filtered.txt coords.tsv
#   populations_filtered.txt: sample<TAB>population (popmap)
#   coords.tsv: population<TAB>latitude<TAB>longitude (decimal degrees, header row)
# Run from the repo root. Output: 09_stats/
# Packages: vcfR adegenet hierfstat StAMPP vegan geosphere ggplot2
suppressMessages({library(vcfR); library(adegenet); library(hierfstat); library(StAMPP)
                  library(vegan); library(geosphere); library(ggplot2)})
args <- commandArgs(trailingOnly = TRUE)
vcf_file <- args[1]; popmap_file <- args[2]; coords_file <- args[3]
dir.create("09_stats", showWarnings = FALSE)

popmap <- read.table(popmap_file, sep = "\t", header = FALSE, stringsAsFactors = FALSE)
coords <- read.table(coords_file, sep = "\t", header = TRUE, stringsAsFactors = FALSE)
vcf <- read.vcfR(vcf_file, verbose = FALSE)
gl <- vcfR2genlight(vcf)
pops <- popmap[match(indNames(gl), popmap[, 1]), 2]
stopifnot(!anyNA(pops))
pop(gl) <- factor(pops); ploidy(gl) <- 2

## PCA (R stats::prcomp on genotype dosages, missing values imputed with the SNP mean)
X <- as.matrix(gl)
X <- apply(X, 2, function(x) { x[is.na(x)] <- mean(x, na.rm = TRUE); x })
X <- X[, apply(X, 2, var) > 0]
pca <- prcomp(X, center = TRUE)
ve <- round(100 * pca$sdev^2 / sum(pca$sdev^2), 2)
scores <- data.frame(sample = indNames(gl), pop = pops, pca$x[, 1:3])
write.csv(scores, "09_stats/pca_scores.csv", row.names = FALSE)
pdf("09_stats/pca.pdf", width = 8, height = 6)
print(ggplot(scores, aes(PC1, PC2, colour = pop)) + geom_point() +
        labs(x = paste0("PC1 (", ve[1], "%)"), y = paste0("PC2 (", ve[2], "%)")))
print(ggplot(scores, aes(PC1, PC3, colour = pop)) + geom_point() +
        labs(x = paste0("PC1 (", ve[1], "%)"), y = paste0("PC3 (", ve[3], "%)")))
dev.off()

## FIS per population with bootstrap confidence intervals
gi <- vcfR2genind(vcf); pop(gi) <- factor(pops[match(indNames(gi), indNames(gl))])
hf <- genind2hierfstat(gi)
fis <- boot.ppfis(hf, nboot = 1000)
write.csv(fis$fis.ci, "09_stats/fis_ci.csv")

## Pairwise FST
fst <- stamppFst(gl, nboots = 9999, percent = 99.5, nclusters = 4)
write.csv(fst$Fsts, "09_stats/fst.csv"); write.csv(fst$Pvalues, "09_stats/fst_pvalues.csv")

## Mantel test: geographic distance vs pairwise FST
fm <- fst$Fsts; fm[upper.tri(fm)] <- t(fm)[upper.tri(fm)]; diag(fm) <- 0
pn <- rownames(fm)
cc <- coords[match(pn, coords[, 1]), ]
geo <- distm(cc[, c(3, 2)], fun = distHaversine) / 1000
rownames(geo) <- colnames(geo) <- pn
man <- mantel(as.dist(fm), as.dist(geo), method = "pearson", permutations = 9999)
capture.output(man, file = "09_stats/mantel.txt")
print(man)
