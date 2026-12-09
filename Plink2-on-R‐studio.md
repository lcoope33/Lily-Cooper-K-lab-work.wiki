Save this as a .R script and hit source in R studio terminal to run at once

```bash

# =============================================================================
# Pairwise genotype similarity (identity-by-state, IBS) from a HapMap file
#
# Input : HapMap genotype file (.hmp.txt), e.g. from TASSEL
#         (11 metadata columns, then one column per sample; genotypes either
#          two-letter "AG"/"NN" or single-letter IUPAC "R"/"N")
# Output: similarity + distance matrices, top-pairs table, QC and similarity
#         plots, all written to `out_dir`
#
# Usage : source("genotype_similarity.R")   # after editing the settings below
#    or : Rscript genotype_similarity.R your_snps.hmp.txt
# =============================================================================

getwd()
setwd("C:/Users/lcoope33/OneDrive - University of Tennessee/GWAS")

# ---- 0. SETTINGS (edit these) ------------------------------------------------
hmp_file            <- "CS_R15_cleaned.hmp.txt"  # path to HapMap file
out_dir             <- "PLINK_output"         # all results go here
meta_file           <- NULL                 # optional CSV with columns: sample,group
min_snp_call_rate   <- 0.80                 # keep SNPs genotyped in >= 80% of samples
min_maf             <- 0.05                 # keep SNPs with minor allele freq >= 0.05
max_sample_missing  <- 0.50                 # drop samples missing > 50% of SNPs
dup_threshold       <- 0.95                 # pairs above this IBS = likely duplicates/clones
block_size          <- 50000                # SNPs per block (lower if RAM is tight)
# ------------------------------------------------------------------------------

# RUn installs if using for the first time
# install.packages("https://cran.r-project.org/src/contrib/Archive/ggplot2/ggplot2_3.5.2.tar.gz",
 #                repos = NULL, type = "source")
# install.packages("RColorBrewer", type = "binary", repos = "https://cloud.r-project.org")
# install.packages("https://cran.r-project.org/src/contrib/pheatmap_1.0.13.tar.gz",
#                 repos = NULL, type = "source")
# install.packages("data.table", type = "binary", repos = "https://cloud.r-project.org")

library(data.table); library(ggplot2); library(pheatmap)

args <- commandArgs(trailingOnly = TRUE)
if (length(args) >= 1) hmp_file <- args[1]

# ---- 1. PACKAGES -------------------------------------------------------------
pkgs <- c("data.table", "ggplot2", "pheatmap")
for (p in pkgs) {
  if (!requireNamespace(p, quietly = TRUE)) install.packages(p, repos = "https://cloud.r-project.org")
  suppressPackageStartupMessages(library(p, character.only = TRUE))
}

dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
outpath <- function(...) file.path(out_dir, ...)

save_gg <- function(p, name, w = 7, h = 5) {
  print(p)
  ggsave(outpath(name), p, width = w, height = h)
}

# ---- 2. READ HAPMAP ----------------------------------------------------------
message("Reading ", hmp_file, " ...")
hmp <- fread(hmp_file, colClasses = "character", data.table = FALSE,
             check.names = FALSE, na.strings = c("NA", ""))
stopifnot(ncol(hmp) > 11)

snp_id   <- hmp[[1]]
alleles  <- hmp[[2]]
samples  <- colnames(hmp)[-(1:11)]
message(sprintf("  %d SNP rows x %d samples", nrow(hmp), length(samples)))

# keep biallelic SNPs only (drop indels, multi-allelic)
keep <- !is.na(alleles) & grepl("^[ACGT]/[ACGT]$", alleles)
message(sprintf("  keeping %d biallelic SNPs (dropped %d)", sum(keep), sum(!keep)))
gt      <- as.matrix(hmp[keep, -(1:11), drop = FALSE])
snp_id  <- snp_id[keep]
alleles <- alleles[keep]
rm(hmp); invisible(gc())

# ---- 3. GENOTYPES -> ALT-ALLELE DOSAGE (0/1/2/NA) ----------------------------
# single-letter IUPAC codes -> two-letter genotypes
iupac <- c(A = "AA", C = "CC", G = "GG", T = "TT",
           R = "AG", Y = "CT", S = "CG", W = "AT", K = "GT", M = "AC")
single <- matrix(nchar(gt) == 1, nrow(gt))
single[is.na(single)] <- FALSE
gt[single] <- unname(iupac[gt[single]])   # unknown codes (e.g. "N") become NA

A1 <- rep(substr(alleles, 1, 1), times = ncol(gt))
A2 <- rep(substr(alleles, 3, 3), times = ncol(gt))
c1 <- substr(gt, 1, 1)
c2 <- substr(gt, 2, 2)

valid <- (c1 == A1 | c1 == A2) & (c2 == A1 | c2 == A2)
valid[is.na(valid)] <- FALSE
dos <- (c1 == A2) + (c2 == A2)
dos[!valid] <- NA
dos <- matrix(as.integer(dos), nrow = nrow(gt), dimnames = list(snp_id, samples))
rm(gt, A1, A2, c1, c2, valid, single); invisible(gc())

# ---- 4. QC + FILTERING -------------------------------------------------------
snp_call  <- rowMeans(!is.na(dos))
snp_maf   <- { p <- rowMeans(dos, na.rm = TRUE) / 2; pmin(p, 1 - p) }

qc_snp <- data.frame(call_rate = snp_call, maf = snp_maf)
save_gg(ggplot(qc_snp, aes(call_rate)) + geom_histogram(bins = 50, fill = "steelblue", colour = "white") +
          geom_vline(xintercept = min_snp_call_rate, colour = "red", linetype = 2) +
          labs(title = "SNP call rate", x = "Fraction of samples genotyped", y = "SNPs") + theme_bw(),
        "qc_snp_call_rate.pdf")
save_gg(ggplot(qc_snp, aes(maf)) + geom_histogram(bins = 50, fill = "darkorange", colour = "white", na.rm = TRUE) +
          geom_vline(xintercept = min_maf, colour = "red", linetype = 2) +
          labs(title = "Minor allele frequency", x = "MAF", y = "SNPs") + theme_bw(),
        "qc_maf.pdf")

keep_snp <- snp_call >= min_snp_call_rate & !is.na(snp_maf) & snp_maf >= min_maf
message(sprintf("SNP filter: %d of %d SNPs retained", sum(keep_snp), length(keep_snp)))
if (sum(keep_snp) < 100) stop("Fewer than 100 SNPs left; relax min_snp_call_rate / min_maf.")
dos <- dos[keep_snp, , drop = FALSE]

qc_samp <- data.frame(sample  = samples,
                      missing = colMeans(is.na(dos)),
                      het     = colMeans(dos == 1, na.rm = TRUE))
save_gg(ggplot(qc_samp, aes(missing)) + geom_histogram(bins = 30, fill = "seagreen", colour = "white") +
          geom_vline(xintercept = max_sample_missing, colour = "red", linetype = 2) +
          labs(title = "Per-sample missingness (after SNP filter)", x = "Fraction missing", y = "Samples") +
          theme_bw(), "qc_sample_missing.pdf")
save_gg(ggplot(qc_samp, aes(missing, het)) + geom_point(alpha = 0.7, size = 2) +
          labs(title = "Sample heterozygosity vs missingness", x = "Fraction missing", y = "Observed heterozygosity") +
          theme_bw(), "qc_het_vs_missing.pdf")
write.csv(qc_samp, outpath("sample_qc.csv"), row.names = FALSE)

keep_samp <- qc_samp$missing <= max_sample_missing
if (any(!keep_samp)) message("Dropping samples: ", paste(samples[!keep_samp], collapse = ", "))
dos     <- dos[, keep_samp, drop = FALSE]
samples <- samples[keep_samp]
message(sprintf("Analysing %d samples x %d SNPs", ncol(dos), nrow(dos)))

# ---- 5. PAIRWISE IBS SIMILARITY ---------------------------------------------
# For each pair, per SNP: IBS = 1 - |g_i - g_j| / 2, averaged over SNPs where
# both samples have a call. Computed with matrix products in SNP blocks.
ibs_similarity <- function(dos, block_size) {
  n <- ncol(dos)
  ibs0 <- ibs1 <- shared <- matrix(0, n, n)
  starts <- seq(1, nrow(dos), by = block_size)
  for (s in starts) {
    idx <- s:min(s + block_size - 1, nrow(dos))
    X   <- t(dos[idx, , drop = FALSE])           # samples x SNPs
    I0  <- (X == 0) * 1; I0[is.na(I0)] <- 0
    I1  <- (X == 1) * 1; I1[is.na(I1)] <- 0
    I2  <- (X == 2) * 1; I2[is.na(I2)] <- 0
    M   <- I0 + I1 + I2
    a   <- tcrossprod(I0, I2); ibs0 <- ibs0 + a + t(a)   # 0 vs 2
    b   <- tcrossprod(I1, I0 + I2); ibs1 <- ibs1 + b + t(b) # het vs hom
    shared <- shared + tcrossprod(M)
  }
  sim <- 1 - (2 * ibs0 + ibs1) / (2 * shared)
  sim[shared == 0] <- NA
  list(sim = sim, shared = shared)
}

res <- ibs_similarity(dos, block_size)
S <- res$sim; shared <- res$shared
dimnames(S) <- dimnames(shared) <- list(samples, samples)

if (anyNA(S)) {
  warning("Some pairs share no called SNPs; their distance is set to the maximum observed.")
}
D <- 1 - S
D[is.na(D)] <- max(D, na.rm = TRUE)
diag(D) <- 0

write.csv(round(S, 5),      outpath("ibs_similarity_matrix.csv"))
write.csv(round(D, 5),      outpath("ibs_distance_matrix.csv"))
write.csv(shared,           outpath("shared_snps_matrix.csv"))

# ---- 6. MOST SIMILAR PAIRS ---------------------------------------------------
ut <- which(upper.tri(S), arr.ind = TRUE)
pairs <- data.frame(sample1    = samples[ut[, 1]],
                    sample2    = samples[ut[, 2]],
                    ibs        = S[ut],
                    shared_snps = shared[ut])
pairs <- pairs[order(-pairs$ibs), ]
write.csv(pairs, outpath("pairwise_similarity_ranked.csv"), row.names = FALSE)

dups <- pairs[!is.na(pairs$ibs) & pairs$ibs >= dup_threshold, ]
write.csv(dups, outpath("possible_duplicates.csv"), row.names = FALSE)
message(sprintf("%d pairs have IBS >= %.2f (possible duplicates/clones)", nrow(dups), dup_threshold))
message("Top 10 most similar pairs:"); print(head(pairs, 10), row.names = FALSE)

# ---- 7. PLOTS ----------------------------------------------------------------
# optional group annotation
annot <- NULL
groups <- NULL
if (!is.null(meta_file) && file.exists(meta_file)) {
  meta <- read.csv(meta_file, stringsAsFactors = FALSE)
  groups <- meta$group[match(samples, meta$sample)]
  annot  <- data.frame(group = factor(groups), row.names = samples)
}

# 7a. distribution of pairwise similarity
save_gg(ggplot(data.frame(ibs = pairs$ibs), aes(ibs)) +
          geom_histogram(bins = 60, fill = "mediumpurple", colour = "white", na.rm = TRUE) +
          geom_vline(xintercept = dup_threshold, colour = "red", linetype = 2) +
          labs(title = "Distribution of pairwise IBS similarity",
               subtitle = "Right-hand outliers = duplicates, clones or close relatives",
               x = "IBS similarity", y = "Sample pairs") + theme_bw(),
        "ibs_distribution.pdf")

# 7b. clustered heatmap
heat_cols <- hcl.colors(100, "YlGnBu", rev = TRUE)
fs <- if (length(samples) > 80) 5 else 8
hm_args <- list(mat = S, color = heat_cols,
                clustering_distance_rows = as.dist(D), clustering_distance_cols = as.dist(D),
                clustering_method = "average", annotation_col = annot, annotation_row = annot,
                fontsize_row = fs, fontsize_col = fs, main = "Pairwise IBS genotype similarity")
do.call(pheatmap, hm_args)                                  # show on screen
do.call(pheatmap, c(hm_args, list(filename = outpath("ibs_heatmap.pdf"), width = 11, height = 10)))

# 7c. dendrogram
hc <- hclust(as.dist(D), method = "average")
draw_dendro <- function() {
  plot(hc, cex = 0.5, hang = -1, xlab = "", sub = "",
       main = "Hierarchical clustering (1 - IBS, average linkage)")
  abline(h = 1 - dup_threshold, col = "red", lty = 2)
}
draw_dendro()
pdf(outpath("ibs_dendrogram.pdf"), width = 16, height = 6); draw_dendro(); dev.off()

# 7d. PCoA / MDS of the distance matrix
mds <- cmdscale(as.dist(D), k = 4, eig = TRUE)
pos_eig <- mds$eig[mds$eig > 0]
var_exp <- 100 * mds$eig[1:4] / sum(pos_eig)
mds_df <- data.frame(sample = samples, PC1 = mds$points[, 1], PC2 = mds$points[, 2],
                     PC3 = mds$points[, 3], PC4 = mds$points[, 4])
if (!is.null(groups)) mds_df$group <- factor(groups)
write.csv(mds_df, outpath("pcoa_coordinates.csv"), row.names = FALSE)

p_mds <- ggplot(mds_df, aes(PC1, PC2, label = sample)) +
  { if (!is.null(groups)) geom_point(aes(colour = group), size = 3, alpha = 0.85)
    else geom_point(size = 3, alpha = 0.85, colour = "steelblue") } +
  geom_text(size = 2.5, vjust = -0.9, check_overlap = TRUE) +
  labs(title = "PCoA of IBS distance",
       x = sprintf("PCo1 (%.1f%%)", var_exp[1]), y = sprintf("PCo2 (%.1f%%)", var_exp[2])) +
  theme_bw()
save_gg(p_mds, "ibs_pcoa.pdf", w = 9, h = 7)

p_scree <- ggplot(data.frame(PCo = factor(1:4), var = var_exp), aes(PCo, var)) +
  geom_col(fill = "grey40") +
  labs(title = "Variance explained by first PCoA axes", x = "Axis", y = "% variance") + theme_bw()
save_gg(p_scree, "ibs_pcoa_scree.pdf", w = 5, h = 4)

# 7e. nearest-neighbour similarity per sample (flags isolates and duplicated samples)
S_nn <- S; diag(S_nn) <- NA
nn <- data.frame(sample = samples,
                 nearest = samples[apply(S_nn, 1, which.max)],
                 nn_ibs  = apply(S_nn, 1, max, na.rm = TRUE))
write.csv(nn, outpath("nearest_neighbour.csv"), row.names = FALSE)
save_gg(ggplot(nn, aes(nn_ibs)) + geom_histogram(bins = 40, fill = "tomato", colour = "white") +
          labs(title = "Similarity to each sample's closest match", x = "Highest IBS to any other sample", y = "Samples") +
          theme_bw(), "nearest_neighbour_ibs.pdf")

message("\nDone. Results written to: ", normalizePath(out_dir))
```