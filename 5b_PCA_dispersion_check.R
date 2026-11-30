##########################################################################
## 5b_PCA_dispersion_check.R
##
## Companion to the PCA / PERMANOVA of script 5.
## PERMANOVA can be significant because the groups differ in LOCATION (centroid)
## or because they differ in DISPERSION (spread). betadisper() tests the
## dispersion on the same Bray-Curtis distances that were used in adonis2().
##
## Output (Results/5b_<Export_name>/):
##   dispersion_per_group.csv        mean distance to the group centroid
##   dispersion_per_sample.csv       distance of each sample to its centroid (outliers)
##   dispersion_pairwise.csv         pairwise permutation tests of dispersion (BH)
##   permanova_pairwise.csv          (optional) pairwise PERMANOVA (BH)
##   dispersion_boxplot.pdf / .png   distances to centroid per group
## Uses the same data preparation as script 5. Needs: vegan, ggplot2.
##########################################################################

if (!require(vegan))   install.packages("vegan");   library(vegan)
if (!require(ggplot2)) install.packages("ggplot2"); library(ggplot2)

#### Settings -----------------------------------------------------------------
# same input as script 5: first column Sample, second column Group, then one
# column per pathway / protein; first row = column names
input_file  <- "Data/Data_clean/KEGG_pathways-Revise-rel_intensities_CA_edited.csv"
Export_name <- "C. aero"
n_perm      <- 999
run_pairwise_permanova <- TRUE   # pairwise PERMANOVA between groups (optional)
# CHANGED (new): groups left out of the tests, e.g. the 0 h groups with n = 2 (two points
# are always equally far from their centroid, so dispersion cannot be tested, and a
# pairwise PERMANOVA with 5 vs 2 samples cannot reach p < 0.048). Example: c("Bt_0h")
exclude_groups <- c("Ca_0h","Bt_0h")
seed        <- 123

#### Data preparation (as in script 5) ----------------------------------------
raw_data <- read.delim(file = input_file, header = FALSE, sep = ",")
rawdata_2 <- raw_data
colnames(rawdata_2)[1:2] <- c("Sample", "Group")
colnames(rawdata_2)[3:ncol(rawdata_2)] <- as.character(1:(ncol(raw_data) - 2))
rawdata_3 <- rawdata_2[2:nrow(rawdata_2), ]
rawdata_3[, 3:ncol(rawdata_3)] <- lapply(rawdata_3[, 3:ncol(rawdata_3), drop = FALSE],
                                         function(x) as.numeric(as.character(x)))
rawdata <- rawdata_3
rownames(rawdata) <- seq_len(nrow(rawdata))
rawdata[is.na(rawdata)] <- 0
# CHANGED (new): leave out the chosen groups (e.g. 0 h) BEFORE the all-zero column filter,
# so that columns that are non-zero only in the excluded samples are removed as well
if (length(exclude_groups) > 0) rawdata <- rawdata[!rawdata$Group %in% exclude_groups, ]
# CHANGED: columns 1-2 (Sample, Group) are kept explicitly. In script 5 the logical
# vector from colSums() (length ncol - 2) is combined with seq_len(ncol) <= 2 (length
# ncol), which R recycles with a warning, so the all-zero filter is misaligned there.
keep_col <- c(TRUE, TRUE, colSums(rawdata[, 3:ncol(rawdata), drop = FALSE] != 0) != 0)
data <- rawdata[, keep_col, drop = FALSE]
colnames(data)[1:2] <- c("Sample", "Group")
data$Group <- factor(data$Group)

out_dir <- file.path("Results", paste0("5b_", Export_name))
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

#### Dispersion ---------------------------------------------------------------
X    <- data[, 3:ncol(data), drop = FALSE]
dist <- vegdist(X, method = "bray")            # same distance as adonis2() in script 5
bd   <- betadisper(dist, data$Group)           # distance of each sample to its group centroid

set.seed(seed)
perm <- permutest(bd, permutations = n_perm, pairwise = TRUE)
cat("\n=== Test of homogeneity of dispersion (betadisper, permutation test) ===\n")
print(perm$tab)

# CHANGED (new): distance of every sample to its group centroid (to identify outliers)
write.csv(data.frame(Sample = data$Sample, Group = data$Group, distance_to_centroid = bd$distances),
          file.path(out_dir, "dispersion_per_sample.csv"), row.names = FALSE)

disp <- data.frame(
  Group      = levels(data$Group),
  n          = as.vector(table(data$Group)),
  mean_dist_to_centroid = as.vector(tapply(bd$distances, data$Group, mean)),
  sd_dist_to_centroid   = as.vector(tapply(bd$distances, data$Group, sd)))
write.csv(disp, file.path(out_dir, "dispersion_per_group.csv"), row.names = FALSE)
cat("\n=== Mean distance to the group centroid ===\n"); print(disp, row.names = FALSE)

pw <- perm$pairwise$permuted                    # permutation p-values, one per pair
pw_tab <- data.frame(Comparison = names(pw), p = as.numeric(pw))
pw_tab$p_BH <- p.adjust(pw_tab$p, method = "BH")
write.csv(pw_tab, file.path(out_dir, "dispersion_pairwise.csv"), row.names = FALSE)
cat("\n=== Pairwise comparison of dispersion ===\n"); print(pw_tab, row.names = FALSE)
cat("Overall permutation test: F = ", round(perm$tab[1, "F"], 3),
    ", p = ", perm$tab[1, "Pr(>F)"], "\n", sep = "")

#### Optional: pairwise PERMANOVA ---------------------------------------------
if (run_pairwise_permanova) {
  grp <- levels(data$Group); pairs <- combn(grp, 2, simplify = FALSE)
  res <- do.call(rbind, lapply(pairs, function(pr) {
    sub <- data[data$Group %in% pr, ]
    sub$Group <- droplevels(sub$Group)
    set.seed(seed)
    a <- adonis2(sub[, 3:ncol(sub)] ~ Group, data = sub, method = "bray", permutations = n_perm)
    data.frame(Comparison = paste(pr, collapse = " vs "), n = nrow(sub),
               R2 = a$R2[1], F = a$F[1], p = a$`Pr(>F)`[1])
  }))
  res$p_BH <- p.adjust(res$p, method = "BH")
  write.csv(res, file.path(out_dir, "permanova_pairwise.csv"), row.names = FALSE)
  cat("\n=== Pairwise PERMANOVA (Bray-Curtis) ===\n"); print(res, row.names = FALSE)
  cat("Note: with 5 vs 5 samples there are only 126 distinct ways to split the samples into\n",
      "two groups of five, so the smallest possible p-value of a pairwise test is about\n",
      "0.008 (1/126), not 0.001. Report such p-values as exact values, not as p <= 0.001.\n")
}

#### Plot ---------------------------------------------------------------------
pd <- data.frame(Group = data$Group, distance = bd$distances)
g <- ggplot(pd, aes(Group, distance)) +
  geom_boxplot(outlier.shape = NA, fill = "grey90") +
  geom_jitter(width = 0.1, size = 2) +
  labs(x = NULL, y = "Distance to group centroid (Bray-Curtis)",
       title = paste0("Dispersion (", Export_name, ")")) +
  theme_bw() + theme(axis.text.x = element_text(angle = 30, hjust = 1))
ggsave(file.path(out_dir, "dispersion_boxplot.pdf"), g, width = 12, height = 9, units = "cm")
ggsave(file.path(out_dir, "dispersion_boxplot.png"), g, width = 12, height = 9, units = "cm", dpi = 300)
cat("\nResults written to", out_dir, "\n")