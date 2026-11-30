##########################################################################
## 12_Depth_robustness_core_set.R
##
## Reviewer #6: are the pathway-level differences of C. aerofaciens between
## monoculture and coculture (and with / without DCA) caused by differences in
## detection depth?
##
## Two versions of the pathway-level relative intensities are compared:
##   A  as in script 3: all protein groups of the species; each sample is
##      normalised to the summed intensity of ALL protein groups of the species
##   B  "core set": only protein groups detected in at least `min_detect`
##      replicates in BOTH groups of the comparison; each sample is
##      re-normalised to the summed intensity of this core set, so that exactly
##      the same proteins form the denominator in both conditions
## If the conclusions of A also hold in B, they do not depend on depth.
##
## Output (Results/12_Depth_robustness-<export_name>/):
##   depth_global_summary.csv     one row per comparison (numbers for the Methods)
##   depth_pathways_<comparison>.csv   pathway table: A vs B, detection fractions
##   depth_scatter_<comparison>.png    log2FC of A against B
## Base R only.
##########################################################################

#### Input -----------------------------------------------------------------
wd <- getwd()                 # or: wd <- 'C:/Users/wangyan/Desktop/R'
setwd(wd)

# merged protein group table used in script 3 (sample columns start at col 24)
input_file   <- "Data/Data_clean/1_Metaproteomic_Analysis_Protein_group_Functions_Taxa_Abundance-YW_RedoVan4_edited.csv"
# KEGG KO database used in script 3 (needs the columns "KO" and "KO_Pathway")
ko_file      <- "Data/2021-10-15_KO_Data_base-microbiome.csv"
species      <- "Collinsella_aerofaciens_DSM_3979"
sample_start <- 24

# comparisons: name = c(group 1, group 2); sample columns must be called
# <prefix><replicate number>, e.g. CA_control1 ... CA_control5
comparisons <- list(
  mono_vs_co_noDCA = c("CA_control", "Co_control"),
  mono_vs_co_DCA   = c("CA_DCA",     "Co_DCA"),
  DCA_in_mono      = c("CA_control", "CA_DCA"),
  DCA_in_co        = c("Co_control", "Co_DCA")
)

# the input table has one row per MEMBER PROTEIN of each protein group (rows per group =
# Number_of_Proteins, identical abundances). TRUE keeps one row per protein group.
deduplicate  <- TRUE

min_detect   <- 3        # detected (>0) in at least this many replicates per group
pathway_file <- NULL     # optional: text file, one pathway name per line
# (e.g. the pathways shown in Fig 4); NULL = all pathways
export_name  <- "CA"          # a suffix _dedup is added when deduplicate = TRUE
pseudo       <- 0.001    # added to the means (in % of species intensity) for log2FC
alpha        <- 0.05

#### Read data --------------------------------------------------------------
raw <- read.delim(input_file, sep = ",", stringsAsFactors = FALSE)
raw <- raw[raw$Species == species, ]
if (nrow(raw) == 0) stop("No protein groups found for species: ", species)
if (deduplicate) raw <- raw[!duplicated(raw$Protein_group_number), ]
cat("Rows used:", nrow(raw), "(deduplicate =", deduplicate, ")\n")

sample_data <- raw[, sample_start:ncol(raw)]
sample_data[] <- lapply(sample_data, as.numeric)
sample_data[is.na(sample_data)] <- 0          # as in script 3

ko <- read.delim(ko_file, header = TRUE, sep = ",", stringsAsFactors = FALSE)
ko[] <- lapply(ko, function(x) gsub("^\\s+|\\s+$", "", x))
if (!all(c("KO", "KO_Pathway") %in% names(ko)))
  stop("The KO database needs the columns 'KO' and 'KO_Pathway'")
ko_map <- unique(ko[, c("KO", "KO_Pathway")])

pg_ko <- raw$KO_Function
pathways <- sort(unique(ko_map$KO_Pathway[ko_map$KO %in% pg_ko]))
if (!is.null(pathway_file)) {
  keep <- trimws(readLines(pathway_file, warn = FALSE))
  pathways <- intersect(pathways, keep)
}
members <- lapply(pathways, function(p) which(pg_ko %in% ko_map$KO[ko_map$KO_Pathway == p]))
names(members) <- pathways

cols_of <- function(prefix) {
  cc <- grep(paste0("^", prefix, "[0-9]+$"), colnames(sample_data), value = TRUE)
  if (length(cc) == 0) stop("No sample columns found for prefix: ", prefix)
  cc
}

pathway_sums <- function(rel) {                # pathways x samples (% of intensity)
  t(vapply(members, function(i) colSums(rel[i, , drop = FALSE]),
           numeric(ncol(rel))))
}

rel_all <- sweep(sample_data, 2, colSums(sample_data), "/") * 100   # version A

#### Output folders ----------------------------------------------------------
out_dir <- file.path("Results", paste0("12_Depth_robustness-", export_name, if (deduplicate) "_dedup" else ""))
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

#### Go through the comparisons ----------------------------------------------
global <- list()

for (cmp in names(comparisons)) {
  g1 <- cols_of(comparisons[[cmp]][1]); g2 <- cols_of(comparisons[[cmp]][2])
  sub  <- sample_data[, c(g1, g2)]
  det1 <- rowSums(sample_data[, g1, drop = FALSE] > 0) >= min_detect
  det2 <- rowSums(sample_data[, g2, drop = FALSE] > 0) >= min_detect
  core <- det1 & det2
  
  # version A: all protein groups
  A <- pathway_sums(rel_all[, c(g1, g2)])
  # version B: core set, re-normalised to the summed core intensity
  subC <- sub; subC[!core, ] <- 0
  relB <- sweep(subC, 2, colSums(subC), "/") * 100
  B <- pathway_sums(relB)
  
  stats <- function(M) {
    m1 <- rowMeans(M[, g1, drop = FALSE]); m2 <- rowMeans(M[, g2, drop = FALSE])
    p <- vapply(seq_len(nrow(M)), function(i)
      suppressWarnings(wilcox.test(M[i, g1], M[i, g2], exact = FALSE)$p.value), numeric(1))
    data.frame(mean1 = m1, mean2 = m2, log2FC = log2((m2 + pseudo) / (m1 + pseudo)),
               p = p, p_adj = p.adjust(p, method = "BH"))
  }
  sA <- stats(A); sB <- stats(B)
  
  res <- data.frame(
    Pathway        = pathways,
    n_protein_groups = vapply(members, length, 1L),
    n_in_core      = vapply(members, function(i) sum(core[i]), 1L),
    stringsAsFactors = FALSE)
  res$frac_in_core <- round(res$n_in_core / pmax(res$n_protein_groups, 1), 3)
  res$A_mean_g1 <- sA$mean1; res$A_mean_g2 <- sA$mean2
  res$A_log2FC <- sA$log2FC; res$A_p_adj <- sA$p_adj
  res$B_mean_g1 <- sB$mean1; res$B_mean_g2 <- sB$mean2
  res$B_log2FC <- sB$log2FC; res$B_p_adj <- sB$p_adj
  sigA <- !is.na(res$A_p_adj) & res$A_p_adj <= alpha
  sigB <- !is.na(res$B_p_adj) & res$B_p_adj <= alpha
  res$status <- ifelse(sigA & sigB, "significant in both",
                       ifelse(sigA, "significant only with all protein groups (A)",
                              ifelse(sigB, "significant only in core set (B)", "not significant")))
  res$direction_changes <- sign(res$A_log2FC) != sign(res$B_log2FC) &
    abs(res$A_log2FC) > 0.1 & abs(res$B_log2FC) > 0.1
  res <- res[order(res$A_p_adj), ]
  write.csv(res, file.path(out_dir, paste0("depth_pathways_", cmp, ".csv")), row.names = FALSE)
  
  # scatter: log2FC with all protein groups (A) vs core set (B)
  png(file.path(out_dir, paste0("depth_scatter_", cmp, ".png")), width = 1000, height = 1000, res = 150)
  colr <- ifelse(res$status == "significant in both", "firebrick",
                 ifelse(res$status == "not significant", "grey60", "darkorange"))
  rng <- range(c(res$A_log2FC, res$B_log2FC), na.rm = TRUE)
  plot(res$A_log2FC, res$B_log2FC, pch = 19, col = colr, xlim = rng, ylim = rng,
       xlab = "log2FC, all protein groups (A)", ylab = "log2FC, core set (B)",
       main = paste0(cmp, " (", species, ")"))
  abline(0, 1, lty = 2); abline(h = 0, v = 0, col = "grey80")
  legend("topleft", bty = "n", pch = 19, cex = 0.8,
         col = c("firebrick", "darkorange", "grey60"),
         legend = c("significant in both", "significant in only one", "not significant"))
  dev.off()
  
  # numbers for the Methods / supplement
  lfc_pg <- log2(rowMeans(sub[core, g2, drop = FALSE]) / rowMeans(sub[core, g1, drop = FALSE]))
  global[[cmp]] <- data.frame(
    comparison = cmp, group1 = comparisons[[cmp]][1], group2 = comparisons[[cmp]][2],
    detected_g1 = sum(det1), detected_g2 = sum(det2), core_set = sum(core),
    pct_intensity_g1_not_in_g2 = round(100 * mean(colSums(sub[det1 & !det2, g1, drop = FALSE])) /
                                         mean(colSums(sub[, g1, drop = FALSE])), 2),
    pct_intensity_g2_not_in_g1 = round(100 * mean(colSums(sub[det2 & !det1, g2, drop = FALSE])) /
                                         mean(colSums(sub[, g2, drop = FALSE])), 2),
    median_log2FC_core_protein_groups = round(median(lfc_pg), 3),
    pathways_tested = nrow(res),
    significant_A = sum(sigA), significant_B = sum(sigB), significant_both = sum(sigA & sigB),
    spearman_log2FC_A_vs_B = round(cor(res$A_log2FC, res$B_log2FC, method = "spearman",
                                       use = "complete.obs"), 3),
    direction_changes = sum(res$direction_changes, na.rm = TRUE))
}

global <- do.call(rbind, global)
write.csv(global, file.path(out_dir, "depth_global_summary.csv"), row.names = FALSE)
print(t(global))
cat("\nResults written to", out_dir, "\n")
cat("Note: with n = 5 per group the smallest possible Wilcoxon p-value is 0.0079, so after\n",
    "BH correction only pathways that separate the groups completely can be significant;\n",
    "compare the log2FC (A vs B, Spearman, direction changes) as well as the counts.\n")