## ---------------------------------------------------------------------------
## shared_peptides_check.R
## How many peptides could belong to either species?
##
## Part A (in silico): tryptic peptides shared between the two proteomes, and
##        whether the peptides of selected proteins (e.g. PdxS/PdxT) occur in
##        the other proteome.
## Part B (observed): peptide groups identified in BOTH Proteome Discoverer
##        searches (BT search and CA search), as a share of all peptide groups
##        and of all PSMs. Contaminant groups (cRAP, searched in both runs) are
##        removed first. Intensities are NOT used: the usual PD peptide export
##        contains only row-scaled abundances (every row averages 100), which
##        cannot be summed meaningfully.
##
## Base R only (readxl is needed only if you export to .xlsx).
## Edit the settings block, then run:  Rscript shared_peptides_check.R
## ---------------------------------------------------------------------------

## ---- Settings -------------------------------------------------------------
fasta_BT  <- "Data/BT.fasta"                 # B. thetaiotaomicron database used in PD
fasta_CA  <- "Data/CA.fasta"                 # C. aerofaciens database used in PD
pep_BT    <- "Data/Data_unclean/20240805_YW_RedoVan4_BT_PeptideGroups.txt"     # PD export "Peptide Groups", BT search
pep_CA    <- "Data/Data_unclean/20240805_YW_RedoVan4_CA_PeptideGroups.txt"     # PD export "Peptide Groups", CA search
# (tab-delimited text, or .xlsx)

check_accessions <- c("A4E822", "A4E823")  # proteins to check (PdxS, PdxT)

max_missed <- 2; min_len <- 6; max_len <- 144   # as in the SEQUEST HT settings
treat_I_equal_L <- TRUE     # I and L have identical mass and cannot be told apart
## ---------------------------------------------------------------------------

norm_seq <- function(x) {
  x <- toupper(gsub("[^A-Za-z]", "", x))
  if (treat_I_equal_L) x <- gsub("I", "L", x, fixed = TRUE)
  x
}

read_fasta <- function(path) {
  l <- readLines(path, warn = FALSE)
  h <- grep("^>", l)
  ids <- sub("^>", "", l[h]); ids <- sub("[ \t].*$", "", ids)
  ids <- ifelse(grepl("\\|", ids), vapply(strsplit(ids, "\\|"),
                                          function(p) p[min(2, length(p))], ""), ids)
  ends <- c(h[-1] - 1, length(l))
  seqs <- mapply(function(a, b) paste(l[(a + 1):b], collapse = ""), h, ends)
  seqs <- gsub("[^A-Za-z]", "", seqs)
  data.frame(protein = ids, seq = toupper(seqs), stringsAsFactors = FALSE)
}

digest <- function(s) {                      # trypsin: after K/R, not before P
  sites <- gregexpr("[KR](?!P)", s, perl = TRUE)[[1]]
  sites <- if (sites[1] == -1) integer(0) else as.integer(sites)
  st <- c(1L, sites + 1L); en <- c(sites, nchar(s))
  ok <- st <= en; st <- st[ok]; en <- en[ok]
  n <- length(st); out <- character(0)
  for (k in 0:max_missed) {
    if (n - k < 1) break
    i <- seq_len(n - k)
    out <- c(out, substring(s, st[i], en[i + k]))
  }
  unique(out[nchar(out) >= min_len & nchar(out) <= max_len])
}

digest_db <- function(fa) {
  res <- lapply(seq_len(nrow(fa)), function(i) {
    p <- digest(fa$seq[i])
    if (length(p)) data.frame(peptide = norm_seq(p), protein = fa$protein[i],
                              stringsAsFactors = FALSE)
  })
  unique(do.call(rbind, res))
}

read_any <- function(path) {
  if (grepl("\\.xlsx?$", path, ignore.case = TRUE)) {
    if (!requireNamespace("readxl", quietly = TRUE))
      stop("Please install.packages('readxl') or export as tab-delimited text.")
    as.data.frame(readxl::read_excel(path))
  } else read.delim(path, check.names = FALSE, stringsAsFactors = FALSE,
                    quote = "\"", comment.char = "")
}

read_peptides <- function(path) {
  d <- read_any(path)
  if ("Sequence" %in% names(d)) {
    sq <- d[["Sequence"]]
  } else if ("Annotated Sequence" %in% names(d)) {
    sq <- sub("^\\[[^]]*\\]\\.", "", d[["Annotated Sequence"]])
    sq <- sub("\\.\\[[^]]*\\]$", "", sq)
  } else stop("No 'Sequence' or 'Annotated Sequence' column in ", path,
              " - is this the Peptide Groups export?")
  contam <- if ("Contaminant" %in% names(d))
    as.character(d[["Contaminant"]]) %in% c("TRUE", "True", "true") else rep(FALSE, nrow(d))
  psm <- if ("Number of PSMs" %in% names(d))
    suppressWarnings(as.numeric(d[["Number of PSMs"]])) else rep(NA_real_, nrow(d))
  list(seq = norm_seq(sq)[!contam], psm = psm[!contam], n_contam = sum(contam))
}

## ---- Part A: in silico ----------------------------------------------------
cat("\n=== Part A: tryptic peptides shared between the two proteomes ===\n")
dBT <- digest_db(read_fasta(fasta_BT)); dCA <- digest_db(read_fasta(fasta_CA))
uBT <- unique(dBT$peptide); uCA <- unique(dCA$peptide)
sh  <- intersect(uBT, uCA)
cat(sprintf("Unique peptides (len %d-%d, <=%d missed cleavages, I=L: %s)\n",
            min_len, max_len, max_missed, treat_I_equal_L))
cat(sprintf("  BT: %d | CA: %d | shared: %d (%.2f%% of BT, %.2f%% of CA)\n",
            length(uBT), length(uCA), length(sh),
            100 * length(sh) / length(uBT), 100 * length(sh) / length(uCA)))

if (length(check_accessions)) {
  cat("\nPeptides of selected proteins that also occur in the other proteome:\n")
  rows <- list()
  for (acc in check_accessions) {
    for (db in c("BT", "CA")) {
      d <- if (db == "BT") dBT else dCA; other <- if (db == "BT") uCA else uBT
      p <- d$peptide[d$protein == acc]
      if (length(p)) rows[[length(rows) + 1]] <- data.frame(
        protein = acc, found_in = db, n_peptides = length(p),
        n_also_in_other_proteome = sum(p %in% other),
        shared_peptides = paste(p[p %in% other], collapse = ";"),
        stringsAsFactors = FALSE)
    }
    if (!any(c(acc %in% dBT$protein, acc %in% dCA$protein)))
      cat("  ", acc, ": accession not found in either FASTA\n")
  }
  if (length(rows)) { chk <- do.call(rbind, rows); print(chk[, 1:4], row.names = FALSE)
  write.csv(chk, "shared_check_selected_proteins.csv", row.names = FALSE) }
}

## ---- Part B: observed in both searches ------------------------------------
cat("\n=== Part B: peptide groups identified in both searches ===\n")
tBT <- read_peptides(pep_BT); tCA <- read_peptides(pep_CA)

summ <- function(t, other_seqs, label) {
  is_sh <- t$seq %in% other_seqs
  cat(sprintf("%s search: %d peptide groups (%d contaminant groups excluded)\n",
              label, length(t$seq), t$n_contam))
  cat(sprintf("  also identified in the other search: %d peptide groups (%.2f%%), %d distinct sequences\n",
              sum(is_sh), 100 * mean(is_sh), length(unique(t$seq[is_sh]))))
  if (!all(is.na(t$psm)))
    cat(sprintf("  PSMs of these peptide groups: %d of %d (%.2f%%)\n",
                sum(t$psm[is_sh], na.rm = TRUE), sum(t$psm, na.rm = TRUE),
                100 * sum(t$psm[is_sh], na.rm = TRUE) / sum(t$psm, na.rm = TRUE)))
}
summ(tBT, unique(tCA$seq), "BT")
summ(tCA, unique(tBT$seq), "CA")

both <- intersect(unique(tBT$seq), unique(tCA$seq))
agg <- function(t, f) vapply(both, function(p) f(t$seq == p, t), 0)
out <- data.frame(peptide = both, stringsAsFactors = FALSE)
out$BT_proteins <- vapply(both, function(p) paste(dBT$protein[dBT$peptide == p], collapse = ";"), "")
out$CA_proteins <- vapply(both, function(p) paste(dCA$protein[dCA$peptide == p], collapse = ";"), "")
out$BT_peptide_groups <- agg(tBT, function(i, t) sum(i))
out$CA_peptide_groups <- agg(tCA, function(i, t) sum(i))
out$BT_PSMs <- agg(tBT, function(i, t) sum(t$psm[i], na.rm = TRUE))
out$CA_PSMs <- agg(tCA, function(i, t) sum(t$psm[i], na.rm = TRUE))
write.csv(out[order(-(out$BT_PSMs + out$CA_PSMs)), ], "shared_peptides_observed.csv", row.names = FALSE)
cat("\nWritten: shared_peptides_observed.csv",
    if (length(check_accessions)) ", shared_check_selected_proteins.csv", "\n")
cat("Peptides with an empty protein column in both species are not in either FASTA\n",
    "(check them: they may be contaminants that were not flagged).\n")