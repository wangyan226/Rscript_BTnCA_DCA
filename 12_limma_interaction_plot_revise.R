library(limma)
library(reshape2)
library(stringr)
library(ggplot2)
library(dplyr)

#######################
# Settings
#######################
export_name <- "2ANOVA_interact_significant_revise"
output_dir <- file.path(getwd(), "Results", paste0("12_", export_name))
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

fdr_cutoff <- 0.05
plot_width <- 16
plot_height <- 12.5

# CHANGED (new): pathways that did not reach the cutoff but are plotted as trends
# (KEGG IDs, 5 digits). They are marked "not significant; trend" in the plot and
# get the suffix _trend in the file name. Leave as c() to plot significant ones only.
extra_pathways_CA <- c("00770", "00250")   # pantothenate and CoA; Ala, Asp and Glu
extra_pathways_BT <- c()

#######################
# Load data
#######################
Raw_CA <- read.delim("Data/limma/KEGG_pathways-Revise-rel_intensities_CA.csv", header = TRUE, sep = ",")
Raw_BT <- read.delim("Data/limma/KEGG_pathways-Revise-rel_intensities_BT.csv", header = TRUE, sep = ",")

#######################
# Prepare data
#######################
prepare_data <- function(raw_data, protein_label) {
  long_data <- reshape2::melt(raw_data, id = "Pathway", value.name = "Value", variable.name = "Sample")
  long_data$Group <- str_sub(long_data$Sample, 1, -2)
  long_data$Proteins <- protein_label
  long_data$Species <- str_extract(long_data$Group, "^[^_]+")
  long_data$Treat <- str_extract(long_data$Group, "(?<=_).*")
  long_data$log2 <- log2(long_data$Value + 1)
  long_data
}

CA_l <- prepare_data(Raw_CA, "C. aero")
BT_l <- prepare_data(Raw_BT, "B. theta")

#######################
# Function: fit interaction model
#######################
run_limma_interaction <- function(long_data) {
  mat <- long_data %>%
    select(Pathway, Sample, Value) %>%
    distinct()
  
  wide_data <- reshape(
    mat,
    idvar = "Pathway",
    timevar = "Sample",
    direction = "wide"
  )
  
  rownames(wide_data) <- wide_data$Pathway
  expr <- as.matrix(wide_data[, -1, drop = FALSE])
  colnames(expr) <- sub("^Value\\.", "", colnames(expr))
  expr <- log2(expr + 1)
  
  sample_meta <- long_data %>%
    select(Sample, Species, Treat) %>%
    distinct() %>%
    arrange(match(Sample, colnames(expr)))
  
  # CHANGED: explicit factor levels, so that the reference levels (monoculture,
  # control) and therefore the sign of the interaction do not depend on the
  # sort order of the computer's locale
  mono_label <- setdiff(unique(sample_meta$Species), "Co")
  sample_meta$culture <- factor(sample_meta$Species, levels = c(mono_label, "Co"))
  sample_meta$DCA <- factor(sample_meta$Treat, levels = c("control", "DCA"))
  
  design <- model.matrix(~ culture * DCA, data = sample_meta)
  fit <- eBayes(lmFit(expr, design))
  
  coef_name <- "cultureCo:DCADCA"
  if (!coef_name %in% colnames(design)) {
    stop(
      "Interaction coefficient '", coef_name, "' not found. Available coefficients: ",
      paste(colnames(design), collapse = ", ")
    )
  }
  
  result <- topTable(fit, coef = coef_name, number = Inf, adjust.method = "fdr")
  result$Pathway <- rownames(result)
  result
}

#######################
# Fit models and identify significant pathways
#######################
results_CA <- run_limma_interaction(CA_l)
results_BT <- run_limma_interaction(BT_l)

sig_CA <- results_CA %>% filter(adj.P.Val < fdr_cutoff)
sig_BT <- results_BT %>% filter(adj.P.Val < fdr_cutoff)

write.csv(results_CA, file.path(output_dir, "Limma_interaction_CA_all.csv"), row.names = FALSE)
write.csv(results_BT, file.path(output_dir, "Limma_interaction_BT_all.csv"), row.names = FALSE)
write.csv(sig_CA, file.path(output_dir, "Limma_interaction_CA_significant.csv"), row.names = FALSE)
write.csv(sig_BT, file.path(output_dir, "Limma_interaction_BT_significant.csv"), row.names = FALSE)

# CHANGED (new): significant pathways plus the chosen trend pathways
select_for_plot <- function(results, extra_ids) {
  results %>%
    filter(adj.P.Val < fdr_cutoff | str_extract(Pathway, "^[0-9]{5}") %in% extra_ids) %>%
    arrange(adj.P.Val)
}
plot_CA <- select_for_plot(results_CA, extra_pathways_CA)
plot_BT <- select_for_plot(results_BT, extra_pathways_BT)

#######################
# Summarise expression for interaction plots
#######################
summarise_pathway <- function(long_data, pathway) {
  long_data %>%
    filter(Pathway == pathway) %>%
    group_by(Species, Treat) %>%
    summarise(
      mean_expr = mean(log2, na.rm = TRUE),
      se = sd(log2, na.rm = TRUE) / sqrt(sum(!is.na(log2))),
      n = sum(!is.na(log2)),
      .groups = "drop"
    ) %>%
    mutate(
      Species = recode(
        Species,
        "CA" = "C. aero",
        "BT" = "B. theta",
        "Co" = ifelse(unique(long_data$Proteins) == "C. aero", "C. aero in co-culture", "B. theta in co-culture")
      ),
      Treat = ifelse(Treat == "control", "Control", Treat),
      Treat = factor(Treat, levels = sort(unique(Treat)))
    )
}

#######################
# Plot and export all selected pathways
#######################
plot_selected <- function(plot_results, long_data, species_prefix, colors) {
  if (nrow(plot_results) == 0) {
    message("No pathways to plot for ", species_prefix)
    return(invisible(NULL))
  }
  
  for (k in seq_len(nrow(plot_results))) {
    pathway <- plot_results$Pathway[k]
    adj_p   <- plot_results$adj.P.Val[k]
    lfc     <- plot_results$logFC[k]
    is_trend <- adj_p >= fdr_cutoff
    
    p_text <- ifelse(adj_p < 0.001, "< 0.001", sprintf("= %.3f", adj_p))
    subtitle_text <- sprintf("Interaction log2FC = %.2f, adjusted p %s%s", lfc, p_text,
                             ifelse(is_trend, " (not significant; trend)", ""))
    
    plot_data <- summarise_pathway(long_data, pathway)
    
    pathway_label <- str_extract(pathway, "(?<= ).*")
    
    if (is.na(pathway_label)) pathway_label <- pathway
    
    # Shorten the long pathway title for plotting
    pathway_label <- ifelse(
      pathway_label == "Alanine, aspartate and glutamate metabolism",
      "Ala, Asp and Glu metabolism",
      pathway_label
    )
    
    if (is.na(pathway_label)) pathway_label <- pathway
    file_label <- str_replace_all(pathway_label, "[^a-zA-Z0-9]+", "_")
    file_label <- str_remove(file_label, "_$")
    if (is_trend) file_label <- paste0(file_label, "_trend")
    
    p <- ggplot(plot_data, aes(x = Treat, y = mean_expr, group = Species, color = Species, shape = Species)) +
      geom_line(linewidth = 1.2) +
      geom_point(size = 4) +
      geom_errorbar(aes(ymin = mean_expr - se, ymax = mean_expr + se), width = 0.1, linewidth = 1.0) +
      labs(title = pathway_label, subtitle = subtitle_text,
           y = "Mean log2(relative intensity + 1)", x = NULL) +
      theme_minimal() +
      scale_color_manual(values = colors) +
      theme(
        text = element_text(size = 18),
        plot.title = element_text(face = "bold", margin = margin(b = 5)),
        plot.subtitle = element_text(size = 12, margin = margin(b = 15)),
        axis.text = element_text(size = 18),
        axis.title = element_text(size = 18),
        axis.title.y = element_text(margin = margin(r = 12)),
        legend.title = element_blank(),
        legend.position = "none"
      )
    
    ggsave(
      file.path(output_dir, paste0(species_prefix, "_", file_label, ".pdf")),
      plot = p, width = plot_width, height = plot_height, units = "cm"
    )
    ggsave(
      file.path(output_dir, paste0(species_prefix, "_", file_label, ".png")),
      plot = p, width = plot_width, height = plot_height, units = "cm", dpi = 300
    )
  }
}

plot_selected(
  plot_CA, CA_l, "CA",
  c("C. aero" = "#0000C0", "C. aero in co-culture" = "#6495ED")
)

plot_selected(
  plot_BT, BT_l, "BT",
  c("B. theta" = "#FF7F00", "B. theta in co-culture" = "#FFCC66")
)

message("Finished. Results saved to: ", output_dir)