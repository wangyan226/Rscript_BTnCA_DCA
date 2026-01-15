if (!require("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install("limma")

library(limma)
library(reshape2)
library(stringr)
library(forcats)
library(scales)
library(ggplot2)
library(dplyr)
library(dvmisc)

#######################
Raw_CA <- read.delim('Data/limma/KEGG_pathways-Prac-intensities_CA_edited.csv', header = TRUE, sep=",")
Raw_BT <- read.delim('Data/limma/KEGG_pathways-Prac-intensities_BT_edited.csv', header = TRUE, sep=",")
Filter <- read.delim('Data/Data_clean/Heatmap_paper.csv', header = TRUE, sep=",")
Filter$Analyte = str_replace_all(Filter$Analyte, "\\.", " ")
Filter$Analyte <- str_extract(Filter$Analyte, "(?<= ).*")


CA_l = melt(Raw_CA, id = "Pathway", value.name = "Value", variable.name = "Sample")
BT_l = melt(Raw_BT, id = "Pathway", value.name = "Value", variable.name = "Sample")

CA_l$Group = str_sub(CA_l$Sample, 1, -2)
CA_l$Proteins = paste("C. aero")
CA_l$Species = str_extract(CA_l$Group, "^[^_]+")
CA_l$Treat = str_extract(CA_l$Group, "(?<=_).*")

BT_l$Group = str_sub(BT_l$Sample, 1, -2)
BT_l$Proteins = paste("B. theta")
BT_l$Species = str_extract(BT_l$Group, "^[^_]+") #Take before "_"
BT_l$Treat = str_extract(BT_l$Group, "(?<=_).*") #Take after "_"


CA_mat = Raw_CA[,-1]
rownames(CA_mat) = Raw_CA$Pathway
CA_log = log2(CA_mat+1)


anota_ca = CA_l[,c(2,4:ncol(CA_l))]
anota_ca = anota_ca[!duplicated(anota_ca$Sample), ]
samples_CA <- data.frame(
  sample = anota_ca$Sample,
  culture = anota_ca$Species,   # match order of columns
  DCA = anota_ca$Treat,
  stringsAsFactors = TRUE
)



design_ca <- model.matrix(~ culture * DCA, data = samples_CA)

fit_CA <- lmFit(CA_log, design_ca)
fit_CA <- eBayes(fit_CA)

results_CA <- topTable(fit_CA, coef = "cultureCo:DCADCA", number = Inf, adjust = "fdr")

Sum_CA = results_CA[,c(1,5)]
Sum_CA$Species = paste("C. aero")


BT_mat = Raw_BT[,-1]
rownames(BT_mat) = Raw_BT$Pathway
BT_log = log2(BT_mat+1)


anota_bt = BT_l[,c(2,4:ncol(BT_l))]
anota_bt = anota_bt[!duplicated(anota_bt$Sample), ]
samples_BT <- data.frame(
  sample = anota_bt$Sample,
  culture = anota_bt$Species,   # match order of columns
  DCA = anota_bt$Treat,
  stringsAsFactors = TRUE
)



design_bt <- model.matrix(~ culture * DCA, data = samples_BT)

fit_BT <- lmFit(BT_log, design_bt)
fit_BT <- eBayes(fit_BT)

results_BT <- topTable(fit_BT, coef = "cultureCo:DCADCA", number = Inf, adjust = "fdr")

Sum_BT = results_BT[,c(1,5)]
Sum_BT$Species = paste("B. theta")


Sum_CA$Pathway = rownames(Sum_CA)
Sum_CA$Pathway = str_extract(Sum_CA$Pathway, "(?<= ).*") #Take after 1st SPACE
Sum_BT$Pathway = rownames(Sum_BT)
Sum_BT$Pathway = str_extract(Sum_BT$Pathway, "(?<= ).*") #Take after 1st SPACE



Sum = rbind(Sum_BT,Sum_CA)
Sum$Pathway = str_replace_all(Sum$Pathway, "[^a-zA-Z0-9 ]", " ")  #Replace all the symbols with space


Sum$stars <- symnum(Sum$adj.P.Val, 
                          symbols   = c("****","***","**","*",NA),
                          cutpoints = c(0,.0001,  .001,.01,.05, 1),
                          corr      = FALSE
)

Sum_filter = Sum[Sum$Pathway %in% Filter$Analyte,]

#Add grey to NA pathways
all_pathways <- unique(Sum_filter$Pathway)
all_species <- unique(Sum_filter$Species)

# Create a data frame with all possible Pathway-Species combinations
all_combinations <- expand_grid(
  Pathway = all_pathways,
  Species = all_species
)

# Join the raw data to this complete grid.
# Missing combinations will automatically get NA in the 'Value' column.
Sum_filter = as.data.frame(Sum_filter)
all_combinations = as.data.frame(all_combinations)
Sum_complete <- all_combinations %>%
  left_join(Sum_filter, by = c("Pathway", "Species"))



###########Visualization
Fig_plot = Sum_complete
desired_order <- sort(unique(Fig_plot$Pathway), decreasing = TRUE)
Fig_plot$Pathway <- factor(Fig_plot$Pathway, levels = desired_order)
print(levels(Fig_plot$Order))



p <- ggplot(Fig_plot, aes(x = Species, y = Pathway, fill = logFC)) +
  geom_tile() +
  coord_fixed(ratio = 0.381) +
  # First geom_text for stars
  geom_text(aes(label = stars), size = 3, color = "black") + # Added color for clarity
  # Second geom_text for NA labels (CHECKING logFC, not 'Value')
  geom_text(aes(label = ifelse(is.na(logFC), "NA"," ")), # *** Use logFC for NA check and labeling ***
            color = "darkgrey", # Or "black", "white" depending on background contrast
            size = 4) +
  scale_fill_gradient2(low = "blue", mid = "white", high = "red", midpoint = 0,
                       na.value = "grey90",
                       limits = c(-0.5, 1.5), # Uncomment if you want fixed limits
                       name = "log2FC") +
  # Apply theme and labs directly to the 'p' object being built
  theme(
    text = element_text(size = 10),
    axis.text.x = element_text(size = 11.5), #,angle = 30, hjust = 1)
    axis.text.y = element_text(size = 11.5 #,angle = 30, hjust = 1)
 ) ) +
  labs(x = NULL, y = NULL)
p

#######################
export_name <- as.character("2ANOVA")

#### create directories
dir.create(path=paste(getwd(),"/","Results/11_",export_name,"/",sep=""))
results_file1 <- paste(getwd(),"/","Results/11_",export_name,"/",sep="")


Export_name = "DCA_Co"
# plot_width = 12
# plot_height = 16
ggsave(filename= paste(results_file1,"Heatmap_ptw_withP_",Export_name,".pdf",sep="")
       #, width = plot_width ,height = plot_height ,units = c("cm")
)
ggsave(filename= paste(results_file1,"Heatmap_ptw_withP_",Export_name,".png",sep="")
       #, width = plot_width ,height = plot_height ,units = c("cm")
)








