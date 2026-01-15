#if (!require("BiocManager", quietly = TRUE)) install.packages("BiocManager")
#BiocManager::install("limma")

library(limma)
library(reshape2)
library(stringr)
library(forcats)
library(scales)
library(ggplot2)
library(dplyr)

#######################
export_name <- as.character("2ANOVA_interact")

#### create directories
dir.create(path=paste(getwd(),"/","Results/12_",export_name,"/",sep=""))
results_file1 <- paste(getwd(),"/","Results/12_",export_name,"/",sep="")


###########Pathway to plot
feature = "Arg"


##########################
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


###############
Ptw = unique(str_subset(CA_l$Pathway, feature))
Ptw_plot = str_extract(Ptw, "(?<= ).*") #Take after " "
Ptw_plot = str_replace_all(Ptw_plot, "[^a-zA-Z0-9 ]", " ") 

CA_l$Value[396] = ave(CA_l$Value[c(284,312,340,368)])

CA_l$log2 = log2(CA_l$Value +1)
CA_ptw = subset(CA_l, Pathway == Ptw)

CA_summary <- CA_ptw %>%
  group_by(Proteins, Species,Treat) %>%
  summarise(
    mean_expr = mean(log2),
    se = sd(log2) / sqrt(n()),
    .groups = "drop"
  )

CA_summary$Treat[CA_summary$Treat == "control"] = "Control"
CA_summary$Species[CA_summary$Species == "CA"] = "C. aero"
CA_summary$Species[CA_summary$Species == "Co"] = "C. aero in co-culture"


BT_l$log2 = log2(BT_l$Value +1)
BT_ptw = subset(BT_l, Pathway == Ptw)

BT_summary <- BT_ptw %>%
  group_by(Proteins, Species,Treat) %>%
  summarise(
    mean_expr = mean(log2),
    se = sd(log2) / sqrt(n()),
    .groups = "drop"
  )
BT_summary$Treat[BT_summary$Treat == "control"] = "Control"
BT_summary$Species[BT_summary$Species == "BT"] = "B. theta"
BT_summary$Species[BT_summary$Species == "Co"] = "B. theta in co-culture"



#################ca
ggplot(CA_summary, aes(x = Treat, y = mean_expr, group = Species, color = Species, shape = Species)) +
  geom_line(size = 1.2) +
  geom_point(size = 4) +
  geom_errorbar(aes(ymin = mean_expr - se, ymax = mean_expr + se), width = 0.1, size = 1.2) +
  labs(
    title = paste(Ptw_plot),
    y = "Mean Expression (log2)", x = " "
  ) +
  theme_minimal() +
  scale_color_manual(values = c("C. aero" = "#0000C0", "C. aero in co-culture" = "#6495ED")) +
  theme(
    text = element_text(size = 18),
    plot.title = element_text(face = "bold"),
    axis.text = element_text(size = 18),
    axis.title = element_text(size = 18),
    axis.title.y = element_text(margin = margin(r = 12)),
    legend.title = element_blank(),
    legend.position = "none"
       )

Export_name = paste("CA_",Ptw_plot)
 plot_width = 17
 plot_height = 17
ggsave(filename= paste(results_file1,"Heatmap_ptw_withP_",Export_name,".pdf",sep="")
       , width = plot_width ,height = plot_height ,units = c("cm")
)
ggsave(filename= paste(results_file1,"Heatmap_ptw_withP_",Export_name,".png",sep="")
       , width = plot_width ,height = plot_height ,units = c("cm")
)








#################bt
ggplot(BT_summary, aes(x = Treat, y = mean_expr, group = Species, color = Species, shape = Species)) +
  geom_line(size = 1.2) +
  geom_point(size = 4) +
  geom_errorbar(aes(ymin = mean_expr - se, ymax = mean_expr + se), width = 0.1, size = 1.2) +
  labs(
    title = paste(Ptw_plot),
    y = "Mean Expression (log2)", x = " "
  ) +
  theme_minimal() +
  scale_color_manual(values = c("B. theta" = "#FF7F00", "B. theta in co-culture" = "#FFCC66")) +
  theme(
    text = element_text(size = 18),
    plot.title = element_text(face = "bold"),
    axis.text = element_text(size = 18),
    axis.title = element_text(size = 18),
    axis.title.y = element_text(margin = margin(r = 12)),
    legend.title = element_blank(),
    legend.position = "none"
  )

Export_name = paste("BT_",Ptw_plot)
 plot_width = 17
 plot_height = 17
ggsave(filename= paste(results_file1,"Heatmap_ptw_withP_",Export_name,".pdf",sep="")
       , width = plot_width ,height = plot_height ,units = c("cm")
)
ggsave(filename= paste(results_file1,"Heatmap_ptw_withP_",Export_name,".png",sep="")
       , width = plot_width ,height = plot_height ,units = c("cm")
)
