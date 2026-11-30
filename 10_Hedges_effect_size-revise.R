library(effectsize)
library(dplyr)
library(ggplot2)
library(reshape2)
library(stringr)
library(rstatix)
library(forcats)
library(scales)

#######################

Raw <- read.delim('Data/Metabolomics/AA_delta.csv', header = TRUE, sep=",")
Cluster = read.delim('Data/Metabolomics/AA_cluster.csv', header = TRUE, sep="\t", stringsAsFactors = FALSE)

#Raw$X = row.names(Raw)


raw_l = melt(Raw, id = "X", value.name = "Value", variable.name = "Sample")
raw_l$Sample <- gsub("X*", "" , raw_l[,"Sample"])
raw_l$Group = raw_l$Sample
raw_l$Group = str_replace_all(raw_l$Group, "[:digit:]+_", "")
raw_l$Group = str_replace_all(raw_l$Group, "_6h", "")
raw_l$Group <- as.character(raw_l$Group)

group_list = unique(raw_l$Group)
# #Effect of DCA
# comparison_pairs <- list(
#   c(group_list[1],group_list[2]),
#   c(group_list[3],group_list[4]),
#   c(group_list[5],group_list[6])
# )
#Effect of Coculture
comparison_pairs <- list(
 c(group_list[5],group_list[1]),
 c(group_list[5],group_list[3]),
 c(group_list[6],group_list[2]),
 c(group_list[6],group_list[4])
)


# Initialize results list
comp_data <- raw_l
AA_list = unique(comp_data$X)

# Loop over comparison pairs for hedges
results = c()
for (pair in comparison_pairs) {
  g1 <- pair[1]
  g2 <- pair[2]
  comp_label <- paste0( g1, "_vs_", g2)
  
  comp_data <- raw_l %>% 
    filter(Group %in% c(g1, g2)) %>%
    filter(!is.na(Value), !is.na(X), !is.na(Group))
  
  i = 1
  for (i in 1:length(AA_list)){
    results_i <- c()
    subset_i = subset(comp_data,comp_data$X == AA_list[i]) 
    AA_i = subset_i$X[1]
    comparison = comp_label
    hedges_g_i = tryCatch(
      hedges_g(subset_i$Value ~ subset_i$Group)$Hedges_g,
      error = function(e) NA
    )     
    
    results_i$AA = paste0(AA_i)
    results_i$Pair = paste0(comparison)
    results_i$Hedges = paste0(hedges_g_i)
    
    results = rbind(results, results_i)
  }
}


# Loop over comparison pairs for t-test
t_results = c()
for (pair in comparison_pairs) {
  g1 <- pair[1]
  g2 <- pair[2]
  comp_label <- paste0( g1, "_vs_", g2)
  
  comp_data <- raw_l %>% 
    filter(Group %in% c(g1, g2)) %>%
    filter(!is.na(Value), !is.na(X), !is.na(Group))
  
  i = 1
  for (i in 1:length(AA_list)){
    results_i <- c()
    subset_i = subset(comp_data,comp_data$X == AA_list[i]) 
    AA_i = subset_i$X[1]
    comparison = comp_label
    # CHANGED: Welch t-test (var.equal = FALSE) instead of Student's t-test
    stat.test_i <- subset_i %>% t_test(Value ~ Group, var.equal = FALSE)
    
    
    results_i$AA = paste0(AA_i)
    results_i$Pair = paste0(comparison)
    results_i$P = as.numeric(stat.test_i$p)
    
    t_results = rbind(t_results, results_i)
  }
}
t_results = as.data.frame(t_results)
t_results$P = as.numeric(t_results$P)
t_results$AA   <- as.character(unlist(t_results$AA))
t_results$Pair <- as.character(unlist(t_results$Pair))

# CHANGED (new): Benjamini-Hochberg correction across the amino acids within each
# comparison (one family per DCA contrast); stars are now based on the adjusted p-value
t_results$P_adj <- ave(t_results$P, t_results$Pair, FUN = function(p) p.adjust(p, method = "BH"))

t_results$stars <- symnum(t_results$P_adj, 
                          symbols   = c("****","***","**","*",NA),
                          cutpoints = c(0,.0001,  .001,.01,.05, 1),
                          corr      = FALSE
)



##merge the hedge's effective size and t-test
results <- as.data.frame(results, stringsAsFactors = FALSE)
results$AA     <- as.character(unlist(results$AA))
results$Pair   <- as.character(unlist(results$Pair))
results$Hedges <- as.character(unlist(results$Hedges))
Sum = merge(results,t_results, by = c("AA","Pair") )
Sum$AA = as.character(Sum$AA)
Sum_cluster = merge(Sum, Cluster, by = "AA",  all.x = TRUE)
Sum_cluster <- Sum_cluster[order(Sum_cluster$Num), ]



###########Visualization
Fig =c()

Fig = Sum_cluster
unique(Fig$Pair)
Fig$Pair[Fig$Pair == "BT_C_vs_BT_DCA"] = paste0("B. theta")
Fig$Pair[Fig$Pair == "CA_C_vs_CA_DCA"] = paste("C. aero")
Fig$Pair[Fig$Pair == "CO_C_vs_CO_DCA"] = paste("Co-culture")

Fig$Pair[Fig$Pair == "CO_C_vs_BT_C"] = paste("Co / Bt - DCA")
Fig$Pair[Fig$Pair == "CO_C_vs_CA_C"] = paste("Co / Ca - DCA")
Fig$Pair[Fig$Pair == "CO_DCA_vs_BT_DCA"] = paste("Co / Bt + DCA")
Fig$Pair[Fig$Pair == "CO_DCA_vs_CA_DCA"] = paste("Co / Ca + DCA")



Fig$Pair = as.character(Fig$Pair)
Fig$Hedges = as.numeric(Fig$Hedges)



Fig_plot = Fig
Fig_plot$Hedges = -Fig$Hedges

Fig_plot$AA <- fct_reorder(Fig_plot$AA, Fig_plot$Num, .desc = TRUE)
print(levels(Fig_plot$AA))

p = ggplot(Fig_plot, aes(Pair,AA, fill= Hedges)) +  geom_tile() + coord_fixed(ratio = 0.381) + geom_text(aes(label = stars), size = 3 #,vjust=2
)  + scale_fill_gradientn(colours = c("skyblue", "white",  "darkorange","red"),
                          values = rescale(c(-5, 0, 5, 15)),  # Focus detail on low to mid-high values
                          limits = c(-7, 17),
                          name = "Effect Size") 
p
#p + geom_text(aes(label = round(Fig_filtered$LogLabel,3)), size = 3,vjust=(-0.5)) 
p + theme(text = element_text(size=10)
          ,axis.text.x = element_text(angle = 30, hjust=1)
) + labs(x = NULL, y = NULL)

#######################
export_name <- as.character("AA_Hedges")

#### create directories
dir.create(path=paste(getwd(),"/","Results/10_",export_name,"/",sep=""))
results_file1 <- paste(getwd(),"/","Results/10_",export_name,"/",sep="")


# CHANGED (new): export the numbers behind the heatmap (Hedges g, raw and BH-adjusted p)
out_tab <- Sum_cluster
out_tab$stars <- as.character(out_tab$stars)
write.csv(out_tab, file = paste(results_file1, "AA_Hedges_Welch_BH_table-coculture.csv", sep = ""), row.names = FALSE)

Export_name = "AA_Hedges_coculture"
# plot_width = 12
# plot_height = 16
ggsave(filename= paste(results_file1,"Heatmap_ptw_withP_",Export_name,".pdf",sep="")
       #, width = plot_width ,height = plot_height ,units = c("cm")
)
ggsave(filename= paste(results_file1,"Heatmap_ptw_withP_",Export_name,".png",sep="")
       #, width = plot_width ,height = plot_height ,units = c("cm")
)