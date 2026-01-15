####### Set working directory change \ into /
#######
### e.g 'W:/Sven_Haange/1_Statics_course-Trier'
###
wd <- 'C:/Users/wangyan/Desktop/R'
setwd(wd)

##########Visulization
########## Set working directory change \ into /
##########Modified files to be loaded
#######
library(ggplot2)
library(tidyr)

Raw_fig <- read.delim('Data/Data_clean/Heatmap_paper.csv', header = FALSE, sep=",",stringsAsFactors=FALSE)

colnames(Raw_fig) = Raw_fig[1,]
Raw_fig = Raw_fig[-1,]
Raw_fig[,2:3] = as.numeric(unlist(Raw_fig[,2:3]))

Raw_fig$stars <- symnum(Raw_fig$P_adjust, 
                        symbols   = c("****","***","**","*",NA),
                        cutpoints = c(0,.0001,  .001,.01,.05, 1),
                        corr      = FALSE
)
#Raw_fig$Pair = gsub("-","/",Raw_fig$Pair)

###################################################
############Heatmap
Fig = Raw_fig
Fig$LogLabel = Fig$Log2FC
Fig$LogLabel[is.na(Fig$stars)] = NA

#Fig_sig = subset(Fig, Fig$P_adjust <= 0.05)
Fig_sig = Fig
Analyte_ploted = unique(Fig_sig$Analyte)
Fig_filtered = c()
for (i in 1:length(Analyte_ploted)) {
  Analyte_ploted_i = Analyte_ploted[i]
  Fig_filtered_i = subset(Fig, Fig$Analyte == Analyte_ploted_i)
  Fig_filtered = rbind(Fig_filtered,Fig_filtered_i)
}

Fig_filtered$Analyte = str_extract(Fig_filtered$Analyte, "(?<= ).*") #Take after 1st SPACE


Fig_filtered$Pair =factor(Fig_filtered$Pair, levels = c("Bt_mono_DCA/ctrl","Bt_co_DCA/ctrl", "Ca_mono_DCA/ctrl","Ca_co_DCA/ctrl"))
#Fig_filtered$Pair =factor(Fig_filtered$Pair, levels = c("Bt_co/mono_ctrl", "Bt_co/mono_DCA", "Ca_co/mono_ctrl", "Ca_co/mono_DCA"  ))



Fig_filtered_plot = Fig_filtered %>% drop_na(Pair)

#Add grey to NA pathways
all_pathways <- unique(Fig_filtered_plot$Analyte)
all_species <- unique(Fig_filtered_plot$Species)
all_axis <- unique(Fig_filtered_plot$X)
all_pair <- unique(Fig_filtered_plot$Pair[!is.na(Fig_filtered_plot$Pair)])

# Create a data frame with all possible Pathway-Species combinations
all_combinations <- expand_grid(
  Analyte = all_pathways,
#  Species = all_species,
  #  X = all_axis,
  Pair = all_pair
)

# Join the raw data to this complete grid.
# Missing combinations will automatically get NA in the 'Value' column.
Sum <- all_combinations %>%
  left_join(Fig_filtered_plot, by = c("Analyte", "Pair"))

# Apply the conditional filling using mutate and case_when
Sum_complete <- Sum %>%
  mutate(
    # Fill 'Species' column
    Species = case_when(
      Pair == "Bt_mono_DCA/ctrl" ~ "B. thetaiotaomicron",
      Pair == "Bt_co_DCA/ctrl" ~ "B. thetaiotaomicron",
      Pair == "Ca_mono_DCA/ctrl" ~ "C. aerofaciens",
      Pair == "Ca_co_DCA/ctrl"  ~ "C. aerofaciens",
      
      Pair == "Bt_co/mono_ctrl" ~ "B. thetaiotaomicron",
      Pair == "Bt_co/mono_DCA" ~ "B. thetaiotaomicron",
      Pair == "Ca_co/mono_ctrl" ~ "C. aerofaciens",
      Pair == "Ca_co/mono_DCA"  ~ "C. aerofaciens",
      
      TRUE ~ Species # Keep existing Species value if no condition matches
    ),
    # Fill 'X' column
    X = case_when(
      Pair == "Bt_mono_DCA/ctrl" ~ "Mono-culture",
      Pair == "Bt_co_DCA/ctrl" ~ "Co-culture",
      Pair == "Ca_mono_DCA/ctrl" ~ "Mono-culture",
      Pair == "Ca_co_DCA/ctrl"  ~ "Co-culture",
      
      Pair == "Bt_co/mono_ctrl" ~ "Control",
      Pair == "Bt_co/mono_DCA" ~ "DCA",
      Pair == "Ca_co/mono_ctrl" ~ "Control",
      Pair == "Ca_co/mono_DCA"  ~ "DCA",
      
      TRUE ~ X # Keep existing X value if no condition matches
    )
  )

#  Create a new column for labels based on Log2FC
Fig_filtered_plot_labeled <- Sum_complete %>%
  mutate(
    # Create a new column 'LogLabel' for the text on the tiles
    # If Log2FC is NA, set label to "NA" (or "No Data")
    LogLabel = ifelse(c(is.na(Log2FC) & (Pair %in% Fig_filtered$Pair) ), "NA", stars)
  )

Fig_filtered_plot_labeled$Text = ifelse(is.na(Fig_filtered_plot_labeled$Log2FC), "darkgrey", "black")
Fig_filtered_plot_labeled$X =factor(Fig_filtered_plot_labeled$X, levels = c("Mono-culture", "Co-culture"))
#Fig_filtered_plot_labeled$X =factor(Fig_filtered_plot_labeled$X, levels = c("Control", "DCA"))



desired_order <- sort(unique(Fig_filtered_plot_labeled$Analyte), decreasing = TRUE)
Fig_filtered_plot_labeled$Analyte <- factor(Fig_filtered_plot_labeled$Analyte, levels = desired_order)



p <- ggplot(Fig_filtered_plot_labeled, aes(X, Analyte, fill = Log2FC)) +
  geom_tile() +
  coord_fixed(ratio = 0.381) +
  # Use geom_text to add labels, mapping to the new 'LogLabel' column
  # You might want to remove 'stars' or combine them if they overlap
  geom_text(aes(label = LogLabel), size = 3, color = Fig_filtered_plot_labeled$Text) +
  # If you still want stars, you'll need to adjust their position or combine the labels
  # geom_text(aes(label = stars), size = 3, color = "darkgrey", vjust = -1) + # Example for stars shifted
  scale_fill_gradient2(low = "blue", mid = "white", high = "red", midpoint = 0,
                       na.value = "grey90", # This handles the color of NA tiles
                       limits = c(-1, 2),
                       name = "log2FC") +
  theme(text = element_text(size = 10),
        axis.text.x = element_text(
          # angle = 30, hjust = 1
        )) +
  labs(x = NULL, y = NULL) +
  facet_grid(cols = vars(Species)) # Use the corrected facet_grid

p


#######################
export_name <- as.character("Prac_DCA")

#### create directories
dir.create(path=paste(getwd(),"/","Results/6_",export_name,"/",sep=""))
results_file1 <- paste(getwd(),"/","Results/6_",export_name,"/",sep="")


Export_name = "Co"
#plot_width = 18
#plot_height = 12
ggsave(filename= paste(results_file1,"Heatmap_ptw_withP_",Export_name,".pdf",sep=""), width = plot_width ,height = plot_height ,units = c("cm"))
ggsave(filename= paste(results_file1,"Heatmap_ptw_withP_",Export_name,".png",sep=""), width = plot_width ,height = plot_height ,units = c("cm"))


