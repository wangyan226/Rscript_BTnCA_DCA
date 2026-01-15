library(ggplot2)
library(tidyr)
library(dplyr)
library(reshape2)
library(doBy)
library(dunn.test)
library(ggpubr)
library(stringr)
library(rstatix)
#######################
export_name <- as.character("BT_transporter_pdx")

#### create directories
dir.create(path=paste(getwd(),"/","Results/Cofactor_",export_name,"/",sep=""))
results_file1 <- paste(getwd(),"/","Results/Cofactor_",export_name,"/",sep="")

Raw <- read.delim('Data/Cofactor/BT_transporter_pdx.txt', header = TRUE, sep="\t")
IDs = as.character(Raw $From)

Lib <- read.delim ('Data/Data_clean/1_Metaproteomic_Analysis_Protein_group_Functions_Taxa_Abundance-YW_RedoVan4_edited.csv', header = TRUE, sep=",",stringsAsFactors=FALSE)


###########################
###Subset the library with only the proteins interested
target = subset(Lib,Lib$Master_protein %in% IDs)



##############################
#############################
##############################
###Match the Relative intensity by KO
raw_KO_mapping_data <- read.delim("Data/2021-10-15_KO_Data_base-microbiome.csv",
                                  header = TRUE,sep=",")
raw_data = target

raw_sample_groups <- read.delim("Data/Data_clean/Sample_groups.csv", sep=",", stringsAsFactors = FALSE)

#### Format sample groups
Sample_groups <- raw_sample_groups
colnames(Sample_groups) <- c("Sample","Group")  

######################
##### Plot parameters
######################

# Background colour for plot
Background_colour <- "whitesmoke"

# plot export dimensions (in cm)
plot_width <- 24
plot_height <- 16


##########################################################################
## Calculate protein group numbers per sample
protein_group_count <- apply(raw_data[,24:ncol(raw_data)],2,function(x) sum(x > 0, na.rm = TRUE))
protein_group_summed_intensity <- colSums(raw_data[,24:ncol(raw_data)], na.rm=TRUE)
Sample_info <- as.data.frame((cbind(colnames(raw_data)[24:ncol(raw_data)],protein_group_count,protein_group_summed_intensity)))
colnames(Sample_info) <- c("Sample","Protein_group_count","Summed_intensity")
Sample_info$ID <- 1:nrow(Sample_info)
colnames(raw_sample_groups) <- c("Sample","Group")
Sample_group_info <- merge(raw_sample_groups,Sample_info, by="Sample", all.y=TRUE)
Sample_group_info$Protein_group_count <- as.numeric(Sample_group_info$Protein_group_count)
Sample_group_info$Summed_intensity <- as.numeric(Sample_group_info$Summed_intensity)
Sample_group_info <- Sample_group_info[order(Sample_group_info$ID),]
rownames(Sample_group_info) <- 1:nrow(Sample_group_info)

#Remove mashine unfriendly characters from names
punct <- "[]\\?!\"\'#$%&(){}+*/:;,._`|~\\[<=>@\\^-]"


#### Get all experimental KOs

#### Main roles
raw_KO_mapping_data <- as.data.frame(apply(raw_KO_mapping_data,2,function(x)gsub("^\\s+|\\s+$", "", x)), stringsAsFactors = FALSE)
DB_unique_main_roles <- sort(unique(raw_KO_mapping_data$KO_Main_role))
DB_unique_sub_roles <- sort(unique(raw_KO_mapping_data$KO_Sub_role))


#### Patways count KOs
Pathway_KO_count <- as.data.frame(table(raw_KO_mapping_data$KO_Pathway), stringsAsFactors = FALSE)
colnames(Pathway_KO_count) <- c("Pathway","DB_KO_count")
Pathway_KO_count_exp <- merge(raw_KO_mapping_data[,c(2,7)],unique(raw_data[,c(3,3)]), by.x="KO", by.y="KO_Function", all.x=TRUE)
Pathway_KO_count_exp <- Pathway_KO_count_exp%>% filter(!is.na(KO_Function.1))
Pathway_KO_count_exp <- as.data.frame(table(Pathway_KO_count_exp$KO_Pathway), stringsAsFactors = FALSE)
colnames(Pathway_KO_count_exp) <- c("Pathway","Exp_KO_count")

#### Protein_groups Per pathway
Pathway_prot_group_count <- as.data.frame(table(raw_data[,3]), stringsAsFactors = FALSE)
colnames(Pathway_prot_group_count) <- c("KO","Exp_PG_count")
Pathway_prot_group_count_exp <- merge(raw_KO_mapping_data[,c(2,7)],Pathway_prot_group_count, by="KO", all.x=TRUE)
Pathway_prot_group_count_exp <- Pathway_prot_group_count_exp %>% filter(!is.na(Exp_PG_count))
DB_unique_pathways <- sort(unique(Pathway_prot_group_count_exp$KO_Pathway))

#### for loop through all pathways to get protein group count
Pathway_prot_group_count_exp2 <- xtabs(Exp_PG_count ~ KO_Pathway, Pathway_prot_group_count_exp)
Pathway_prot_group_count_exp3 <- as.data.frame(cbind(names(Pathway_prot_group_count_exp2),Pathway_prot_group_count_exp2), stringsAsFactors = FALSE)
rownames(Pathway_prot_group_count_exp3) <- 1:nrow(Pathway_prot_group_count_exp3)
colnames(Pathway_prot_group_count_exp3) <- c("Pathway","Exp_protein_group_count")
Pathway_prot_group_count_exp3$Exp_protein_group_count <- as.numeric(Pathway_prot_group_count_exp3$Exp_protein_group_count)


#####
Pathway_coverage <- merge(Pathway_KO_count, Pathway_KO_count_exp, by= "Pathway", all.x=TRUE)
Pathway_coverage <- merge(Pathway_coverage, Pathway_prot_group_count_exp3, by= "Pathway", all.x=TRUE)
Pathway_coverage <- Pathway_coverage %>% filter(!is.na(Exp_KO_count))
Pathway_coverage$KO_Coverage <- 100 * Pathway_coverage$Exp_KO_count/ Pathway_coverage$DB_KO_count


#### Get the abundance data
sample_data <- raw_data[,24:ncol(raw_data)]
sample_data[is.na(sample_data)] <- 0

#### Relative abundance
sample_data_abundance <- sample_data
sample_data_rel_abundance <- sample_data
# loop through columns
for(i in 1:ncol(sample_data_rel_abundance)){
  sample_data_rel_abundance[,i] <- 100 * sample_data_rel_abundance[,i] / sum(sample_data_rel_abundance[,i], na.rm = TRUE)
}

#### Count
sample_data_count <- sample_data
sample_data_count <- sample_data_count %>% mutate_if(is.numeric, ~1 * (. != 0))

#### Relative abundance Protein group data
PG_rel_abundance <- as.data.frame(cbind(raw_data[,1:23],sample_data_rel_abundance), stringsAsFactors = FALSE)
colnames(PG_rel_abundance)[3] <- "KO"

#### Get unique KOs
KO_data <- raw_data[,3:5]
KO_data <- unique(subset(KO_data, KO_Function != "Unknown"))
KO_data <- KO_data[order(KO_data$KO_Function),]
rownames(KO_data) <- 1:nrow(KO_data)


KO_IDs <- c(KO_data$KO_Function)

KO_rel_abundance <-as.data.frame(cbind(KO_data,data.frame(matrix(ncol = ncol(sample_data), nrow = nrow(KO_data)))), stringsAsFactors= FALSE)
colnames(KO_rel_abundance)[4:ncol(KO_rel_abundance)] <- colnames(sample_data)
KO_abundance <- KO_rel_abundance
KO_count <- KO_rel_abundance

KO_sample_data_abundance <- as.data.frame(cbind(raw_data[,3],sample_data_abundance), stringsAsFactors= FALSE)
KO_sample_data_rel_abundance <- as.data.frame(cbind(raw_data[,3],sample_data_rel_abundance), stringsAsFactors= FALSE)
KO_sample_data_count <- as.data.frame(cbind(raw_data[,3],sample_data_count), stringsAsFactors= FALSE)
colnames(KO_sample_data_abundance)[1] <-"KO"
colnames(KO_sample_data_rel_abundance)[1] <-"KO"
colnames(KO_sample_data_count)[1] <-"KO"


#### Go through each KO 
for(i in 1:length(KO_IDs)){
  KO_i   <- KO_IDs[i]
  KO_abundance[i,4:ncol(KO_abundance)] <- colSums(subset(KO_sample_data_abundance, KO== KO_i)[,2:ncol(KO_sample_data_abundance)])
  KO_rel_abundance[i,4:ncol(KO_rel_abundance)] <- colSums(subset(KO_sample_data_rel_abundance, KO== KO_i)[,2:ncol(KO_sample_data_abundance)])
  KO_count[i,4:ncol(KO_count)] <- colSums(subset(KO_sample_data_count, KO== KO_i)[,2:ncol(KO_sample_data_count)])
}

colnames(KO_abundance)[1] <- "KO"
colnames(KO_rel_abundance)[1] <- "KO"
colnames(KO_count)[1] <- "KO"



#################################
############### Pathway analysis

#### Filter pathways for max number of protein groups and max coverage
Ptw_filtered <- Pathway_coverage
filterd_ptw <- c(unique(Ptw_filtered[,1]))

KO_mapping_data <- raw_KO_mapping_data[raw_KO_mapping_data$KO_Pathway %in% filterd_ptw, ]
KO_mapping_data <- KO_mapping_data[,c(2,5,6,7)]
rownames(KO_mapping_data) <- 1:nrow(KO_mapping_data)

#### Add abundance & count data to pathway 
Ptw_KO_rel_abundance <- merge(KO_mapping_data, KO_rel_abundance, by="KO", all.y=TRUE)
Ptw_PG_rel_abundance <- merge(KO_mapping_data, PG_rel_abundance, by="KO", all.y=TRUE)
Ptw_KO_abundance <- merge(KO_mapping_data, KO_abundance, by="KO", all.y=TRUE)
Ptw_PG_abundance <- merge(KO_mapping_data, raw_data, by.x ="KO", by.y = "KO_Function", all.y=TRUE)
Ptw_KO_count <- merge(KO_mapping_data, KO_count, by ="KO", all.y=TRUE)


### Merge UniprotID 

Ptw_KO_rel_intensity = merge(Ptw_KO_rel_abundance, target[,c(1,3)], by.x = "KO", by.y = "KO_Function" )

#### Write results
  write.csv(Ptw_KO_rel_intensity, file.path(results_file1 , paste(export_name,"-KO-rel_intensities",".csv", sep="")), row.names=F)


  
###Apply statistic analysis
  
#### Get wide data; transpose, add group data and order 
  Protein_list = unique(Ptw_KO_rel_intensity$Master_protein)
  rel_intensity = Ptw_KO_rel_intensity[,-c(1:6)]
  rel_intensity = rel_intensity[!duplicated(rel_intensity),]
  
  
  rel_intensity_wide <- data.frame(t(rel_intensity))
  colnames(rel_intensity_wide) = rel_intensity_wide["Master_protein",]
  rel_intensity_wide$Sample = rownames(rel_intensity_wide)
  rel_intensity_wide = merge(rel_intensity_wide,Sample_groups, by = "Sample" )
  x =ncol(rel_intensity_wide)
  rel_intensity_wide = cbind(rel_intensity_wide[,c(1,x)],rel_intensity_wide[,c(2:(x-1))])
  
  ######### Data conversion:
  #########
  ### For Value if zero change to NA value (boolean: TRUE or FALSE)
  zero_to_NA <- TRUE
  
  ### For Value if NA change to 0 value (boolean: TRUE or FALSE)
  NA_to_zero <- TRUE
  
  ######### Statistics:
  #########
  
  ### Type of multi group statistics used either anova (normal-distributed data)
  # or Kruskal-Wallis (rank)
  # (String: "anova" or "kruskal_wallis")
  Group_stat_test <- "kruskal_wallis"
  
  
  ### P-value correction used for multi group statistics (String) 
  # p_correction_type either none = "none", 
  # Benjamini-Hochberg "BH", 
  # Others: "hochberg", "bonferroni", "holm","hommel", "BY", "fdr"
  multi_p_adjustment_method  <- "BH"
  
  ### P-value correction used for posthoc pairwise test (String)
  # p_correction_type either none = "none", 
  # Benjamini-Hochberg "BH", 
  # Others: "hochberg", "bonferroni", "holm","hommel", "BY", "fdr"
  # generally only needed by > 20 comparisons i.e. > 6 sample groups
  posthoc_p_adjustment_method <- "none"
  
  
  #########################################################################
  #########################################################################
  #### Default
  
  #### Default export name
  ####
  if(exists("export_name") == FALSE){export_name <- ""}
  
  #### Default data parameters:
  ####
  if(exists("zero_to_NA") == FALSE){zero_to_NA <- FALSE}
  if(exists("NA_to_zero") == FALSE){NA_to_zero <- FALSE}
  if("zero_to_NA" == TRUE){NA_to_zero <- FALSE}
  
  #### Default Statistics parameters
  ####
  if(exists("Group_stat_test") == FALSE){stat <- "anova"}
  if(exists("Posthoc_test")== FALSE){anova_posthoc_test <- "tukey"}
  if(exists("multi_p_adjustment_method") == FALSE){multi_p_adjustment_method <- "none"}
  if(exists("posthoc_p_adjustment_method") == FALSE){p_adjustment_method <- "none"}
  
  
  ############################################################################
  ############################################################################
  
  # Prepare raw data and true analyte names
   raw_data_1 <- rel_intensity_wide
  for (i  in 3:ncol(raw_data_1)){
    raw_data_1[,i] <- as.numeric(raw_data_1[,i])
  }
  
  colnames(raw_data_1) [1:2]<- c("Sample","Group")
  
  # True analyte names (to counter mashine unfriendly strings)
  True_analyte_names <- t(data.frame(lapply(raw_data[1,3:ncol(raw_data)], as.character), stringsAsFactors=FALSE))
  True_analyte_names <- data.frame(cbind(rownames(True_analyte_names),True_analyte_names[,1]), stringsAsFactors=FALSE)
  rownames(True_analyte_names) <- 1:nrow(True_analyte_names)
  colnames(True_analyte_names) <- c("Analyte", "Analyte_name")
  
  #### Melt data from wide to long format
  data <- melt(raw_data_1, id=c("Sample","Group"))
  
  
  
  ##############################################################################
  #### Get mean values
  # Groups broken down by Location + Type
  cdata <- summaryBy(value ~ Group + variable, data= data, FUN=c(length,mean,sd))
  
  # Rename column Value.length to just N
  names(cdata)[names(cdata)=="value.length"] <- "N"
  
  # Calculate standard error of the mean
  cdata$Value.se <- cdata$value.sd / sqrt(cdata$N)
  cdata$Value.cv <- cdata$value.sd / cdata$value.mean 
  cdata <- as.data.frame(cdata)
  cdata  <- cdata[order(cdata[,2]),]
  
  # Rename columns and rows
  colnames(cdata) <- c("Group","Analyte","N","Mean","SD","SEM","CV")
  rownames(cdata) <- 1:nrow(cdata)
  
  ##################################################################################
  
  ##################################################################################
  ##### Kruskal-Wallis GROUP STATISTICS
  
  ##### Prepare data
  
  ### Analyte result
  Analyte_list <- c()
  
  ### Group results
  Group_list <- unique(data$Group)
  Group_list <- sort(Group_list)
  Group_pairings <- c()
  
  ### Get Group pairings
  for(i in 1:(length(Group_list)-1)){
    Group_1 <- Group_list[i]
    for(n in (i+1): length(Group_list)){
      Group_2 <- Group_list[n]
      Group_pairings_n <- paste(Group_1," - ",Group_2, sep="") 
      Group_pairings <- c(Group_pairings, Group_pairings_n)
    }
  }
  
  posthoc_results <- as.data.frame( Group_pairings, stringsAsFactors = FALSE)
  colnames(posthoc_results) <- "Groups compared"
  
  
  ### Group statistics results
  Group_results <- data.frame(Analyte=character(),
                              P_value=numeric(),
                              Chi_squared=numeric(),
                              Degrees_of_freedom=numeric())
  
  
  ### Get all analytes
  Analyte_data <-as.vector(unique(data$variable))
  
  
  for(i in 1:length(Analyte_data)){
    data_i <- subset(data, variable == Analyte_data[i])
    stat_results <- kruskal.test(value ~ Group, data = data_i)
    
    stat_results$parameter
    
    F_result <- stat_results[["statistic"]][["Kruskal-Wallis chi-squared"]]
    P_result <- stat_results[["p.value"]]
    Degrees_of_freedom <- stat_results[["parameter"]][["df"]]
    
    Group_result_i <- c(Analyte_data[i], P_result, F_result,Degrees_of_freedom )
    
    # add to Group results
    Group_results[i,] <- Group_result_i
    
    
    ### Posthoc Dunn test
    posthoc <- dunn.test(data_i$value, data_i$Group, method = posthoc_p_adjustment_method)
    comp_vec <- as.vector(as.character(posthoc$comparisons))
    
    # Posthoc
    posthoc_results_raw <- as.vector(posthoc$P.adjust)
    
    
    # Add group pairs and posthoc p-values together
    posthoc_results_i <- as.data.frame(cbind(comp_vec,posthoc_results_raw))
    posthoc_results_i$comp_vec <- as.character(posthoc_results_i$comp_vec)
    colnames(posthoc_results_i) <- c("Groups compared", Analyte_data[i])
    
    ## add to posthoc results
    posthoc_results <- merge(posthoc_results,posthoc_results_i, by="Groups compared", all = TRUE)
    
  }
  
  posthoc_results_2 <- as.data.frame(cbind(Analyte_data,t(posthoc_results[,2:ncol(posthoc_results)])))
  colnames(posthoc_results_2) <- c("Analyte",posthoc_results[,1])
  rownames(posthoc_results_2) <- 1:nrow(posthoc_results_2)
  
  ###### Calculate adjusted p-values for group comparissons
  P_adjusted <- p.adjust(Group_results$P_value, method = multi_p_adjustment_method)
  Group_results_2 <- as.data.frame(cbind(P_adjusted,Group_results), stringsAsFactors = FALSE)
  
  ###### Combine results together
  results <- merge(Group_results_2, posthoc_results_2, by="Analyte", all.x= TRUE)
  results[,2:ncol(results)] <- lapply(results[,2:ncol(results)],as.numeric)
  
  #### Export results
  write.csv(cdata,file=file.path(paste(results_file1,"/Data_summary-",export_name,".csv",sep="")),row.names=FALSE)
  write.csv(results,file=file.path(paste(results_file1,"/Kruskal-Wallis_statistics-",export_name,".csv",sep="")),row.names=FALSE)
  
  
  
###Visualize each of the protein
  Data_summary <- cdata
  statistics <- results
  
  
  Fig= c()

  for (i in 1:length( Protein_list)) {
    a = Protein_list[i]
    Fig = cbind(rel_intensity_wide[,c(1:2)],rel_intensity_wide[,a])
    Fig$Group2 = str_split(Fig$Group, "_", n = Inf, simplify = TRUE)
    Fig$Species = Fig$Group2[,1]
    Fig$Treatment = Fig$Group2[,2]
    Fig$Relative_Intensity = Fig$`rel_intensity_wide[, a]`

 
#    Fig$Group = factor(Fig$Group, levels = c("Bt_control","Bt_DCA","Ca_control","Ca_DCA","Co_control","Co_DCA" ))  
#    Fig$Group = factor(Fig$Group, levels = c("Ca_control","Ca_DCA","Co_control","Co_DCA" ))  
    Fig$Group = factor(Fig$Group, levels = c("Bt_control","Bt_DCA","Co_control","Co_DCA" ))  
    
    
    
    Fig_plot = Fig %>% drop_na(c(Group,Relative_Intensity))
    Fig_plot$Relative_Intensity = as.numeric(Fig_plot$Relative_Intensity)
  
  p = ggboxplot(data = Fig_plot, x = "Group", y = "Relative_Intensity", fill = "Species",
                palette = c("#00AFBB", "#E7B800")) + geom_point() + ggtitle(a)
  p
  
  
  
  
  stat.test <- Fig_plot %>% t_test(Relative_Intensity ~ Group)
  stat.test
  
  # Bar plot
  stat.test <- stat.test %>% add_xy_position(fun = "mean_sd", x = "Group")
  p + stat_pvalue_manual(stat.test, label = "p.adj.signif", tip.length = 0.01)
  
  #######################
  Export_name = a
  plot_width = 26
  plot_height = 18
  ggsave(filename= paste(results_file1,"Box_ptw_withP_",Export_name,".pdf",sep=""), width = plot_width ,height = plot_height ,units = c("cm"))
  ggsave(filename= paste(results_file1,"Box_ptw_withP_",Export_name,".png",sep=""), width = plot_width ,height = plot_height ,units = c("cm"))
  
    }
  
  
  