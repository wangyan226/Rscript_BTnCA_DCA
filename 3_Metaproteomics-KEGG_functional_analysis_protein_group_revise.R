##########################################################################
##########################################################################
##########################################################################
######
######    Metaproteomics: KEGG functional analysis
######                       of protein groups
######
#########################################################################
#########################################################################
#########################################################################

# Script uses Protein group taxa function abundance result file
# from previous script ("2_Metaproteomics") and analyses each functions
# for abundance (Intensity, relative intensity, number of protein groups 
# and relative number of protein groups).
# Data can be filtered for specific taxa (one or multiple) at a chosen taxa level
# KEGG Pathways reported with minimum number of protein goups and coverage
# set as a parameter
# For each Pathway detailed list of KO as well as protein groups assigned.
# KEGG main roles and sub roles analysed
# Figures draw for subroles  and number and summed intesities of samples.

#####################
##### R-Packages
#####################
if(require(gplots)==FALSE){install.packages('gplots')}
if(require(ggplot2)==FALSE){install.packages('ggplot2')}
if(require(dplyr)==FALSE){install.packages('dplyr')}
if(require(miscTools)==FALSE){install.packages('miscTools')}
if(require(vegan)==FALSE){install.packages('vegan')}
if(require(data.table)==FALSE){install.packages('data.table')}
if(require(doBy)==FALSE){install.packages('doBy')}

require(gplots)
require(ggplot2)
require(dplyr)
require(miscTools)
require(vegan)
require(data.table)
require(doBy)
require(reshape2)
require(RColorBrewer)

#####################
##### Input data
#####################

#### Set working directory /
wd <- 'Y:/Home/wangyan/Cloud/Research/~1. Manuscript/202407_RedoVan4_YW/R'
setwd(wd)
working_directory <- getwd()

#### Protein group result file from earlier script with function, taxa and abundance
# e.g. "2_Metaproteomic_Analysis_Protein_group_Functions_Taxa_Abundance-XXX.csv"
raw_data <- read.delim("Data/Data_clean/1_Metaproteomic_Analysis_Protein_group_Functions_Taxa_Abundance-YW_RedoVan4_edited.csv", 
                       sep=",", stringsAsFactors = FALSE)

#### CHANGED (new): the table has one row per MEMBER PROTEIN of each protein group
#### (rows per group = Number_of_Proteins; abundance and KO identical within a group).
#### Keep one row per protein group so that every group is counted once.
raw_data <- raw_data[!duplicated(raw_data$Protein_group_number), ]

#### KEGG Data base
# 1st col Index number (just a running number)
# 2nd col KO
# 3rd col Gene
# 4th col Description
# 5th col KEGG Main role
# 5th col KEGG sub role
# 6th col KEGG pathway
raw_KO_mapping_data <- read.delim("Data/2021-10-15_KO_Data_base-microbiome.csv",
                                  header = TRUE,sep=",")


#### Sample groups 
# 1st col Sample names (same as for raw_data !!!),
# 2nd col Group names
raw_sample_groups <- read.delim("Data/Data_clean/Sample_groups.csv", sep=",", stringsAsFactors = FALSE)


######################
#### Settings
######################

#### export name
Export_name <- "Revise"

##################### 
#### Taxa filter
#####################

#### Should taxa be filterd (Boolean)
filter_for_taxa <- TRUE

####  Filter level (string)
# input: ("Superkingdom","Phylum",
# "Class","Order","Family",
# "Genus","Species")
Taxa_level <- "Species"
#Taxa_level <- "Superkingdom"

#### Taxa to be used for analysis
# all relative analysis will be based 
# on only protein groups from chosen taxa
# input taxa name or vector of taxa names 
# (have to on the same taxa level as chosen above)
# e.g. Taxa_picked <- "Escherichia_coli" or 
# Taxa_picked <- c("Escherichia_coli","Bacillus_subtiles)
 Taxa_picked <- "Bacteroides_thetaiotaomicron"
# Taxa_picked <- "Collinsella_aerofaciens_DSM_3979"
#Taxa_picked <- "Bacteria"

######################
### Parameters for 
### Functional analyis
######################

#### Minimum number of protein groups in pathway (numeric)
min_number_protein_groups <- 5

#### Minimum percentage of pathway coverage (numeric: 0-100)
min_pathway_coverage <- 15

######################
##### Plot parameters
######################

# Background colour for plot
Background_colour <- "whitesmoke"

# plot export dimensions (in cm)
plot_width <- 24
plot_height <- 16

##########################################################################
##########################################################################
##########################################################################

###### Default settings

#### obtain missing values
if(missing(min_number_protein_groups)){min_number_protein_groups <- 5} 
if(missing(min_pathway_coverage)){min_pathway_coverage <- 15}


##########################################################################
##########################################################################
##########################################################################

#### Format sample groups
Sample_groups <- raw_sample_groups
colnames(Sample_groups) <- c("Sample","Group")

###### filter data for taxa
if( filter_for_taxa == TRUE){
  if(Taxa_level == "Superkingdom"){
    raw_data <- subset(raw_data, Superkingdom == Taxa_picked)
  }
  if(Taxa_level == "Phylum"){
    raw_data <- subset(raw_data, Phylum == Taxa_picked)
  }
  if(Taxa_level == "Class"){
    raw_data <- subset(raw_data, Class == Taxa_picked)
  }
  if(Taxa_level == "Order"){
    raw_data <- subset(raw_data, Order == Taxa_picked)
  }
  if(Taxa_level == "Family"){
    raw_data <- subset(raw_data, Family == Taxa_picked)
  }
  if(Taxa_level == "Genus"){
    raw_data <- subset(raw_data, Genus == Taxa_picked)
  }
  if(Taxa_level == "Species"){
    raw_data <- subset(raw_data, Species == Taxa_picked)
  }
}  ### End of Taxa filter loop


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


#### create directories
dir.create(path=paste(getwd(),"/Results/3_KEGG_Pathway-",Export_name,"-",Taxa_picked,"/",sep=""))
results_file1 <- paste(getwd(),"/Results/3_KEGG_Pathway-",Export_name,"-",Taxa_picked,"/",sep="")

dir.create(path=paste(results_file1,"Intensity/",sep=""))
dir.create(path=paste(results_file1,"Relative_intensity/",sep=""))
dir.create(path=paste(results_file1,"Absolute_numbers/",sep=""))
dir.create(path=paste(results_file1,"Relative_numbers/",sep=""))
dir.create(path=paste(results_file1,"Summary_of_protein_groups_per_pathway/",sep=""))


results_file2 <- paste(results_file1,"Intensity/",sep="")
results_file3 <- paste(results_file1,"Relative_intensity/",sep="")
results_file4 <- paste(results_file1,"Absolute_numbers/",sep="")
results_file5 <- paste(results_file1,"Relative_numbers/",sep="")
results_file6 <- paste(results_file1,"Summary_of_protein_groups_per_pathway/",sep="")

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
# CHANGED: the second filter now starts from the result of the first one
# (before, it started again from Pathway_coverage, so the minimum number of
# protein groups was never applied)
Ptw_filtered <- subset(Pathway_coverage, Exp_protein_group_count >= min_number_protein_groups)
Ptw_filtered <- subset(Ptw_filtered, KO_Coverage >= min_pathway_coverage)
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


#### Prepare result files
Ptw_rel_abundance <-as.data.frame(cbind(Ptw_filtered, data.frame(matrix(ncol = ncol(sample_data), nrow = nrow(Ptw_filtered)))), stringsAsFactors= FALSE)
colnames(Ptw_rel_abundance)[6:ncol(Ptw_rel_abundance)] <- colnames(sample_data)
Ptw_abundance <- Ptw_rel_abundance
Ptw_count <- Ptw_rel_abundance

Ptw_ID <- c(Ptw_rel_abundance$Pathway)

#### Go through each pathway

for(i in 1:length(filterd_ptw)){
  #### Pathway to analyse
  Ptw_i   <- filterd_ptw[i]
  
  #### mashine friendly pathway name
  Ptw_name_i <- gsub(punct,"_",Ptw_i)
  Ptw_name_i <- gsub("\\s","_",Ptw_name_i)
  
  #### all pathway info
  Ptw_abundance[i,6:ncol(Ptw_abundance)] <- colSums(subset(Ptw_KO_abundance, KO_Pathway== Ptw_i)[,7:ncol(Ptw_KO_abundance)])
  Ptw_rel_abundance[i,6:ncol(Ptw_rel_abundance)] <- colSums(subset(Ptw_KO_rel_abundance, KO_Pathway== Ptw_i)[,7:ncol(Ptw_KO_rel_abundance)])
  Ptw_count[i,6:ncol(Ptw_count)] <- colSums(subset(Ptw_KO_count, KO_Pathway== Ptw_i)[,7:ncol(Ptw_KO_count)])
  
  #### Get for analysed pathway rel abundance data
  Ptw_KO_rel_abundance_i <- subset(Ptw_KO_rel_abundance, KO_Pathway == Ptw_i)
  Ptw_KO_rel_abundance_i <- Ptw_KO_rel_abundance_i[,c(1,5:ncol(Ptw_KO_rel_abundance_i))]
  rownames(Ptw_KO_rel_abundance_i) <- 1:nrow(Ptw_KO_rel_abundance_i)
  
  KO_names_i <- paste(Ptw_KO_rel_abundance_i$KO,Ptw_KO_rel_abundance_i$Discription, sep ="-")
  
  #### Get wide data; transpose, add group data and order 
  Ptw_KO_rel_abundance_wide_i <- as.data.frame(cbind(colnames(Ptw_KO_rel_abundance_i)[4:ncol(Ptw_KO_rel_abundance_i)],
                                                     t(Ptw_KO_rel_abundance_i[,4:ncol(Ptw_KO_rel_abundance_i)])), stringsAsFactors = FALSE)
  
  colnames(Ptw_KO_rel_abundance_wide_i) <- c("Sample",KO_names_i)
  Ptw_KO_rel_abundance_wide_i <-  as.data.frame(cbind(c(1:nrow(Ptw_KO_rel_abundance_wide_i)),Ptw_KO_rel_abundance_wide_i), stringsAsFactors = FALSE)
  colnames( Ptw_KO_rel_abundance_wide_i)[1] <- "Rank"
  Ptw_KO_rel_abundance_wide_i <- merge(Sample_groups,Ptw_KO_rel_abundance_wide_i, by="Sample")
  Ptw_KO_rel_abundance_wide_i <-Ptw_KO_rel_abundance_wide_i[order(Ptw_KO_rel_abundance_wide_i[,3]),]
  rownames(Ptw_KO_rel_abundance_wide_i) <- 1:nrow(Ptw_KO_rel_abundance_wide_i)
  Ptw_KO_rel_abundance_wide_i <- Ptw_KO_rel_abundance_wide_i[,-3]
  
  
  #### Protein group data
  Ptw_PG_rel_abundance_i <- subset(Ptw_PG_rel_abundance, KO_Pathway == Ptw_i)
  Ptw_PG_rel_abundance_i <- Ptw_PG_rel_abundance_i[,c(1,5:ncol(Ptw_PG_rel_abundance_i))]
  rownames(Ptw_PG_rel_abundance_i) <- 1:nrow(Ptw_PG_rel_abundance_i)
  
  
  PG_names_i <- paste(Ptw_PG_rel_abundance_i$KO,"-PG_", Ptw_PG_rel_abundance_i$Protein_group_number, sep ="")
  
  #### Get wide data; transpose, add group data and order 
  Ptw_PG_rel_abundance_wide_i <- as.data.frame(cbind(colnames(Ptw_PG_rel_abundance_i)[24:ncol(Ptw_PG_rel_abundance_i)],
                                                     t(Ptw_PG_rel_abundance_i[,24:ncol(Ptw_PG_rel_abundance_i)])), stringsAsFactors = FALSE)
  
  colnames(Ptw_PG_rel_abundance_wide_i) <- c("Sample",PG_names_i)
  Ptw_PG_rel_abundance_wide_i <-  as.data.frame(cbind(c(1:nrow(Ptw_PG_rel_abundance_wide_i)),Ptw_PG_rel_abundance_wide_i), stringsAsFactors = FALSE)
  colnames(Ptw_PG_rel_abundance_wide_i)[1] <- "Rank"
  Ptw_PG_rel_abundance_wide_i <- merge(Sample_groups,Ptw_PG_rel_abundance_wide_i, by="Sample")
  Ptw_PG_rel_abundance_wide_i<-Ptw_PG_rel_abundance_wide_i[order(Ptw_PG_rel_abundance_wide_i[,3]),]
  rownames(Ptw_PG_rel_abundance_wide_i) <- 1:nrow(Ptw_PG_rel_abundance_wide_i)
  Ptw_PG_rel_abundance_wide_i <- Ptw_PG_rel_abundance_wide_i[,-3]
  
  
  #### Write results
  write.csv(Ptw_KO_rel_abundance_i, file.path(results_file3 , paste(Export_name,"-KO-",Ptw_name_i,"-rel_intensities",".csv", sep="")), row.names=F)
  write.csv(Ptw_KO_rel_abundance_wide_i, file.path(results_file3, paste("Data_wide-",Export_name,"-KO-",Ptw_name_i,"-rel_intensities",".csv", sep="")), row.names=F)
  write.csv(Ptw_PG_rel_abundance_i, file.path(results_file3 , paste(Export_name,"-PG-",Ptw_name_i,"-rel_intensities",".csv", sep="")), row.names=F)
  write.csv(Ptw_PG_rel_abundance_wide_i, file.path(results_file3, paste("Data_wide-",Export_name,"-PG-",Ptw_name_i,"-rel_intensities",".csv", sep="")), row.names=F)
  
  
  #### Get for analysed pathway abundance data
  Ptw_KO_abundance_i <- subset(Ptw_KO_abundance, KO_Pathway == Ptw_i)
  Ptw_KO_abundance_i <- Ptw_KO_abundance_i[,c(1,5:ncol(Ptw_KO_abundance_i))]
  rownames(Ptw_KO_abundance_i) <- 1:nrow(Ptw_KO_abundance_i)
  
  KO_names_i <- paste(Ptw_KO_abundance_i$KO,Ptw_KO_abundance_i$Discription, sep ="-")
  
  #### Get wide data; transpose, add group data and order 
  Ptw_KO_abundance_wide_i <- as.data.frame(cbind(colnames(Ptw_KO_abundance_i)[4:ncol(Ptw_KO_abundance_i)],
                                                 t(Ptw_KO_abundance_i[,4:ncol(Ptw_KO_abundance_i)])), stringsAsFactors = FALSE)
  
  colnames(Ptw_KO_abundance_wide_i) <- c("Sample",KO_names_i)
  Ptw_KO_abundance_wide_i <-  as.data.frame(cbind(c(1:nrow(Ptw_KO_abundance_wide_i)),Ptw_KO_abundance_wide_i), stringsAsFactors = FALSE)
  colnames( Ptw_KO_abundance_wide_i)[1] <- "Rank"
  Ptw_KO_abundance_wide_i <- merge(Sample_groups,Ptw_KO_abundance_wide_i, by="Sample")
  Ptw_rel_abundance_wide_i <-Ptw_KO_abundance_wide_i[order(Ptw_KO_abundance_wide_i[,3]),]
  rownames(Ptw_KO_abundance_wide_i) <- 1:nrow(Ptw_KO_abundance_wide_i)
  Ptw_KO_abundance_wide_i <- Ptw_KO_abundance_wide_i[,-3]
  
  
  #### Protein group data
  Ptw_PG_abundance_i <- subset(Ptw_PG_abundance, KO_Pathway == Ptw_i)
  Ptw_PG_abundance_i <- Ptw_PG_abundance_i[,c(1,5:ncol(Ptw_PG_abundance_i))]
  rownames(Ptw_PG_abundance_i) <- 1:nrow(Ptw_PG_abundance_i)
  
  
  PG_names_i <- paste(Ptw_PG_abundance_i$KO,"-PG_", Ptw_PG_abundance_i$Protein_group_number, sep ="")
  
  #### Get wide data; transpose, add group data and order 
  Ptw_PG_abundance_wide_i <- as.data.frame(cbind(colnames(Ptw_PG_abundance_i)[24:ncol(Ptw_PG_abundance_i)],
                                                 t(Ptw_PG_abundance_i[,24:ncol(Ptw_PG_abundance_i)])), stringsAsFactors = FALSE)
  
  colnames(Ptw_PG_abundance_wide_i) <- c("Sample",PG_names_i)
  Ptw_PG_abundance_wide_i <-  as.data.frame(cbind(c(1:nrow(Ptw_PG_abundance_wide_i)),Ptw_PG_abundance_wide_i), stringsAsFactors = FALSE)
  colnames(Ptw_PG_abundance_wide_i)[1] <- "Rank"
  Ptw_PG_abundance_wide_i <- merge(Sample_groups,Ptw_PG_abundance_wide_i, by="Sample")
  Ptw_PG_abundance_wide_i<-Ptw_PG_abundance_wide_i[order(Ptw_PG_abundance_wide_i[,3]),]
  rownames(Ptw_PG_abundance_wide_i) <- 1:nrow(Ptw_PG_abundance_wide_i)
  Ptw_PG_abundance_wide_i <- Ptw_PG_abundance_wide_i[,-3]
  
  
  #### write results
  write.csv(Ptw_KO_abundance_i, file.path(results_file2 , paste(Export_name,"-KO-",Ptw_name_i,"-intensities",".csv", sep="")), row.names=F)
  write.csv(Ptw_KO_abundance_wide_i, file.path(results_file2, paste("Data_wide-",Export_name,"-KO-",Ptw_name_i,"-intensities",".csv", sep="")), row.names=F)
  write.csv(Ptw_PG_abundance_i, file.path(results_file2 , paste(Export_name,"-PG-",Ptw_name_i,"-intensities",".csv", sep="")), row.names=F)
  write.csv(Ptw_PG_abundance_wide_i, file.path(results_file2, paste("Data_wide-",Export_name,"-PG-",Ptw_name_i,"-intensities",".csv", sep="")), row.names=F)
  
}


###################################For Yan's differential expression
############################################################################
write.csv(Ptw_KO_rel_abundance, file=file.path(results_file1,paste("All_abundance_info_KO.csv")),row.names=FALSE)
write.csv(Ptw_PG_rel_abundance, file=file.path(results_file1,paste("All_abundance_info_PG.csv")),row.names=FALSE) 
#### Get wide data; transpose, add group data and order 
Ptw_KO_rel_abundance_wide = Ptw_KO_rel_abundance %>% distinct(KO, .keep_all = TRUE)
Ptw_KO_rel_abundance_wide = Ptw_KO_rel_abundance_wide[,-c(2:6)]
Ptw_KO_rel_abundance_wide <- as.data.frame(cbind(colnames(Ptw_KO_rel_abundance_wide),
                                                 t(Ptw_KO_rel_abundance_wide)), stringsAsFactors = FALSE)
colnames(Ptw_KO_rel_abundance_wide) <- Ptw_KO_rel_abundance_wide[1,]
colnames(Ptw_KO_rel_abundance_wide)[1]= "Sample"
Ptw_KO_rel_abundance_wide <- merge(Sample_groups,Ptw_KO_rel_abundance_wide, by="Sample")


Ptw_PG_rel_abundance_wide =   Ptw_PG_rel_abundance  %>% distinct(KO, .keep_all = TRUE)
Ptw_PG_rel_abundance_wide  =   Ptw_PG_rel_abundance_wide [,-c(1:4,6:24)]
Ptw_PG_rel_abundance_wide  <- as.data.frame(cbind(colnames(  Ptw_PG_rel_abundance_wide ),
                                                  t(  Ptw_PG_rel_abundance_wide )), stringsAsFactors = FALSE)
colnames(  Ptw_PG_rel_abundance_wide ) <-   Ptw_PG_rel_abundance_wide [1,]
colnames(  Ptw_PG_rel_abundance_wide )[1]= "Sample"
Ptw_PG_rel_abundance_wide  <- merge(Sample_groups,  Ptw_PG_rel_abundance_wide , by="Sample")

write.csv(Ptw_PG_rel_abundance_wide, file=file.path(results_file1,paste("All_abundance_info_PG_Wide.csv")),row.names=FALSE) 

######################################################################
#######################################################################
#####################################################################
Ptw_rel_count <- Ptw_count
for(i in 6:ncol(Ptw_rel_count)){
  Ptw_rel_count[,i] <- 100 * Ptw_rel_count[,i]/ sum(Ptw_rel_count[,i])
}

###### all pathway results
#### write results
write.csv(Ptw_rel_abundance, file.path(results_file1 , paste("KEGG_pathways-",Export_name,"-rel_intensities",".csv", sep="")), row.names=F)
write.csv(Ptw_abundance, file.path(results_file1,  paste("KEGG_pathways-",Export_name,"-intensities",".csv", sep="")), row.names=F)
write.csv(Ptw_count, file.path(results_file1 ,  paste("KEGG_pathways-",Export_name,"-absolute_numbers",".csv", sep="")), row.names=F)
write.csv(Ptw_rel_count, file.path(results_file1,  paste("KEGG_pathways-",Export_name,"-relative_numbers",".csv", sep="")), row.names=F)


###### Main roles and subrole analysis

DB_mainrole_subrole <- unique(raw_KO_mapping_data[,c(2,5,6)])
Main_sub_role_abundance <- merge(DB_mainrole_subrole,KO_abundance, by="KO",all.y=TRUE)
Main_sub_role_rel_abundance <- merge(DB_mainrole_subrole,KO_rel_abundance, by="KO",all.y=TRUE)
Main_sub_role_count <- merge(DB_mainrole_subrole,KO_count, by="KO",all.y=TRUE)


#### Main_role
unique_mainrole_subrole <- unique(DB_mainrole_subrole[,2:3])
unique_mainrole_subrole <- unique_mainrole_subrole[order(unique_mainrole_subrole$KO_Main_role,unique_mainrole_subrole$KO_Sub_role),]
rownames(unique_mainrole_subrole) <- 1:nrow(unique_mainrole_subrole)

Main_sub_role_values <- as.data.frame(cbind(unique_mainrole_subrole,
                                            data.frame(matrix(ncol = ncol(Main_sub_role_abundance)-5, nrow = nrow(unique_mainrole_subrole)))),
                                      stringsAsFactors= FALSE)

colnames(Main_sub_role_values)[3:ncol(Main_sub_role_values)] <- colnames(Main_sub_role_abundance)[6:ncol(Main_sub_role_abundance)]

subrole_abundance <- Main_sub_role_values
subrole_rel_abundance <- Main_sub_role_values
subrole_count <- Main_sub_role_values

#### loop through subroles
for(i in 1:nrow(Main_sub_role_values)){
  subrole_i <- Main_sub_role_values[i,2]
  subrole_abundance[i,3:ncol(subrole_abundance)] <- colSums(subset(Main_sub_role_abundance, KO_Sub_role== subrole_i )[,6:ncol(Main_sub_role_abundance)], na.rm = TRUE)
  subrole_rel_abundance[i,3:ncol(subrole_rel_abundance)] <- colSums(subset(Main_sub_role_rel_abundance, KO_Sub_role== subrole_i )[,6:ncol(Main_sub_role_rel_abundance)], na.rm = TRUE)
  subrole_count[i,3:ncol(subrole_count)] <- colSums(subset(Main_sub_role_count, KO_Sub_role== subrole_i )[,6:ncol(Main_sub_role_count)], na.rm = TRUE)
  
}

#### correct relative abundance and relative countto 100% again (some KOs are found in multiple Subroles!!!)
subrole_rel_abundance_corrected <- subrole_rel_abundance

for(i in 3:ncol(subrole_rel_abundance)){
  subrole_rel_abundance_corrected[,i] <- 100 * subrole_rel_abundance[,i] / sum(subrole_rel_abundance[,i], na.rm = TRUE)
}

subrole_rel_count <- subrole_count
for(i in 3:ncol(subrole_rel_count)){
  subrole_rel_count[,i] <- 100 * subrole_rel_count[,i] / sum(subrole_rel_count[,i], na.rm = TRUE)
}

#### all pathway results
#### write results
write.csv(subrole_rel_abundance, file.path(results_file1 , paste("KEGG_subroles-",Export_name,"-rel_intensities",".csv", sep="")), row.names=F)
write.csv(subrole_abundance, file.path(results_file1,  paste("KEGG_subroles-",Export_name,"-intensities",".csv", sep="")), row.names=F)
write.csv(subrole_count, file.path(results_file1 ,  paste("KEGG_subroles-",Export_name,"-absolute_numbers",".csv", sep="")), row.names=F)
write.csv(subrole_rel_count, file.path(results_file1,  paste("KEGG_subroles_plot-",Export_name,"-relative_numbers",".csv", sep="")), row.names=F)
write.csv(subrole_rel_abundance_corrected, file.path(results_file1 , paste("KEGG_subroles_plot-",Export_name,"-rel_intensities",".csv", sep="")), row.names=F)


#### Prepare data for plotting
plot_subrole_rel_abundance <- reshape2::melt(subrole_rel_abundance_corrected)
colnames(plot_subrole_rel_abundance)[3] <- "Sample"
plot_subrole_rel_abundance <- merge(plot_subrole_rel_abundance, Sample_group_info, by="Sample")

plot_subrole_rel_count <- reshape2::melt(subrole_rel_count)
colnames(plot_subrole_rel_count)[3] <- "Sample"
plot_subrole_rel_count <- merge(plot_subrole_rel_count, Sample_group_info, by="Sample")

#### Plot bar chart 
plot_title <- gsub("_"," ",Export_name)

#### Make colur palette
n <- nrow(subrole_rel_abundance)
colrs <- brewer.pal.info[brewer.pal.info$colorblind == TRUE, ]
col_vec = unlist(mapply(brewer.pal, colrs$maxcolors, rownames(colrs)))
col <- sample(col_vec, n)


#### Plot relative abundance

p <- ggplot(plot_subrole_rel_abundance, aes(x=Sample, y= value, fill=KO_Sub_role)) + 
  geom_bar(stat="identity",width = 0.6,
           colour="black", # Use black outlines,
           size=.3) +    # Thinner lines
  scale_fill_manual(values= col) + theme_bw()

p <- p + xlab("Sample") +
  ylab("Relative abundance (%)") +
  ggtitle(plot_title) +
  guides(fill=guide_legend(title="KEGG sub role"))+
  theme(axis.text.x = element_text(colour="Black",size=10,angle=-45,hjust=0,vjust=0.5,face="bold"),
        axis.text.y = element_text(colour="black",size=10,angle=0,hjust=1,vjust=0.5,face="bold"),  
        axis.title.x = element_text(colour="Black",size=12,angle=0,hjust=0.5,vjust=-1,face="bold"),
        axis.title.y = element_text(colour="Black",size=12,angle=90,hjust=0.5,vjust=1,face="bold"),
        panel.grid.minor.x = element_blank(),panel.grid.major.x = element_blank(),
        plot.title = element_text(colour="black",size=16,angle=0,hjust=0.5,vjust=2,face="bold"),
        legend.title = element_text(colour="black",size=12,angle=0,hjust=0,vjust=0,face="bold"),
        legend.text = element_text(colour="black",size=10,angle=0,hjust=0,vjust=0.5,face="bold"),
        legend.position="bottom", legend.direction="vertical",
        panel.background = element_rect(fill = Background_colour))

print(p)

ggsave(path= results_file1, filename= paste("KEGG_sub_roles-relative_abundance-",Export_name,".emf",sep=""), width = plot_width ,height = plot_height ,units = c("cm"))
ggsave(path= results_file1, filename= paste("KEGG_sub_roles-relative_abundance-",Export_name,".pdf",sep=""), width = plot_width ,height = plot_height ,units = c("cm"))

#### Plot relative abundance

g <- ggplot(plot_subrole_rel_count, aes(x=Sample, y= value, fill=KO_Sub_role)) + 
  geom_bar(stat="identity",width = 0.6,
           colour="black", # Use black outlines,
           size=.3) +    # Thinner lines
  scale_fill_manual(values= col) + theme_bw()

g <- g + xlab("Sample") +
  ylab("Relative number of protein groups (%)") +
  ggtitle(plot_title) +
  guides(fill=guide_legend(title="KEGG sub role"))+
  theme(axis.text.x = element_text(colour="Black",size=10,angle=-45,hjust=0,vjust=0.5,face="bold"),
        axis.text.y = element_text(colour="black",size=10,angle=0,hjust=1,vjust=0.5,face="bold"),  
        axis.title.x = element_text(colour="Black",size=12,angle=0,hjust=0.5,vjust=-1,face="bold"),
        axis.title.y = element_text(colour="Black",size=12,angle=90,hjust=0.5,vjust=1,face="bold"),
        panel.grid.minor.x = element_blank(),panel.grid.major.x = element_blank(),
        plot.title = element_text(colour="black",size=16,angle=0,hjust=0.5,vjust=2,face="bold"),
        legend.title = element_text(colour="black",size=12,angle=0,hjust=0,vjust=0,face="bold"),
        legend.text = element_text(colour="black",size=10,angle=0,hjust=0,vjust=0.5,face="bold"),
        legend.position="bottom", legend.direction="vertical",
        panel.background = element_rect(fill = Background_colour))

print(g)

ggsave(path= results_file1, filename= paste("KEGG_sub_roles-relative_number-",Export_name,".emf",sep=""), width = plot_width ,height = plot_height ,units = c("cm"))
ggsave(path= results_file1, filename= paste("KEGG_sub_roles-relative_number-",Export_name,".pdf",sep=""), width = plot_width ,height = plot_height ,units = c("cm"))

#### General info
write.csv(Sample_group_info, file.path(results_file1 , paste("Number_of_protein_groups_per_sample",Export_name,".csv", sep="")), row.names=F)


#### Plot protein numbers
plot_group_info <- Sample_group_info[order(Sample_group_info$Group),]
rownames(plot_group_info) <- 1: nrow(plot_group_info)
plot_group_info$ID <- 100:(99 + nrow(plot_group_info))


f <- ggplot(plot_group_info, aes(x=ID, y= Summed_intensity, fill=Group)) + 
  geom_bar(stat="identity",width = 0.6,
           colour="black", # Use black outlines,
           size=.3) +    # Thinner lines
  theme_bw()+
  scale_x_discrete(limits=c(100:(99 + nrow(plot_group_info))),labels=c(plot_group_info$Sample))

f <- f + xlab("Sample") +
  ylab("Summed intensity") +
  ggtitle(paste("Summed intensity: ",plot_title ,sep="")) +
  guides(fill=guide_legend(title="Group"))+
  theme(axis.text.x = element_text(colour="Black",size=10,angle=-45,hjust=0,vjust=0.5,face="bold"),
        axis.text.y = element_text(colour="black",size=10,angle=0,hjust=1,vjust=0.5,face="bold"),  
        axis.title.x = element_text(colour="Black",size=12,angle=0,hjust=0.5,vjust=-1,face="bold"),
        axis.title.y = element_text(colour="Black",size=12,angle=90,hjust=0.5,vjust=1,face="bold"),
        panel.grid.minor.x = element_blank(),panel.grid.major.x = element_blank(),
        plot.title = element_text(colour="black",size=16,angle=0,hjust=0.5,vjust=2,face="bold"),
        legend.title = element_text(colour="black",size=12,angle=0,hjust=0,vjust=0,face="bold"),
        legend.text = element_text(colour="black",size=10,angle=0,hjust=0,vjust=0.5,face="bold"),
        legend.position="bottom", legend.direction="vertical",
        panel.background = element_rect(fill = Background_colour))

print(f)
ggsave(path= results_file1, filename= paste("Summed_intensities_of_samples-",Export_name,".emf",sep=""), width = plot_width ,height = plot_height ,units = c("cm"))
ggsave(path= results_file1, filename= paste("Summed_intensities_of_samples-",Export_name,".pdf",sep=""), width = plot_width ,height = plot_height ,units = c("cm"))


h <- ggplot(plot_group_info, aes(x=ID, y= Protein_group_count, fill=Group)) + 
  geom_bar(stat="identity",width = 0.6,
           colour="black", # Use black outlines,
           size=.3) +    # Thinner lines
  theme_bw()+
  scale_x_discrete(limits=c(100:(99 + nrow(plot_group_info))),labels=c(plot_group_info$Sample))

h <- h + xlab("Sample") +
  ylab("# protein groups") +
  ggtitle(paste("Number of protein groups: ",plot_title ,sep="")) +
  guides(fill=guide_legend(title="Group"))+
  theme(axis.text.x = element_text(colour="Black",size=10,angle=-45,hjust=0,vjust=0.5,face="bold"),
        axis.text.y = element_text(colour="black",size=10,angle=0,hjust=1,vjust=0.5,face="bold"),  
        axis.title.x = element_text(colour="Black",size=12,angle=0,hjust=0.5,vjust=-1,face="bold"),
        axis.title.y = element_text(colour="Black",size=12,angle=90,hjust=0.5,vjust=1,face="bold"),
        panel.grid.minor.x = element_blank(),panel.grid.major.x = element_blank(),
        plot.title = element_text(colour="black",size=16,angle=0,hjust=0.5,vjust=2,face="bold"),
        legend.title = element_text(colour="black",size=12,angle=0,hjust=0,vjust=0,face="bold"),
        legend.text = element_text(colour="black",size=10,angle=0,hjust=0,vjust=0.5,face="bold"),
        legend.position="bottom", legend.direction="vertical",
        panel.background = element_rect(fill = Background_colour))

print(h)
ggsave(path= results_file1, filename= paste("Numer_of_protein_groups_per_sample-",Export_name,".emf",sep=""), width = plot_width ,height = plot_height ,units = c("cm"))
ggsave(path= results_file1, filename= paste("Numer_of_protein_groups_per_sample-",Export_name,".pdf",sep=""), width = plot_width ,height = plot_height ,units = c("cm"))