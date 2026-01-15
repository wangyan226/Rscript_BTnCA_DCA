##########################################################################
##########################################################################
##########################################################################
######
######    Metaproteomics: PD reports using MOLSYB altered fasta headers
######                    Assigning Taxa and function 
######                    to proteins as well as 
######                    protein groups
######
#########################################################################
#########################################################################
#########################################################################

# Function and taxa to Protein discover Protein 
# output as well as for protein groups Protein discoverer 
# output searches with MOLSYB altered fastas 
# (Discription of proteins must include taxa levels and KEGG KO)
# Discription e.g. :
# NP_414545.1 threonine synthase [Escherichia coli str. K-12 substr. MG1655] 
# KEGG_ID=  K01733  Tax_ID=  51114  super_kingdom=  Bacteria  phylum=  Proteobacteria  
# class=  Gammproteobacteria  order=  Enterobacterales  family=  Enterobacteriaceae  
# genus=  Escherichia  species=  Escherichia_coli  strain=  Escherichia_coli_K12_MG1655

#####################
##### R-Packages
#####################

if(require(ggplot2)==FALSE){install.packages('ggplot2')}
if(require(doBy)==FALSE){install.packages('doBy')}
if(require(dplyr)==FALSE){install.packages('dplyr')}
if(require(stringr)==FALSE){install.packages('miscTools')}

library(ggplot2)
library(doBy)
library(dplyr)
library(stringr)

#####################
##### Input data
##################### /

#### Set working directory
setwd("C:/Users/wangyan/Desktop/R")
working_directory <- getwd()

#### Load measured data Protein Discoverer protein export
# 4th col Master; if master protein 
# 5th col Protein group ID
# 6th col Protein Accession ID
# 7th col Protein description
# has to have been searched using MOLSYB altered fastas
raw_data <- read.delim("Data/Data_clean/PD_output_combined_filtered.txt", sep="\t")

#### KEGG data base
# 1st col KO
# 2nd col Gene
# 3rd col Description
#From Sven, KEGGRest package
KEGG_KO_DB <- read.delim("Data/20240730_KEGG_mapping-KO_pathways.txt", sep="\t")

#### KEGG COG data base
# 1st col KO, 
# 2nd col Gene, 
# 3rd col Description
# 4th col COG, 5th col COG_Discription, 
# 6th col sub role annotation (Letter code)
# 7th col COG Subrole
# 8th col COG Main role
KEGG_COG_DB <- read.delim("Data/COG_KEGG_database_v2.csv", sep=",")


######################
##### Settings
######################

#### Export name added to result files
export_name <- "Prac"

#### Create result directory
dir.create(path=paste(getwd(),"/Results/1_Metaproteomic_analysis_combined_filtered",sep=""))
result_folder <- paste(getwd(),"/Results/1_Metaproteomic_analysis_combined_filtered/",sep="")

#### Only keep proteins in protein groups with maximum Sum PEP scores (Boolean)
keep_high_scoring_proteins <- FALSE

#### in which columns are the abundances(vector of integers)
abund_cols <- c(33:66)

#### Would you like to median median normalize intensity data (Boolean)
median_norm_data <- FALSE

#### Protein group KO,
# if only one type of KO and unknown, accept KO if Unknown KO make up
# less than xxx % of proteins in protein group (numeric 0-100)
perc_unknown <- 30

######################
##### Plot parameters
######################

#### Colour of line deopicting protein / 
# protein group numbersn (R colour)
line_colour <- "indianred"

#### Background colour for plot (string)
Background_colour <- "whitesmoke"

#### plot export dimensions (numeric in cm)
plot_width <- 24
plot_height <- 15

##########################################################################
##########################################################################
##########################################################################



#### Format and clean data
# KEGG_KO DB remove duplicate values
KO_DB <- KEGG_KO_DB
KO_DB <- apply(KO_DB,2,function(x)gsub("^\\s+|\\s+$", "", x))
KO_DB <- as.data.frame(unique(KO_DB), stringsAsFactors = FALSE)

#### Filter data for poorly scored proteins 
# with Sum PEP Scores lower than Master Protein 
# (these will be marked as "None" in Master column)
if(keep_high_scoring_proteins == TRUE){
  raw_data <- subset(raw_data, Master != "None")
}

###############################################
### Make protein group and abundance data frame
#

### Only keep protein groups which also have unique protein
abundance_data <- raw_data[,c(4,5,abund_cols)]
colnames(abundance_data)[1:2] <- c("Master_protein","Protein_group")
unique(abundance_data$Protein_group)

## filter for master proteins
abundance_data_2 <- subset(abundance_data,Master_protein == "IsMasterProtein")

## Make protein group ids numeric
abundance_data_2$Protein_group <- as.numeric(abundance_data_2$Protein_group)

### Remove protein groups with no abundance data
abundance_data_2$sum <- rowSums(abundance_data_2[, c(3:ncol(abundance_data_2))], na.rm = TRUE)
abundance_data_3 <- subset(abundance_data_2, sum !=0)

### remove first and last colums (Mater_protein, sum)
abundance_data_4 <- abundance_data_3[,2:(ncol(abundance_data_3)-1)]
abundance_data_4 <- abundance_data_4[with(abundance_data_4, order(Protein_group)), ]
row.names(abundance_data_4) <- 1:nrow(abundance_data_4)


### Median median normalize data
norm_abundance_data <- abundance_data_4

### Would you like to median median normalize intensity data
if(median_norm_data == TRUE){
  all_median <- c()
  
  ## Divide intensities by median of sample
  for(i in c(2:ncol(abundance_data_4))){
    median_i <- median(norm_abundance_data[,i], na.rm = TRUE)
    norm_abundance_data[,i] <- norm_abundance_data[,i]/median_i
   all_median <- c(all_median,median_i)
  }
  
  # calculate median of medians
  median_all <- median(all_median, na.rm = TRUE)
  
  ##multiply with median o all sample medians
  for(i in c(2:ncol(abundance_data_4))){
    norm_abundance_data[,i] <- norm_abundance_data[,i]*median_all
  }
}

### All filtered protein groups
all_filtered_protein_groups <- c(unique(norm_abundance_data$Protein_group))

###############################################
#### Make protein data frame
#

# Extract required columns
data <- raw_data[,c(6,5,7)]

# Get Taxonomy and Tax_id
data[,4:5] <- str_split_fixed(data$Description , " KEGG_ID= ", 2)
data[,6:7] <- str_split_fixed(data[,5] , " Tax_ID= ", 2)
data[,8:9] <- str_split_fixed(data[,7] , " super_kingdom= ", 2)
data[,10:11] <- str_split_fixed(data[,9] , " phylum= ", 2)
data[,12:13] <- str_split_fixed(data[,11] , " class= ", 2)
data[,14:15] <- str_split_fixed(data[,13] , " order= ", 2)
data[,16:17] <- str_split_fixed(data[,15] , " family= ", 2)
data[,18:19] <- str_split_fixed(data[,17] , " genus= ", 2)
data[,20:21] <- str_split_fixed(data[,19] , " species= ", 2)
data[,22:23] <- str_split_fixed(data[,21] , " strain= ", 2)



# Rearrange data frame with KEGG_ID, TAX_IDs and taxa names
data_2 <- data[,c(1,2,3,6,8,10,12,14,16,18,20,22)]
colnames(data_2)<- c("Protein","Protein_group","Description","KO_Function","Tax_ID","Superkingdom","Phylum","Class","Order","Family","Genus","Species")

### Mark contaminants
for(i in 1:nrow(data_2)){
  if(data_2[i,3] == "contaminant"){
    data_2[i,5] <- "contaminant"
  }
}


####
unique_taxon_IDs <- as.vector(unique(data_2[,5]))
Unique_taxons <- as.data.frame(cbind(c(1:length(unique_taxon_IDs)), unique_taxon_IDs), stringsAsFactors = FALSE)
Number_of_proteins_per_taxa <- as.data.frame(table(data_2[,5]), stringsAsFactors = FALSE)
colnames(Number_of_proteins_per_taxa) <- c("Tax_ID","Count")
taxa_names <- unique(data_2[,c(5,12)])
colnames(taxa_names) <- c("Tax_ID","Species")
Proteins_per_taxas <- merge(taxa_names,Number_of_proteins_per_taxa, by="Tax_ID")

### Export unique Taxon_IDs
write.table(Unique_taxons, file.path(working_directory,paste(export_name,"-Taxon_IDs.txt",sep="")), sep='\t', row.names=F, quote=F)

#####
# Remove proteins not associated to a group
for(i in nrow(data_2)){
  if(data_2[i,2] ==""){data_2[i,2] <- NA}
}
data_3 <- subset(data_2, !is.na(data_2[,2]))

################ Add lines for proteins in multiple protein groups

## For protein info, split proteins belonging to multiple groups into multiple entries
prot_mult <- data_3[which(grepl(';', data_3[,'Protein_group'])),]
prot_new <- prot_mult[1,]
prot_new <- prot_new[-1,]

### loop through each protein
#for(i in 1:nrow(prot_mult)){
#  temp_data2 <- prot_mult[i,]
#  groups_prot <- as.character(temp_data2[,'Protein_group'])
#  groups_prot <- strsplit(groups_prot, ';')[[1]]
#  temp_data2 <- temp_data2[rep(seq_len(nrow(temp_data2)), each=length(groups_prot)),]
#  temp_data2$Protein_group <- NULL
#  temp_data2$Protein_group <- groups_prot
#  prot_new <- rbind(prot_new, temp_data2)
#}
# Sort results
#prot_new_2 <- prot_new[,c(1,6,2:5)]
#rownames(prot_new_2) <- 1:nrow(prot_new_2)

### get proteins only found in one protein group
prot5 <- data_3[which(!grepl(';', data_3[,'Protein_group'])),]


### Combine two data sets
data_4 <- rbind(prot5,prot_new)
data_4$Protein_group <- as.numeric(data_4$Protein_group)
data_4 <- data_4[with(data_4, order(Protein_group)), ]
# incase no prot_new it will add NA row which is here being remocved
data_4 <- data_4[rowSums(is.na(data_4)) != ncol(data_4), ]
row.names(data_4) <- 1:nrow(data_4)


#### Filter for protein groups from protein group abundance analysis
# All proteins with zero abundance in all samples are removed
# and remove whitespaces
data_5 <- data_4[data_4$Protein_group %in% all_filtered_protein_groups, ]
data_5[,4:ncol(data_5)] <- apply(data_5[,4:ncol(data_5)],2,function(x)gsub('\\s+', '',x))
  
#### Add function info to data
data_6  <- unique(merge(data_5,KO_DB, by.x ="KO_Function", by.y = "KO", all.x = TRUE))
KEGG_COG_DB_2 <- KEGG_COG_DB[,c(1,4,5,6,7,8)]
data_7 <- merge(data_6, KEGG_COG_DB_2, by ="KO_Function", all.x = TRUE)

### Rearrange data (for protein group analysis)
protein_data <- data_7[,c(2,3,4,1,13:19,5:12)]
colnames(protein_data) <- c("Protein_ID","Protein_group_number",
                             "Master_protein_description",
                             "KO_Function","Gene",
                             "Discription","COG",
                             "COG_Discription",
                             "COG_sub.role.annotation",
                             "COG_sub.role","COG_Main_role","Tax_ID",
                             "Superkingdom","Phylum","Class",
                             "Order","Family","Genus","Species")

#### Get all proteins (for export)
protein_results <- merge(data_3,data_7[,c(2,13:19)], by= "Protein", all.x = TRUE, all.y = FALSE)
protein_results <- protein_results[protein_results$Protein_group %in% all_filtered_protein_groups, ]
protein_results[,4:ncol(protein_results)] <- apply(protein_results[,4:ncol(protein_results)],2,function(x)gsub('\\s+', '',x))
protein_results <- protein_results[,c(1,2,3,4,13:19,5:12)]
colnames(protein_results) <- c("Protein_ID","Protein_group",
                            "Protein_discription",
                            "KO_function","Gene",
                            "KO_discription","COG",
                            "COG_discription",
                            "COG_sub.role.annotation",
                            "COG_sub.role","COG_Main_role","Tax_ID",
                            "Superkingdom","Phylum","Class",
                            "Order","Family","Genus","Species")

protein_results2 <- merge(protein_results, norm_abundance_data, by.x ="Protein_group")
protein_results2 <- protein_results2[,c(2,1,3:ncol(protein_results2))]

####
unique_taxon_IDs <- as.vector(unique(protein_results[,12]))
Unique_taxons <- as.data.frame(cbind(c(1:length(unique_taxon_IDs)), unique_taxon_IDs), stringsAsFactors = FALSE)
Number_of_proteins_per_taxa <- as.data.frame(table(protein_results[,12]), stringsAsFactors = FALSE)
colnames(Number_of_proteins_per_taxa) <- c("Tax_ID","Count")
taxa_names <- unique(protein_results[,c(12,19)])
colnames(taxa_names) <- c("Tax_ID","Species")
Proteins_per_taxas <- merge(taxa_names,Number_of_proteins_per_taxa, by="Tax_ID")

### Export unique Taxon_IDs
write.table(Unique_taxons, file.path(result_folder ,paste("1_Metaproteomic_analysis-",export_name,'-Taxon_IDs_filtered.txt', sep="")), sep='\t', row.names=F, quote=F)
write.table(norm_abundance_data, file.path(result_folder , paste("1_Metaproteomic_analysis-",export_name,'-Protein_group-norm_abundance.txt', sep="")), sep='\t', row.names=F, quote=F)
write.table(protein_results2, file.path(result_folder , paste("1_Metaproteomic_analysis-",export_name,'-Proteins-filtered.txt', sep="")), sep='\t', row.names=F, quote=F)


###########################################################
###########################################################
###### Protein group formatting

### Remove protein groups with contaminants
contaminant_pg <- subset(protein_data, Tax_ID == "contaminant")
contaminant_pg_nr <- unique(contaminant_pg$Protein_group_number)
protein_data_2 <- subset(protein_data, Protein_group_number != contaminant_pg_nr)
protein_data_2 <-protein_data_2[,-12]
unique_pg <- sort(unique(protein_data_2$Protein_group_number))


### Change KO NA to Unknown
for(i in 1:nrow(protein_data_2)){
  if(protein_data_2[i,4] == "NA"){
    protein_data_2[i,4] <- "Unknown"
  }
}

### Get Master potein info
master_proteins_df <- subset(raw_data[,4:7], Master =="IsMasterProtein")
  
### 
Protein_group_df <- data.frame(Master_protein = character(),
                               Protein_group_number = integer(),
                               Master_protein_description = character(),
                               KO_Function = character(),
                               Number_of_Proteins = character(),
                               Number_of_functions = character(),
                               Number_of_unknown_functions = character(),
                               All_different_functions = character(),
                               Superkingdom = character(),
                               Phylum = character(),
                               Class = character(),
                               Order = character(),	
                               Family = character(),
                               Genus = character(),
                               Species = character(),
                               stringsAsFactors=FALSE)

#### Prepare for Protein group analysis
## Start with row zero
Row_nr_i <- 0

# loop through protein groups
for(i in 1:length(unique_pg)){
  Row_nr_i <- Row_nr_i + 1
  #Row_nr_i <- 166
  pg_nr <- unique_pg[i] 
  #pg_nr <- 197
  protein_data_2_i <- subset(protein_data_2, Protein_group_number == pg_nr)
  
  master_proteins_df_i <- subset(master_proteins_df, Protein.Group.IDs == pg_nr)
  
  Master_protein_i <- master_proteins_df_i[1,3]
  Protein_group_number_i <- pg_nr
  Master_protein_description_i <- master_proteins_df_i[1,4]
  
  ### Function
  KO_count_proteins_i <- as.numeric(length(protein_data_2_i$KO_Function))
  KO_unique_count_i <- as.numeric(length(unique(protein_data_2_i$KO_Function)))
  KO_unknown_count_i <- as.numeric(length(protein_data_2_i$KO_Function[protein_data_2_i$KO_Function == "Unknown"]))
  if(KO_unknown_count_i>0){
    KO_unique_count_KO_i <- KO_unique_count_i - 1
  }else{
    KO_unique_count_KO_i <- KO_unique_count_i
  }
  
  KO_unique_i <- unique(protein_data_2_i$KO_Function)
  KO_unique_i_0 <- KO_unique_i[!(KO_unique_i %in% "Unknown")]
  
  
  if(KO_unique_count_i == 1){
    KO_i <- KO_unique_i
  }else{
    if(KO_unique_count_KO_i == 2){
      if(100*(KO_unknown_count_i/KO_count_proteins_i) <= perc_unknown){
        KO_i <- KO_unique_i_0[1]
      }else{
        KO_i <- "Heterogeneous"
      }
    }else{
      KO_i <- "Heterogeneous"
    }
  }
  
  ### Get all KOs for protein group
  if(KO_unique_count_i == 1){
    KO_IDs_i <- KO_unique_i
  }else{
    KO_IDs_i <- paste(KO_unique_i,collapse=";")
  }
  
  
  ################# Taxa
  ### Super Kingdom
  if(length(unique(protein_data_2_i$Superkingdom)) ==1){
    Superkingdom_i <- protein_data_2_i$Superkingdom[1]
  }else{
    Superkingdom_i <- "Unknown"
  }
  ### Phylum
  if(length(unique(protein_data_2_i$Phylum)) ==1){
    Phylum_i <- protein_data_2_i$Phylum[1]
  }else{
    Phylum_i <- "Unknown"
  }
  ### Class
  if(length(unique(protein_data_2_i$Class)) ==1){
    Class_i <- protein_data_2_i$Class[1]
  }else{
    Class_i <- "Unknown"
  }
  ### Order
  if(length(unique(protein_data_2_i$Order)) ==1){
    Order_i <- protein_data_2_i$Order[1]
  }else{
    Order_i <- "Unknown"
  }
  ### Family
  if(length(unique(protein_data_2_i$Family)) ==1){
    Family_i <- protein_data_2_i$Family[1]
  }else{
    Family_i <- "Unknown"
  }
  ### Genus
  if(length(unique(protein_data_2_i$Genus)) ==1){
    Genus_i <- protein_data_2_i$Genus[1]
  }else{
    Genus_i <- "Unknown"
  }
  ### Species
  if(length(unique(protein_data_2_i$Species)) ==1){
    Species_i <- protein_data_2_i$Species[1]
  }else{
    Species_i <- "Unknown"
  }
  
  #### Add data to result file
  Protein_group_df[Row_nr_i,] <- c(Master_protein_i,
                                   pg_nr,
                                   Master_protein_description_i,
                                   KO_i,
                                   KO_count_proteins_i,
                                   KO_unique_count_KO_i,
                                   KO_unknown_count_i,
                                   KO_IDs_i,
                                   Superkingdom_i,
                                   Phylum_i,
                                   Class_i,
                                   Order_i,
                                   Family_i,
                                   Genus_i,
                                   Species_i)
  
}

#############
KO_COG_DB <- merge(KO_DB, KEGG_COG_DB_2, by.x="KO", by.y="KO_Function", all.x = TRUE)
colnames(KO_COG_DB) <-c("KO_Function","Gene","Discription","COG","COG_Discription",
                         "COG_sub.role.annotation","COG_sub.role","COG_Main_role")

Protein_group_df_2 <- merge(Protein_group_df,KO_COG_DB, by="KO_Function", all.x=TRUE)
Protein_group_df_2 <- Protein_group_df_2[,c(2:4,1,16:ncol(Protein_group_df_2),5:15)]
Protein_group_df_2$Protein_group_number <- as.numeric(Protein_group_df_2$Protein_group_number)
Protein_group_df_2 <- Protein_group_df_2[order(Protein_group_df_2$Protein_group_number),]
rownames(Protein_group_df_2) <- 1:nrow(Protein_group_df_2)

### Export Protein group data
write.csv(Protein_group_df_2, file.path(paste(result_folder,"1_Metaproteomic_Analysis_Protein_group_Functions_and_Taxa-",export_name,'.csv', sep="")), row.names=F)


### Add abundance data to results
Protein_group_df_3 <- merge (Protein_group_df_2, norm_abundance_data, 
                             by.x="Protein_group_number", by.y="Protein_group",
                             all.x=TRUE)


Protein_group_df_4 <-  Protein_group_df_3[,c(2,1,4:ncol(Protein_group_df_3))]

### Export Protein group data with abundances
write.csv(Protein_group_df_4, file.path(paste(result_folder,"1_Metaproteomic_Analysis_Protein_group_Functions_Taxa_Abundance-",export_name,'.csv', sep="")), row.names=F)

#########################
############  Quality control


#### QC for proteins
plot_phyla <- as.data.frame(table(protein_results2$Phylum), stringsAsFactors=FALSE)
colnames(plot_phyla) <- c("Phylum","Count")
plot_phyla <-subset(plot_phyla, Phylum != "")

All_function <- c(protein_results2$KO_function)
All_KO <-  All_function[All_function != "NA"]
All_KO <-  All_KO[All_KO != ""]

All_function_cog <- c(protein_results2$COG)
All_COG <-  All_function_cog[All_function_cog != "NA"]
All_COG <-  All_COG[All_COG != ""]

count_all_proteins <- as.numeric(length(All_function))
count_all_with_KO <- as.numeric(length(All_KO))
count_all_no_KO <- count_all_proteins - count_all_with_KO
count_all_with_COG <- as.numeric(length(All_COG))
count_all_no_COG <- count_all_proteins - count_all_with_COG

plot_function <- as.data.frame(cbind(c("All proteins","with KO", "no KO", "with COG","no COG"),
                                     c(1,3,4,6,7),
                                     c(count_all_proteins,count_all_with_KO,count_all_no_KO,count_all_with_COG,count_all_no_COG)),
                               stringsAsFactors=FALSE)
colnames(plot_function) <- c("Function","Rank","Count")
plot_function$Rank <- as.numeric(plot_function$Rank)
plot_function$Count <- as.numeric(plot_function$Count)

my_colours <- c("Black","Indianred","Gray","Steelblue","Gray")
names(my_colours) <- plot_function$Function
my_labels <- c(plot_function$Function)

h <- ggplot(plot_function, aes(x= Rank, y= Count, fill= Function )) + 
  geom_bar(stat="identity",width = 0.6,
           colour="black", # Use black outlines,
           size=.3) +    # Thinner lines
  scale_x_continuous(breaks=c(1,3,4,6,7), labels=my_labels )+
  theme_bw()

h <- h + scale_fill_manual(aes(fill= Function),values= my_colours)

h <- h + xlab("") +
  ylab("Number of proteins") +
  ggtitle(paste("Functions assigned to proteins (#",count_all_proteins,")", sep="")) +
  guides(fill=guide_legend(title=""))+
  theme(axis.text.x = element_text(colour="Black",size=10,angle=-45,hjust=0,vjust=0.5,face="bold"),
        axis.text.y = element_text(colour="black",size=10,angle=0,hjust=1,vjust=0.5,face="bold"),  
        axis.title.x = element_text(colour="Black",size=12,angle=0,hjust=0.5,vjust=-1,face="bold"),
        axis.title.y = element_text(colour="Black",size=12,angle=90,hjust=0.5,vjust=1,face="bold"),
        panel.grid.minor.x = element_blank(),panel.grid.major.x = element_blank(),
        plot.title = element_text(colour="black",size=16,angle=0,hjust=0.5,vjust=2,face="bold"),
        legend.title = element_text(colour="black",size=12,angle=0,hjust=0,vjust=0,face="bold"),
        legend.text = element_text(colour="black",size=10,angle=0,hjust=0,vjust=0.5,face="bold"),
        legend.position = "none",
        strip.text.x = element_text(size = 10,face="bold" ),
        panel.background = element_rect(fill = Background_colour))

print(h)

ggsave(path= result_folder, filename= paste("Proteins_assigned_to_functions-",export_name,".emf",sep=""), width = plot_width ,height = plot_height ,units = c("cm"))
ggsave(path= result_folder, filename= paste("Proteins_assigned_to_functions-",export_name,".pdf",sep=""), width = plot_width ,height = plot_height ,units = c("cm"))

### Taxa
g <- ggplot(plot_phyla, aes(x= Phylum, y= Count, fill= Phylum )) + 
  geom_bar(stat="identity",width = 0.6,
           colour="black", # Use black outlines,
           size=.3) +    # Thinner lines
  theme_bw()

g <- g + xlab("") +
  ylab("Number of proteins") +
  ggtitle(paste("Phyla assigned to proteins (#",count_all_proteins,")", sep="")) +
  guides(fill=guide_legend(title=""))+
  theme(axis.text.x = element_text(colour="Black",size=10,angle=-45,hjust=0,vjust=0.5,face="bold"),
        axis.text.y = element_text(colour="black",size=10,angle=0,hjust=1,vjust=0.5,face="bold"),  
        axis.title.x = element_text(colour="Black",size=12,angle=0,hjust=0.5,vjust=-1,face="bold"),
        axis.title.y = element_text(colour="Black",size=12,angle=90,hjust=0.5,vjust=1,face="bold"),
        panel.grid.minor.y = element_blank(),panel.grid.major.y = element_blank(),
        plot.title = element_text(colour="black",size=16,angle=0,hjust=0.5,vjust=2,face="bold"),
        legend.title = element_text(colour="black",size=12,angle=0,hjust=0,vjust=0,face="bold"),
        legend.text = element_text(colour="black",size=10,angle=0,hjust=0,vjust=0.5,face="bold"),
        legend.position = "none",
        strip.text.x = element_text(size = 10,face="bold" ),
        panel.background = element_rect(fill = Background_colour))

g <- g +coord_flip() + scale_x_discrete(limits=rev)

print(g)
ggsave(path= result_folder, filename= paste("Proteins_assigned_to_taxa-",export_name,".emf",sep=""), width = plot_width ,height = plot_height ,units = c("cm"))
ggsave(path= result_folder, filename= paste("Proteins_assigned_to_taxa-",export_name,".pdf",sep=""), width = plot_width ,height = plot_height ,units = c("cm"))


#######################
######## Protein group QC

Count_all_pg <- as.numeric(length(Protein_group_df_4[,1]))
PG_Superkingdom <- as.numeric(length(Protein_group_df_4$Superkingdom[Protein_group_df_4$Superkingdom != "Unknown"]))
PG_Phylum <- as.numeric(length(Protein_group_df_4$Class[Protein_group_df_4$Phylum != "Unknown"]))
PG_Class <- as.numeric(length(Protein_group_df_4$Class[Protein_group_df_4$Class != "Unknown"]))
PG_Order <- as.numeric(length(Protein_group_df_4$Order[Protein_group_df_4$Order != "Unknown"]))
PG_Family <- as.numeric(length(Protein_group_df_4$Family[Protein_group_df_4$Family != "Unknown"]))
PG_Genus <- as.numeric(length(Protein_group_df_4$Genus[Protein_group_df_4$Genus != "Unknown"]))
PG_Species <- as.numeric(length(Protein_group_df_4$Species[Protein_group_df_4$Species != "Unknown"]))

### 
plot_Taxa_resolution <- data.frame(cbind(c("Super_Kindom","Phylum","Class","Order","Family","Genus","Species"),
                                            c(PG_Superkingdom,PG_Phylum,PG_Class,PG_Order,PG_Family,PG_Genus,PG_Species)),
                                      stringsAsFactors = FALSE)
colnames(plot_Taxa_resolution) <- c("Taxa","Count")
plot_Taxa_resolution[,2] <- as.numeric(plot_Taxa_resolution[,2])
plot_Taxa_resolution$Percentage <- 100 * plot_Taxa_resolution$Count / Count_all_pg
plot_Taxa_resolution$Rank <- 1:nrow(plot_Taxa_resolution)


#### taxa resolution
my_labels_pg <- c(plot_Taxa_resolution$Taxa)


f <- ggplot(plot_Taxa_resolution, aes(x= Rank, y= Percentage, fill= Taxa )) + 
  geom_bar(stat="identity",width = 0.6,
           colour="black", # Use black outlines,
           size=.3) +    # Thinner lines
  theme_bw()

f <- f + scale_x_continuous(breaks=c(1,2,3,4,5,6,7), labels=my_labels_pg )

f <- f + xlab("Taxa level") +
  ylab("Percentage assigned to taxa level") +
  ggtitle(paste("Protein groups: Resolution of taxonomic assignment (#",Count_all_pg,")", sep="")) +
  guides(fill=guide_legend(title=""))+
  theme(axis.text.x = element_text(colour="Black",size=10,angle=-45,hjust=0,vjust=0.5,face="bold"),
        axis.text.y = element_text(colour="black",size=10,angle=0,hjust=1,vjust=0.5,face="bold"),  
        axis.title.x = element_text(colour="Black",size=12,angle=0,hjust=0.5,vjust=-1,face="bold"),
        axis.title.y = element_text(colour="Black",size=12,angle=90,hjust=0.5,vjust=1,face="bold"),
        panel.grid.minor.x = element_blank(),panel.grid.major.x = element_blank(),
        plot.title = element_text(colour="black",size=16,angle=0,hjust=0.5,vjust=2,face="bold"),
        legend.title = element_text(colour="black",size=12,angle=0,hjust=0,vjust=0,face="bold"),
        legend.text = element_text(colour="black",size=10,angle=0,hjust=0,vjust=0.5,face="bold"),
        legend.position = "none",
        panel.background = element_rect(fill = Background_colour))

f <- f + geom_hline(yintercept=100, linetype='dashed', col = 'red', size = 1)

print(f)
ggsave(path= result_folder, filename= paste("Protein_group_taxa_resolution-",export_name,".emf",sep=""), width = plot_width ,height = plot_height ,units = c("cm"))
ggsave(path= result_folder, filename= paste("Protein_group_taxa_resolution-",export_name,".pdf",sep=""), width = plot_width ,height = plot_height ,units = c("cm"))


#### Function and taxa 
plot_phyla_pg <- as.data.frame(table(Protein_group_df_4$Phylum), stringsAsFactors=FALSE)
colnames(plot_phyla_pg) <- c("Phylum","Count")
plot_phyla_pg <-subset(plot_phyla_pg, Phylum != "")

All_function_pg <- c(Protein_group_df_4$KO_Function)
All_KO_pg_NA <-  All_function_pg[All_function_pg == "NA"]
All_KO_pg_Unknown <-  All_function_pg[All_function_pg == "Unknown"]
All_KO_pg_null <-  All_function_pg[All_function_pg == ""]
All_KO_pg <-  All_function_pg[All_function_pg != "Heterogeneous"]
All_KO_pg_hetero <-  All_function_pg[All_function_pg == "Heterogeneous"] 

All_function_cog_pg <- c(Protein_group_df_4$COG)
All_COG_pg <-  All_function_cog_pg[All_function_cog_pg != "NA"]
All_COG_pg <-  All_COG_pg[All_COG_pg != ""]


count_all_protein_groups <- as.numeric(length(All_function_pg))
count_all_with_KO_pg <- as.numeric(length(All_KO_pg))
count_all_hetero_pg <- as.numeric(length(All_KO_pg_hetero))
count_all_no_KO_pg <- as.numeric(length(All_KO_pg_NA)) + as.numeric(length(All_KO_pg_null)) + as.numeric(length(All_KO_pg_Unknown))
count_all_with_COG_pg <- as.numeric(length(All_COG_pg))
count_all_no_COG_pg <- count_all_protein_groups - count_all_with_COG_pg

plot_function_pg <- as.data.frame(cbind(c("All proteins","with KO", "no KO", "Heterogeneous","with COG","no COG"),
                                     c(1,3,4,5,7,8),
                                     c(count_all_proteins,count_all_with_KO,count_all_no_KO,count_all_hetero_pg, count_all_with_COG,count_all_no_COG)),
                               stringsAsFactors=FALSE)
colnames(plot_function_pg) <- c("Function","Rank","Count")
plot_function_pg$Rank <- as.numeric(plot_function_pg$Rank)
plot_function_pg$Count <- as.numeric(plot_function_pg$Count)

my_colours <- c("Black","Indianred","Gray","Goldenrod","Steelblue","Gray")
names(my_colours) <- plot_function_pg$Function
my_labels <- c(plot_function_pg$Function)

# Plot function
l <- ggplot(plot_function_pg, aes(x= Rank, y= Count, fill= Function )) + 
  geom_bar(stat="identity",width = 0.6,
           colour="black", # Use black outlines,
           size=.3) +    # Thinner lines
  scale_x_continuous(breaks=c(1,3,4,5,7,8), labels=my_labels )+
  theme_bw()

l <- l + scale_fill_manual(aes(fill= Function),values= my_colours)

l <- l + xlab("") +
  ylab("Number of protein groups") +
  ggtitle(paste("Functions assigned to protein groups (#",count_all_protein_groups,")", sep="")) +
  guides(fill=guide_legend(title=""))+
  theme(axis.text.x = element_text(colour="Black",size=10,angle=-45,hjust=0,vjust=0.5,face="bold"),
        axis.text.y = element_text(colour="black",size=10,angle=0,hjust=1,vjust=0.5,face="bold"),  
        axis.title.x = element_text(colour="Black",size=12,angle=0,hjust=0.5,vjust=-1,face="bold"),
        axis.title.y = element_text(colour="Black",size=12,angle=90,hjust=0.5,vjust=1,face="bold"),
        panel.grid.minor.x = element_blank(),panel.grid.major.x = element_blank(),
        plot.title = element_text(colour="black",size=16,angle=0,hjust=0.5,vjust=2,face="bold"),
        legend.title = element_text(colour="black",size=12,angle=0,hjust=0,vjust=0,face="bold"),
        legend.text = element_text(colour="black",size=10,angle=0,hjust=0,vjust=0.5,face="bold"),
        legend.position = "none",
        strip.text.x = element_text(size = 10,face="bold" ),
        panel.background = element_rect(fill = Background_colour))

print(l)

ggsave(path= result_folder, filename= paste("Protein_groups_assigned_to_functions-",export_name,".emf",sep=""), width = plot_width ,height = plot_height ,units = c("cm"))
ggsave(path= result_folder, filename= paste("Protein_groups_assigned_to_functions-",export_name,".pdf",sep=""), width = plot_width ,height = plot_height ,units = c("cm"))

### Plot Taxa
m <- ggplot(plot_phyla_pg, aes(x= Phylum, y= Count, fill= Phylum )) + 
  geom_bar(stat="identity",width = 0.6,
           colour="black", # Use black outlines,
           size=.3) +    # Thinner lines
  theme_bw()

m <- m + xlab("") +
  ylab("Number of protein groups") +
  ggtitle(paste("Phyla assigned to protein groups (#",sum(plot_phyla_pg$Count),")", sep="")) +
  guides(fill=guide_legend(title=""))+
  theme(axis.text.x = element_text(colour="Black",size=10,angle=-45,hjust=0,vjust=0.5,face="bold"),
        axis.text.y = element_text(colour="black",size=10,angle=0,hjust=1,vjust=0.5,face="bold"),  
        axis.title.x = element_text(colour="Black",size=12,angle=0,hjust=0.5,vjust=-1,face="bold"),
        axis.title.y = element_text(colour="Black",size=12,angle=90,hjust=0.5,vjust=1,face="bold"),
        panel.grid.minor.y = element_blank(),panel.grid.major.y = element_blank(),
        plot.title = element_text(colour="black",size=16,angle=0,hjust=0.5,vjust=2,face="bold"),
        legend.title = element_text(colour="black",size=12,angle=0,hjust=0,vjust=0,face="bold"),
        legend.text = element_text(colour="black",size=10,angle=0,hjust=0,vjust=0.5,face="bold"),
        legend.position = "none",
        strip.text.x = element_text(size = 10,face="bold" ),
        panel.background = element_rect(fill = Background_colour))

m <- m +coord_flip() + scale_x_discrete(limits=rev)

print(m)
ggsave(path= result_folder, filename= paste("Protein_groups_assigned_to_taxa-",export_name,".emf",sep=""), width = plot_width ,height = plot_height ,units = c("cm"))
ggsave(path= result_folder, filename= paste("Protein_groups_assigned_to_taxa-",export_name,".pdf",sep=""), width = plot_width ,height = plot_height ,units = c("cm"))



