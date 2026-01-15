#########################################################
#########################################################
#########################################################
######
######    Metaproteomics: Taxonomic analysis 
######
#########################################################
#########################################################
#########################################################

# Script uses Protein group taxa function abundance result file
# from previous script ("2_Metaproteomics") and analyses each taxa level
# for abundance (Intensity, relative intensity, number of protein groups 
# and relative number of protein groups) and reports for each taxa 
# (with more than a certain number of protein groups) all protein groups in a file
# input file can be filtered to include only certain taxa (any taxa level).
# General data files produced are abundances of taxa at each taxa level in wide format csv
# Figures generated are stacked barplots of taxa abundance based either on relative
# intensity or relative number of protein groups

#####################
##### R-Packages
#####################

if(require(gplots)==FALSE){install.packages('gplots')}
if(require(ggplot2)==FALSE){install.packages('ggplot2')}
if(require(dplyr)==FALSE){install.packages('dplyr')}
if(require(miscTools)==FALSE){install.packages('miscTools')}
if(require(data.table)==FALSE){install.packages('data.table')}
if(require(doBy)==FALSE){install.packages('doBy')}
if(require(reshape2)==FALSE){install.packages('reshape2')}
if(require(RColorBrewer)==FALSE){install.packages('RColorBrewer')}

require(gplots)
require(ggplot2)
require(dplyr)
require(miscTools)
require(data.table)
require(doBy)
require(reshape2)
require(RColorBrewer)

#####################
##### Input data
#####################

#### Working directory /
wd <- 'C:/Users/wangyan/Desktop/R'
setwd(wd)
working_directory <- getwd()

#### Protein group result file from earlier script with function, taxa and abundance
# e.g. "2_Metaproteomic_Analysis_Protein_group_Functions_Taxa_Abundance-XXX.csv"
raw_data <- read.delim("Data/Data_clean/1_Metaproteomic_Analysis_Protein_group_Functions_Taxa_Abundance-Prac_edited.csv", 
                       sep=",",stringsAsFactors = FALSE)

#### Sample groups 
# 1st column sample names (same as for raw_data !!!,edited manually),
# 2nd column Group name
raw_sample_groups <- read.delim("Data/Data_clean/Sample_groups.csv",sep=",", stringsAsFactors = FALSE)

######################
#### Settings
######################

### export name
Export_name <- "Prac"


#### Create results folder
dir.create(path=paste(getwd(),"/Results/2_Taxa-",Export_name,"/",sep=""))
results_file <- paste(getwd(),"/Results/2_Taxa-",Export_name,"/",sep="")

######### 
####### Filter data only for specific taxa

#### Should taxa be filterd (Boolean)
filter_for_taxa <- TRUE

####  Filter level (string)
# input: ("Superkingdom","Phylum","Class","Order","Family","Genus","Species")
Taxa_level <- "Superkingdom"

#### Taxa to be used for analysis
# all relative analysis will be based 
# on only protein groups from chosen taxa
# input taxa name or vector of taxa names 
# (have to on te same taxa level as chosen above)
# e.g. Taxa_picked <- "Escherichia_coli" or Taxa_picked <- c("Escherichia_coli","Bacillus_subtiles)
Taxa_picked <- "Bacteria"


#### Minimum number of protein groups in taxa to reported in 
# seperate detailed taxa result file 
# i.e. all taxa with less then this number of protein groups
# will be ignored in the detailed analysis
# (integer)
min_number_pg <- 10

###########
####### Plot settings

##### minimum percentage of taxa shown in plots   <--- NEEDS TO BE IMPLEMENTED
# if smaller will be added to "Others"
# numeric 0 to 100
min_plot_percentage <- 5

### Background colour for plot
Background_colour <- "whitesmoke"

### plot export dimensions (in cm)
plot_width <- 24
plot_height <- 16

##########################################################################
##########################################################################
##########################################################################

### Format sample groups
Sample_groups <- raw_sample_groups
colnames(Sample_groups) <- c("Sample","Group")


###### filter data for taxa
if( filter_for_taxa == TRUE){
  if(Taxa_level == "Superkingdom"){
    data <- subset(raw_data, Superkingdom == Taxa_picked)
  }
  if(Taxa_level == "Phylum"){
    data <- subset(raw_data, Phylum == Taxa_picked)
  }
  if(Taxa_level == "Class"){
    data <- subset(raw_data, Class == Taxa_picked)
  }
  if(Taxa_level == "Order"){
    data <- subset(raw_data, Order == Taxa_picked)
  }
  if(Taxa_level == "Family"){
    data <- subset(raw_data, Family == Taxa_picked)
  }
  if(Taxa_level == "Genus"){
    data <- subset(raw_data, Genus == Taxa_picked)
  }
  if(Taxa_level == "Species"){
    data <- subset(raw_data, Species == Taxa_picked)
  }
}  ### End of Taxa filter loop


## Calculate protein group numbers per sample
protein_group_count <- apply(data[,24:ncol(data)],2,function(x) sum(x > 0, na.rm = TRUE))
protein_group_summed_intensity <- colSums(data[,24:ncol(raw_data)], na.rm=TRUE)
Sample_info <- as.data.frame((cbind(colnames(data)[24:ncol(data)],protein_group_count,protein_group_summed_intensity)))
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


##### Calculate relative abundance, number and relative number of protein groups
data_abundance <- data[,c(2,24:ncol(data))]

## Relative abundance
data_rel_abundance <- data_abundance
for(i in 2:ncol(data_rel_abundance)){
  data_rel_abundance[,i] <- 100*data_rel_abundance[,i]/sum(data_rel_abundance[,i], na.rm = TRUE)
}

## Merge data
data_rel_abundance_2 <- merge(data[,1:23],data_rel_abundance, by= "Protein_group_number")
data_rel_abundance_2 <- data_rel_abundance_2[,c(2,1,3:ncol(data_rel_abundance_2))]

### Count data
data_count <- data
data_count[,24:ncol(data_count)] <- data_count[,24:ncol(data_count)] %>% mutate_if(is.numeric, ~1 * (. != 0))

### Get all Taxa 
Superkingdom_taxa <- unique(data$Superkingdom)
Phylum_taxa <- unique(data$Phylum)
Class_taxa <- unique(data$Class)
Order_taxa <- unique(data$Order)
Family_taxa <- unique(data$Family)
Genus_taxa <- unique(data$Genus)
Species_taxa <-unique(data$Species)

#####################################################################
#####################################################################
##### Superkingdom
#####
#####################################################################

dir.create(path=paste(results_file,"/Superkingdom/",sep=""))
results_file_Superkingdom <- paste(results_file,"/Superkingdom",sep="")

Superkingdom_abundance <- data[1:length(Superkingdom_taxa),c(2,24:ncol(data))]
Superkingdom_abundance[,2:ncol(Superkingdom_abundance)] <- ""
colnames(Superkingdom_abundance) [1] <- "Superkingdom"
Superkingdom_rel_abundance <- Superkingdom_abundance
Superkingdom_count <- Superkingdom_abundance

### Loop through taxa
for(i in 1:length(Superkingdom_taxa)){
  ### Get taxa
  taxa_i <- Superkingdom_taxa[i]
  
  ## mashine friendly pathway name
  taxa_name_i <- gsub(punct,"_",taxa_i)
  taxa_name_i <- gsub("\\s","_",taxa_name_i)
  
  ### Add taxa to result files
  Superkingdom_abundance[i,1] <- taxa_i
  Superkingdom_rel_abundance[i,1] <- taxa_i
  Superkingdom_count[i,1] <- taxa_i
  
  ### all pathway info
  Superkingdom_abundance[i,2:ncol(Superkingdom_abundance)] <- colSums(subset(data, Superkingdom== taxa_i)[,24:ncol(data)], na.rm = TRUE)
  Superkingdom_rel_abundance[i,2:ncol(Superkingdom_rel_abundance)] <- colSums(subset(data_rel_abundance_2, Superkingdom== taxa_i)[,24:ncol(data_rel_abundance_2)], na.rm = TRUE)
  Superkingdom_count[i,2:ncol(Superkingdom_count)] <- colSums(subset(data_count, Superkingdom== taxa_i)[,24:ncol(data_count)], na.rm = TRUE)
  
  ###
  data_abundance_i <- subset(data, Superkingdom== taxa_i)
  data_rel_abundance_i <- subset(data_rel_abundance_2, Superkingdom== taxa_i)
  
  ### Export files only if large enough numbers of protein groups are present
  if(as.numeric(length(data_abundance_i[,1])) >= min_number_pg){
    
    #### Get column names for wide 
    col_names_i <- paste(data_abundance_i$Protein_group_number,"_",data_abundance_i$KO,"_", data_abundance_i$Discription, sep ="")
    
    ### Get wide data; transpose, add group data and order 
    # Abundance
    data_abundance_wide_i <- as.data.frame(cbind(colnames(data_abundance_i)[24:ncol(data_abundance_i)],
                                                 t(data_abundance_i[,24:ncol(data_abundance_i)])), stringsAsFactors = FALSE)
    
    colnames(data_abundance_wide_i) <- c("Sample",col_names_i)
    data_abundance_wide_i_2 <- merge(Sample_groups,data_abundance_wide_i, by="Sample")
    
    # Relative abundance
    data_rel_abundance_wide_i <- as.data.frame(cbind(colnames(data_rel_abundance_i)[24:ncol(data_rel_abundance_i)],
                                                     t(data_rel_abundance_i[,24:ncol(data_rel_abundance_i)])), stringsAsFactors = FALSE)
    
    colnames(data_rel_abundance_wide_i) <- c("Sample",col_names_i)
    data_rel_abundace_wide_i_2 <- merge(Sample_groups,data_rel_abundance_wide_i, by="Sample")
    
    #### Export data
    # write results
    write.csv(data_abundance_i, file.path(results_file_Superkingdom , paste(Export_name,"-",taxa_name_i,"-intensities",".csv", sep="")), row.names=F)
    write.csv(data_abundance_wide_i_2, file.path(results_file_Superkingdom, paste("Data_wide-",Export_name,"-",taxa_name_i,"-intensities",".csv", sep="")), row.names=F)
    write.csv(data_rel_abundance_i, file.path(results_file_Superkingdom , paste(Export_name,"-",taxa_name_i,"-relative_intensities",".csv", sep="")), row.names=F)
    write.csv(data_rel_abundace_wide_i_2, file.path(results_file_Superkingdom, paste("Data_wide-",Export_name,"-",taxa_name_i,"-relative_intensities",".csv", sep="")), row.names=F)
  }
  
} ### End of taxa loop


### Superkingdom abundance
Data_Superkingdom_abundance <- as.data.frame(cbind(colnames(Superkingdom_abundance)[2:ncol(Superkingdom_abundance)],
                                                   t(Superkingdom_abundance[,2:ncol(Superkingdom_abundance)])), stringsAsFactors = FALSE)
colnames(Data_Superkingdom_abundance) <-c("Sample",Superkingdom_taxa)
Data_Superkingdom_abundance <- merge(Sample_groups, Data_Superkingdom_abundance, by="Sample")
Data_Superkingdom_abundance <- merge(Sample_info[,c(1,4)], Data_Superkingdom_abundance, by="Sample")
Data_Superkingdom_abundance <- Data_Superkingdom_abundance[order(Data_Superkingdom_abundance$ID),]
rownames(Data_Superkingdom_abundance) <- 1:nrow(Data_Superkingdom_abundance)
Data_Superkingdom_abundance <- Data_Superkingdom_abundance[,-2]


### Superkingdom rel abundance
Data_Superkingdom_rel_abundance <- as.data.frame(cbind(colnames(Superkingdom_rel_abundance)[2:ncol(Superkingdom_rel_abundance)],
                                                       t(Superkingdom_rel_abundance[,2:ncol(Superkingdom_rel_abundance)])), stringsAsFactors = FALSE)
colnames(Data_Superkingdom_rel_abundance) <-c("Sample",Superkingdom_taxa)
Data_Superkingdom_rel_abundance <- merge(Sample_groups, Data_Superkingdom_rel_abundance, by="Sample")
Data_Superkingdom_rel_abundance <- merge(Sample_info[,c(1,4)], Data_Superkingdom_rel_abundance, by="Sample")
Data_Superkingdom_rel_abundance <- Data_Superkingdom_rel_abundance[order(Data_Superkingdom_rel_abundance$ID),]
rownames(Data_Superkingdom_rel_abundance) <- 1:nrow(Data_Superkingdom_rel_abundance)
Data_Superkingdom_rel_abundance <- Data_Superkingdom_rel_abundance[,-2]

### Superkingdom protein group number
Data_Superkingdom_count <- as.data.frame(cbind(colnames(Superkingdom_count)[2:ncol(Superkingdom_count)],
                                               t(Superkingdom_count[,2:ncol(Superkingdom_count)])), stringsAsFactors = FALSE)
colnames(Data_Superkingdom_count) <-c("Sample",Superkingdom_taxa)
Data_Superkingdom_count <- merge(Sample_groups, Data_Superkingdom_count, by="Sample")
Data_Superkingdom_count <- merge(Sample_info[,c(1,4)], Data_Superkingdom_count, by="Sample")
Data_Superkingdom_count <- Data_Superkingdom_count[order(Data_Superkingdom_count$ID),]
rownames(Data_Superkingdom_count) <- 1:nrow(Data_Superkingdom_count)
Data_Superkingdom_count <- Data_Superkingdom_count[,-2]

### Superkingdom relative protein group number
Superkingdom_rel_count <- Superkingdom_count
for(i in 2: ncol(Superkingdom_count)){
  Superkingdom_rel_count[,i] <- as.numeric(Superkingdom_rel_count[,i])
  Superkingdom_rel_count[,i] <- 100 * Superkingdom_rel_count[,i]/sum(Superkingdom_rel_count[,i], na.rm = TRUE)
}


Data_Superkingdom_rel_count <- as.data.frame(cbind(colnames(Superkingdom_rel_count)[2:ncol(Superkingdom_rel_count)],
                                                   t(Superkingdom_rel_count[,2:ncol(Superkingdom_rel_count)])), stringsAsFactors = FALSE)
colnames(Data_Superkingdom_rel_count) <-c("Sample",Superkingdom_taxa)
Data_Superkingdom_rel_count <- merge(Sample_groups, Data_Superkingdom_rel_count, by="Sample")
Data_Superkingdom_rel_count <- merge(Sample_info[,c(1,4)], Data_Superkingdom_rel_count, by="Sample")
Data_Superkingdom_rel_count <- Data_Superkingdom_rel_count[order(Data_Superkingdom_rel_count$ID),]
rownames(Data_Superkingdom_rel_count) <- 1:nrow(Data_Superkingdom_rel_count)
Data_Superkingdom_rel_count <- Data_Superkingdom_rel_count[,-2]

#### Plotting
# format data
for(i in 3: ncol(Data_Superkingdom_rel_abundance)){
  Data_Superkingdom_rel_abundance[,i] <- as.numeric(Data_Superkingdom_rel_abundance[,i])
}
for(i in 3: ncol(Data_Superkingdom_rel_count)){
  Data_Superkingdom_rel_count[,i] <- as.numeric(Data_Superkingdom_rel_count[,i])
}

# rel intensity
plot_rel_abundance <- reshape2::melt(Data_Superkingdom_rel_abundance)
plot_rel_abundance <- plot_rel_abundance[order(plot_rel_abundance$Group),]
rownames(plot_rel_abundance) <- 1:nrow(plot_rel_abundance)

# rel number
plot_rel_number <- reshape2::melt(Data_Superkingdom_rel_count)
plot_rel_number <- plot_rel_number[order(plot_rel_number$Group),]
rownames(plot_rel_number) <- 1:nrow(plot_rel_number)


## Plot bar chart 
plot_title <- gsub("_"," ",Export_name)

## Make colur palette
n <- as.numeric(length(Superkingdom_taxa))
colrs <- brewer.pal.info[brewer.pal.info$colorblind == TRUE, ]
col_vec = unlist(mapply(brewer.pal, colrs$maxcolors, rownames(colrs)))
col <- sample(col_vec, n)
col <-(col_vec)[1:n]

### Plot relative abundance

p <- ggplot(plot_rel_abundance, aes(x=Sample, y= value, fill=variable)) + 
  geom_bar(stat="identity",width = 0.6,
           colour="black", # Use black outlines,
           size=.3) +    # Thinner lines
  #scale_fill_manual(values= col) + 
  theme_bw()

p <- p + xlab("Sample") +
  ylab("Relative intensity (%)") +
  ggtitle(plot_title) +
  guides(fill=guide_legend(title="Superkingdom"))+
  theme(axis.text.x = element_text(colour="Black",size=10,angle=-45,hjust=0,vjust=0.5,face="bold"),
        axis.text.y = element_text(colour="black",size=10,angle=0,hjust=1,vjust=0.5,face="bold"),  
        axis.title.x = element_text(colour="Black",size=12,angle=0,hjust=0.5,vjust=-1,face="bold"),
        axis.title.y = element_text(colour="Black",size=12,angle=90,hjust=0.5,vjust=1,face="bold"),
        panel.grid.minor.x = element_blank(),panel.grid.major.x = element_blank(),
        plot.title = element_text(colour="black",size=16,angle=0,hjust=0.5,vjust=2,face="bold"),
        legend.title = element_text(colour="black",size=12,angle=0,hjust=0,vjust=0,face="bold"),
        legend.text = element_text(colour="black",size=10,angle=0,hjust=0,vjust=0.5,face="bold"),
        legend.position="bottom", legend.direction="vertical",
        strip.text.x = element_text(size = 10,face="bold" ),
        panel.background = element_rect(fill = Background_colour))

p <- p + facet_wrap(~ Group, scales="free_x")

print(p)

ggsave(path= results_file, filename= paste("Superkingdom-relative_abundance-",Export_name,".emf",sep=""), width = plot_width ,height = plot_height ,units = c("cm"))
ggsave(path= results_file, filename= paste("Superkingdom-relative_abundance-",Export_name,".pdf",sep=""), width = plot_width ,height = plot_height ,units = c("cm"))


h <- ggplot(plot_rel_number, aes(x=Sample, y= value, fill=variable)) + 
  geom_bar(stat="identity",width = 0.6,
           colour="black", # Use black outlines,
           size=.3) +    # Thinner lines
  #scale_fill_manual(values= col) + 
  theme_bw()

h <- h + xlab("Sample") +
  ylab("Relative number of protein groups (%)") +
  ggtitle(plot_title) +
  guides(fill=guide_legend(title="Superkingdom"))+
  theme(axis.text.x = element_text(colour="Black",size=10,angle=-45,hjust=0,vjust=0.5,face="bold"),
        axis.text.y = element_text(colour="black",size=10,angle=0,hjust=1,vjust=0.5,face="bold"),  
        axis.title.x = element_text(colour="Black",size=12,angle=0,hjust=0.5,vjust=-1,face="bold"),
        axis.title.y = element_text(colour="Black",size=12,angle=90,hjust=0.5,vjust=1,face="bold"),
        panel.grid.minor.x = element_blank(),panel.grid.major.x = element_blank(),
        plot.title = element_text(colour="black",size=16,angle=0,hjust=0.5,vjust=2,face="bold"),
        legend.title = element_text(colour="black",size=12,angle=0,hjust=0,vjust=0,face="bold"),
        legend.text = element_text(colour="black",size=10,angle=0,hjust=0,vjust=0.5,face="bold"),
        legend.position="bottom", legend.direction="vertical",
        strip.text.x = element_text(size = 10,face="bold" ),
        panel.background = element_rect(fill = Background_colour))

h <- h + facet_wrap(~ Group, scales="free_x")

print(h)

ggsave(path= results_file, filename= paste("Superkingdom-relative_pg_numbers-",Export_name,".emf",sep=""), width = plot_width ,height = plot_height ,units = c("cm"))
ggsave(path= results_file, filename= paste("Superkingdom-relative_pg_numbers-",Export_name,".pdf",sep=""), width = plot_width ,height = plot_height ,units = c("cm"))


#### Export all Superkingdom data
write.csv(Data_Superkingdom_abundance, file.path(results_file , paste("Superkingdom-",Export_name,"-intensities",".csv", sep="")), row.names=F)
write.csv(Data_Superkingdom_rel_abundance, file.path(results_file , paste("Superkingdom-",Export_name,"-relative_intensities",".csv", sep="")), row.names=F)
write.csv(Data_Superkingdom_count, file.path(results_file , paste("Superkingdom-",Export_name,"-pg_numbers",".csv", sep="")), row.names=F)
write.csv(Data_Superkingdom_rel_count, file.path(results_file , paste("Superkingdom-",Export_name,"-relative_pg_nuumbers",".csv", sep="")), row.names=F)

######################################################################################
######################################################################################
######################################################################################

#####################################################################
#####################################################################
##### Phylum
#####
#####################################################################

dir.create(path=paste(results_file,"/Phylum/",sep=""))
results_file_Phylum <- paste(results_file,"/Phylum",sep="")

Phylum_abundance <- data[1:length(Phylum_taxa),c(2,24:ncol(data))]
Phylum_abundance[,2:ncol(Phylum_abundance)] <- ""
colnames(Phylum_abundance) [1] <- "Phylum"
Phylum_rel_abundance <- Phylum_abundance
Phylum_count <- Phylum_abundance

### Loop through taxa
for(i in 1:length(Phylum_taxa)){
  ### Get taxa
  taxa_i <- Phylum_taxa[i]
  
  ## mashine friendly pathway name
  taxa_name_i <- gsub(punct,"_",taxa_i)
  taxa_name_i <- gsub("\\s","_",taxa_name_i)
  
  ### Add taxa to result files
  Phylum_abundance[i,1] <- taxa_i
  Phylum_rel_abundance[i,1] <- taxa_i
  Phylum_count[i,1] <- taxa_i
  
  ### all pathway info
  Phylum_abundance[i,2:ncol(Phylum_abundance)] <- colSums(subset(data, Phylum== taxa_i)[,24:ncol(data)], na.rm = TRUE)
  Phylum_rel_abundance[i,2:ncol(Phylum_rel_abundance)] <- colSums(subset(data_rel_abundance_2, Phylum== taxa_i)[,24:ncol(data_rel_abundance_2)], na.rm = TRUE)
  Phylum_count[i,2:ncol(Phylum_count)] <- colSums(subset(data_count, Phylum== taxa_i)[,24:ncol(data_count)], na.rm = TRUE)
  
  ###
  data_abundance_i <- subset(data, Phylum== taxa_i)
  data_rel_abundance_i <- subset(data_rel_abundance_2, Phylum== taxa_i)
  
  ### Export files only if large enough numbers of protein groups are present
  if(as.numeric(length(data_abundance_i[,1])) >= min_number_pg){
    
    #### Get column names for wide 
    col_names_i <- paste(data_abundance_i$Protein_group_number,"_",data_abundance_i$KO,"_", data_abundance_i$Discription, sep ="")
    
    ### Get wide data; transpose, add group data and order 
    # Abundance
    data_abundance_wide_i <- as.data.frame(cbind(colnames(data_abundance_i)[24:ncol(data_abundance_i)],
                                                 t(data_abundance_i[,24:ncol(data_abundance_i)])), stringsAsFactors = FALSE)
    
    colnames(data_abundance_wide_i) <- c("Sample",col_names_i)
    data_abundance_wide_i_2 <- merge(Sample_groups,data_abundance_wide_i, by="Sample")
    
    # Relative abundance
    data_rel_abundance_wide_i <- as.data.frame(cbind(colnames(data_rel_abundance_i)[24:ncol(data_rel_abundance_i)],
                                                     t(data_rel_abundance_i[,24:ncol(data_rel_abundance_i)])), stringsAsFactors = FALSE)
    
    colnames(data_rel_abundance_wide_i) <- c("Sample",col_names_i)
    data_rel_abundace_wide_i_2 <- merge(Sample_groups,data_rel_abundance_wide_i, by="Sample")
    
    #### Export data
    # write results
    write.csv(data_abundance_i, file.path(results_file_Phylum , paste(Export_name,"-",taxa_name_i,"-intensities",".csv", sep="")), row.names=F)
    write.csv(data_abundance_wide_i_2, file.path(results_file_Phylum, paste("Data_wide-",Export_name,"-",taxa_name_i,"-intensities",".csv", sep="")), row.names=F)
    write.csv(data_rel_abundance_i, file.path(results_file_Phylum , paste(Export_name,"-",taxa_name_i,"-relative_intensities",".csv", sep="")), row.names=F)
    write.csv(data_rel_abundace_wide_i_2, file.path(results_file_Phylum, paste("Data_wide-",Export_name,"-",taxa_name_i,"-relative_intensities",".csv", sep="")), row.names=F)
  }
  
} ### End of taxa loop


### Phylum abundance
Data_Phylum_abundance <- as.data.frame(cbind(colnames(Phylum_abundance)[2:ncol(Phylum_abundance)],
                                             t(Phylum_abundance[,2:ncol(Phylum_abundance)])), stringsAsFactors = FALSE)
colnames(Data_Phylum_abundance) <-c("Sample",Phylum_taxa)
Data_Phylum_abundance <- merge(Sample_groups, Data_Phylum_abundance, by="Sample")
Data_Phylum_abundance <- merge(Sample_info[,c(1,4)], Data_Phylum_abundance, by="Sample")
Data_Phylum_abundance <- Data_Phylum_abundance[order(Data_Phylum_abundance$ID),]
rownames(Data_Phylum_abundance) <- 1:nrow(Data_Phylum_abundance)
Data_Phylum_abundance <- Data_Phylum_abundance[,-2]


### Phylum rel abundance
Data_Phylum_rel_abundance <- as.data.frame(cbind(colnames(Phylum_rel_abundance)[2:ncol(Phylum_rel_abundance)],
                                                 t(Phylum_rel_abundance[,2:ncol(Phylum_rel_abundance)])), stringsAsFactors = FALSE)
colnames(Data_Phylum_rel_abundance) <-c("Sample",Phylum_taxa)
Data_Phylum_rel_abundance <- merge(Sample_groups, Data_Phylum_rel_abundance, by="Sample")
Data_Phylum_rel_abundance <- merge(Sample_info[,c(1,4)], Data_Phylum_rel_abundance, by="Sample")
Data_Phylum_rel_abundance <- Data_Phylum_rel_abundance[order(Data_Phylum_rel_abundance$ID),]
rownames(Data_Phylum_rel_abundance) <- 1:nrow(Data_Phylum_rel_abundance)
Data_Phylum_rel_abundance <- Data_Phylum_rel_abundance[,-2]

### Phylum protein group number
Data_Phylum_count <- as.data.frame(cbind(colnames(Phylum_count)[2:ncol(Phylum_count)],
                                         t(Phylum_count[,2:ncol(Phylum_count)])), stringsAsFactors = FALSE)
colnames(Data_Phylum_count) <-c("Sample",Phylum_taxa)
Data_Phylum_count <- merge(Sample_groups, Data_Phylum_count, by="Sample")
Data_Phylum_count <- merge(Sample_info[,c(1,4)], Data_Phylum_count, by="Sample")
Data_Phylum_count <- Data_Phylum_count[order(Data_Phylum_count$ID),]
rownames(Data_Phylum_count) <- 1:nrow(Data_Phylum_count)
Data_Phylum_count <- Data_Phylum_count[,-2]

### Phylum relative protein group number
Phylum_rel_count <- Phylum_count
for(i in 2: ncol(Phylum_count)){
  Phylum_rel_count[,i] <- as.numeric(Phylum_rel_count[,i])
  Phylum_rel_count[,i] <- 100 * Phylum_rel_count[,i]/sum(Phylum_rel_count[,i], na.rm = TRUE)
}


Data_Phylum_rel_count <- as.data.frame(cbind(colnames(Phylum_rel_count)[2:ncol(Phylum_rel_count)],
                                             t(Phylum_rel_count[,2:ncol(Phylum_rel_count)])), stringsAsFactors = FALSE)
colnames(Data_Phylum_rel_count) <-c("Sample",Phylum_taxa)
Data_Phylum_rel_count <- merge(Sample_groups, Data_Phylum_rel_count, by="Sample")
Data_Phylum_rel_count <- merge(Sample_info[,c(1,4)], Data_Phylum_rel_count, by="Sample")
Data_Phylum_rel_count <- Data_Phylum_rel_count[order(Data_Phylum_rel_count$ID),]
rownames(Data_Phylum_rel_count) <- 1:nrow(Data_Phylum_rel_count)
Data_Phylum_rel_count <- Data_Phylum_rel_count[,-2]

#### Plotting
# format data
for(i in 3: ncol(Data_Phylum_rel_abundance)){
  Data_Phylum_rel_abundance[,i] <- as.numeric(Data_Phylum_rel_abundance[,i])
}
for(i in 3: ncol(Data_Phylum_rel_count)){
  Data_Phylum_rel_count[,i] <- as.numeric(Data_Phylum_rel_count[,i])
}

# rel intensity
plot_rel_abundance <- reshape2::melt(Data_Phylum_rel_abundance)
plot_rel_abundance <- plot_rel_abundance[order(plot_rel_abundance$Group),]
rownames(plot_rel_abundance) <- 1:nrow(plot_rel_abundance)

# rel number
plot_rel_number <- reshape2::melt(Data_Phylum_rel_count)
plot_rel_number <- plot_rel_number[order(plot_rel_number$Group),]
rownames(plot_rel_number) <- 1:nrow(plot_rel_number)


## Plot bar chart 
plot_title <- gsub("_"," ",Export_name)

## Make colur palette
n <- as.numeric(length(Phylum_taxa))
colrs <- brewer.pal.info[brewer.pal.info$colorblind == TRUE, ]
col_vec = unlist(mapply(brewer.pal, colrs$maxcolors, rownames(colrs)))
col <- sample(col_vec, n)
col <-(col_vec)[1:n]

### Plot relative abundance

p <- ggplot(plot_rel_abundance, aes(x=Sample, y= value, fill=variable)) + 
  geom_bar(stat="identity",width = 0.6,
           colour="black", # Use black outlines,
           size=.3) +    # Thinner lines
  #scale_fill_manual(values= col) + 
  theme_bw()

p <- p + xlab("Sample") +
  ylab("Relative intensity (%)") +
  ggtitle(plot_title) +
  guides(fill=guide_legend(title="Phylum"))+
  theme(axis.text.x = element_text(colour="Black",size=10,angle=-45,hjust=0,vjust=0.5,face="bold"),
        axis.text.y = element_text(colour="black",size=10,angle=0,hjust=1,vjust=0.5,face="bold"),  
        axis.title.x = element_text(colour="Black",size=12,angle=0,hjust=0.5,vjust=-1,face="bold"),
        axis.title.y = element_text(colour="Black",size=12,angle=90,hjust=0.5,vjust=1,face="bold"),
        panel.grid.minor.x = element_blank(),panel.grid.major.x = element_blank(),
        plot.title = element_text(colour="black",size=16,angle=0,hjust=0.5,vjust=2,face="bold"),
        legend.title = element_text(colour="black",size=12,angle=0,hjust=0,vjust=0,face="bold"),
        legend.text = element_text(colour="black",size=10,angle=0,hjust=0,vjust=0.5,face="bold"),
        legend.position="bottom", legend.direction="vertical",
        strip.text.x = element_text(size = 10,face="bold" ),
        panel.background = element_rect(fill = Background_colour))

p <- p + facet_wrap(~ Group, scales="free_x")

print(p)

ggsave(path= results_file, filename= paste("Phylum-relative_abundance-",Export_name,".emf",sep=""), width = plot_width ,height = plot_height ,units = c("cm"))
ggsave(path= results_file, filename= paste("Phylum-relative_abundance-",Export_name,".pdf",sep=""), width = plot_width ,height = plot_height ,units = c("cm"))


h <- ggplot(plot_rel_number, aes(x=Sample, y= value, fill=variable)) + 
  geom_bar(stat="identity",width = 0.6,
           colour="black", # Use black outlines,
           size=.3) +    # Thinner lines
  #scale_fill_manual(values= col) + 
  theme_bw()

h <- h + xlab("Sample") +
  ylab("Relative number of protein groups (%)") +
  ggtitle(plot_title) +
  guides(fill=guide_legend(title="Phylum"))+
  theme(axis.text.x = element_text(colour="Black",size=10,angle=-45,hjust=0,vjust=0.5,face="bold"),
        axis.text.y = element_text(colour="black",size=10,angle=0,hjust=1,vjust=0.5,face="bold"),  
        axis.title.x = element_text(colour="Black",size=12,angle=0,hjust=0.5,vjust=-1,face="bold"),
        axis.title.y = element_text(colour="Black",size=12,angle=90,hjust=0.5,vjust=1,face="bold"),
        panel.grid.minor.x = element_blank(),panel.grid.major.x = element_blank(),
        plot.title = element_text(colour="black",size=16,angle=0,hjust=0.5,vjust=2,face="bold"),
        legend.title = element_text(colour="black",size=12,angle=0,hjust=0,vjust=0,face="bold"),
        legend.text = element_text(colour="black",size=10,angle=0,hjust=0,vjust=0.5,face="bold"),
        legend.position="bottom", legend.direction="vertical",
        strip.text.x = element_text(size = 10,face="bold" ),
        panel.background = element_rect(fill = Background_colour))

h <- h + facet_wrap(~ Group, scales="free_x")

print(h)

ggsave(path= results_file, filename= paste("Phylum-relative_pg_numbers-",Export_name,".emf",sep=""), width = plot_width ,height = plot_height ,units = c("cm"))
ggsave(path= results_file, filename= paste("Phylum-relative_pg_numbers-",Export_name,".pdf",sep=""), width = plot_width ,height = plot_height ,units = c("cm"))


#### Export all Phylum data
write.csv(Data_Phylum_abundance, file.path(results_file , paste("Phylum-",Export_name,"-intensities",".csv", sep="")), row.names=F)
write.csv(Data_Phylum_rel_abundance, file.path(results_file , paste("Phylum-",Export_name,"-relative_intensities",".csv", sep="")), row.names=F)
write.csv(Data_Phylum_count, file.path(results_file , paste("Phylum-",Export_name,"-pg_numbers",".csv", sep="")), row.names=F)
write.csv(Data_Phylum_rel_count, file.path(results_file , paste("Phylum-",Export_name,"-relative_pg_nuumbers",".csv", sep="")), row.names=F)

######################################################################################
######################################################################################
######################################################################################


#####################################################################
#####################################################################
##### Class
#####
#####################################################################

dir.create(path=paste(results_file,"/Class/",sep=""))
results_file_Class <- paste(results_file,"/Class",sep="")

Class_abundance <- data[1:length(Class_taxa),c(2,24:ncol(data))]
Class_abundance[,2:ncol(Class_abundance)] <- ""
colnames(Class_abundance) [1] <- "Class"
Class_rel_abundance <- Class_abundance
Class_count <- Class_abundance

### Loop through taxa
for(i in 1:length(Class_taxa)){
  ### Get taxa
  taxa_i <- Class_taxa[i]
  
  ## mashine friendly pathway name
  taxa_name_i <- gsub(punct,"_",taxa_i)
  taxa_name_i <- gsub("\\s","_",taxa_name_i)
  
  ### Add taxa to result files
  Class_abundance[i,1] <- taxa_i
  Class_rel_abundance[i,1] <- taxa_i
  Class_count[i,1] <- taxa_i
  
  ### all pathway info
  Class_abundance[i,2:ncol(Class_abundance)] <- colSums(subset(data, Class== taxa_i)[,24:ncol(data)], na.rm = TRUE)
  Class_rel_abundance[i,2:ncol(Class_rel_abundance)] <- colSums(subset(data_rel_abundance_2, Class== taxa_i)[,24:ncol(data_rel_abundance_2)], na.rm = TRUE)
  Class_count[i,2:ncol(Class_count)] <- colSums(subset(data_count, Class== taxa_i)[,24:ncol(data_count)], na.rm = TRUE)
  
  ###
  data_abundance_i <- subset(data, Class== taxa_i)
  data_rel_abundance_i <- subset(data_rel_abundance_2, Class== taxa_i)
  
  ### Export files only if large enough numbers of protein groups are present
  if(as.numeric(length(data_abundance_i[,1])) >= min_number_pg){
    
    #### Get column names for wide 
    col_names_i <- paste(data_abundance_i$Protein_group_number,"_",data_abundance_i$KO,"_", data_abundance_i$Discription, sep ="")
    
    ### Get wide data; transpose, add group data and order 
    # Abundance
    data_abundance_wide_i <- as.data.frame(cbind(colnames(data_abundance_i)[24:ncol(data_abundance_i)],
                                                 t(data_abundance_i[,24:ncol(data_abundance_i)])), stringsAsFactors = FALSE)
    
    colnames(data_abundance_wide_i) <- c("Sample",col_names_i)
    data_abundance_wide_i_2 <- merge(Sample_groups,data_abundance_wide_i, by="Sample")
    
    # Relative abundance
    data_rel_abundance_wide_i <- as.data.frame(cbind(colnames(data_rel_abundance_i)[24:ncol(data_rel_abundance_i)],
                                                     t(data_rel_abundance_i[,24:ncol(data_rel_abundance_i)])), stringsAsFactors = FALSE)
    
    colnames(data_rel_abundance_wide_i) <- c("Sample",col_names_i)
    data_rel_abundace_wide_i_2 <- merge(Sample_groups,data_rel_abundance_wide_i, by="Sample")
    
    #### Export data
    # write results
    write.csv(data_abundance_i, file.path(results_file_Class , paste(Export_name,"-",taxa_name_i,"-intensities",".csv", sep="")), row.names=F)
    write.csv(data_abundance_wide_i_2, file.path(results_file_Class, paste("Data_wide-",Export_name,"-",taxa_name_i,"-intensities",".csv", sep="")), row.names=F)
    write.csv(data_rel_abundance_i, file.path(results_file_Class , paste(Export_name,"-",taxa_name_i,"-relative_intensities",".csv", sep="")), row.names=F)
    write.csv(data_rel_abundace_wide_i_2, file.path(results_file_Class, paste("Data_wide-",Export_name,"-",taxa_name_i,"-relative_intensities",".csv", sep="")), row.names=F)
  }
  
} ### End of taxa loop


### Class abundance
Data_Class_abundance <- as.data.frame(cbind(colnames(Class_abundance)[2:ncol(Class_abundance)],
                                            t(Class_abundance[,2:ncol(Class_abundance)])), stringsAsFactors = FALSE)
colnames(Data_Class_abundance) <-c("Sample",Class_taxa)
Data_Class_abundance <- merge(Sample_groups, Data_Class_abundance, by="Sample")
Data_Class_abundance <- merge(Sample_info[,c(1,4)], Data_Class_abundance, by="Sample")
Data_Class_abundance <- Data_Class_abundance[order(Data_Class_abundance$ID),]
rownames(Data_Class_abundance) <- 1:nrow(Data_Class_abundance)
Data_Class_abundance <- Data_Class_abundance[,-2]


### Class rel abundance
Data_Class_rel_abundance <- as.data.frame(cbind(colnames(Class_rel_abundance)[2:ncol(Class_rel_abundance)],
                                                t(Class_rel_abundance[,2:ncol(Class_rel_abundance)])), stringsAsFactors = FALSE)
colnames(Data_Class_rel_abundance) <-c("Sample",Class_taxa)
Data_Class_rel_abundance <- merge(Sample_groups, Data_Class_rel_abundance, by="Sample")
Data_Class_rel_abundance <- merge(Sample_info[,c(1,4)], Data_Class_rel_abundance, by="Sample")
Data_Class_rel_abundance <- Data_Class_rel_abundance[order(Data_Class_rel_abundance$ID),]
rownames(Data_Class_rel_abundance) <- 1:nrow(Data_Class_rel_abundance)
Data_Class_rel_abundance <- Data_Class_rel_abundance[,-2]

### Class protein group number
Data_Class_count <- as.data.frame(cbind(colnames(Class_count)[2:ncol(Class_count)],
                                        t(Class_count[,2:ncol(Class_count)])), stringsAsFactors = FALSE)
colnames(Data_Class_count) <-c("Sample",Class_taxa)
Data_Class_count <- merge(Sample_groups, Data_Class_count, by="Sample")
Data_Class_count <- merge(Sample_info[,c(1,4)], Data_Class_count, by="Sample")
Data_Class_count <- Data_Class_count[order(Data_Class_count$ID),]
rownames(Data_Class_count) <- 1:nrow(Data_Class_count)
Data_Class_count <- Data_Class_count[,-2]

### Class relative protein group number
Class_rel_count <- Class_count
for(i in 2: ncol(Class_count)){
  Class_rel_count[,i] <- as.numeric(Class_rel_count[,i])
  Class_rel_count[,i] <- 100 * Class_rel_count[,i]/sum(Class_rel_count[,i], na.rm = TRUE)
}


Data_Class_rel_count <- as.data.frame(cbind(colnames(Class_rel_count)[2:ncol(Class_rel_count)],
                                            t(Class_rel_count[,2:ncol(Class_rel_count)])), stringsAsFactors = FALSE)
colnames(Data_Class_rel_count) <-c("Sample",Class_taxa)
Data_Class_rel_count <- merge(Sample_groups, Data_Class_rel_count, by="Sample")
Data_Class_rel_count <- merge(Sample_info[,c(1,4)], Data_Class_rel_count, by="Sample")
Data_Class_rel_count <- Data_Class_rel_count[order(Data_Class_rel_count$ID),]
rownames(Data_Class_rel_count) <- 1:nrow(Data_Class_rel_count)
Data_Class_rel_count <- Data_Class_rel_count[,-2]

#### Plotting
# format data
for(i in 3: ncol(Data_Class_rel_abundance)){
  Data_Class_rel_abundance[,i] <- as.numeric(Data_Class_rel_abundance[,i])
}
for(i in 3: ncol(Data_Class_rel_count)){
  Data_Class_rel_count[,i] <- as.numeric(Data_Class_rel_count[,i])
}

# rel intensity
plot_rel_abundance <- reshape2::melt(Data_Class_rel_abundance)
plot_rel_abundance <- plot_rel_abundance[order(plot_rel_abundance$Group),]
rownames(plot_rel_abundance) <- 1:nrow(plot_rel_abundance)

# rel number
plot_rel_number <- reshape2::melt(Data_Class_rel_count)
plot_rel_number <- plot_rel_number[order(plot_rel_number$Group),]
rownames(plot_rel_number) <- 1:nrow(plot_rel_number)


## Plot bar chart 
plot_title <- gsub("_"," ",Export_name)

## Make colur palette
n <- as.numeric(length(Class_taxa))
colrs <- brewer.pal.info[brewer.pal.info$colorblind == TRUE, ]
col_vec = unlist(mapply(brewer.pal, colrs$maxcolors, rownames(colrs)))
col <- sample(col_vec, n)
col <-(col_vec)[1:n]

### Plot relative abundance

p <- ggplot(plot_rel_abundance, aes(x=Sample, y= value, fill=variable)) + 
  geom_bar(stat="identity",width = 0.6,
           colour="black", # Use black outlines,
           size=.3) +    # Thinner lines
  #scale_fill_manual(values= col) + 
  theme_bw()

p <- p + xlab("Sample") +
  ylab("Relative intensity (%)") +
  ggtitle(plot_title) +
  guides(fill=guide_legend(title="Class"))+
  theme(axis.text.x = element_text(colour="Black",size=10,angle=-45,hjust=0,vjust=0.5,face="bold"),
        axis.text.y = element_text(colour="black",size=10,angle=0,hjust=1,vjust=0.5,face="bold"),  
        axis.title.x = element_text(colour="Black",size=12,angle=0,hjust=0.5,vjust=-1,face="bold"),
        axis.title.y = element_text(colour="Black",size=12,angle=90,hjust=0.5,vjust=1,face="bold"),
        panel.grid.minor.x = element_blank(),panel.grid.major.x = element_blank(),
        plot.title = element_text(colour="black",size=16,angle=0,hjust=0.5,vjust=2,face="bold"),
        legend.title = element_text(colour="black",size=12,angle=0,hjust=0,vjust=0,face="bold"),
        legend.text = element_text(colour="black",size=10,angle=0,hjust=0,vjust=0.5,face="bold"),
        legend.position="bottom", legend.direction="vertical",
        strip.text.x = element_text(size = 10,face="bold" ),
        panel.background = element_rect(fill = Background_colour))

p <- p + facet_wrap(~ Group, scales="free_x")

print(p)

ggsave(path= results_file, filename= paste("Class-relative_abundance-",Export_name,".emf",sep=""), width = plot_width ,height = plot_height ,units = c("cm"))
ggsave(path= results_file, filename= paste("Class-relative_abundance-",Export_name,".pdf",sep=""), width = plot_width ,height = plot_height ,units = c("cm"))


h <- ggplot(plot_rel_number, aes(x=Sample, y= value, fill=variable)) + 
  geom_bar(stat="identity",width = 0.6,
           colour="black", # Use black outlines,
           size=.3) +    # Thinner lines
  #scale_fill_manual(values= col) + 
  theme_bw()

h <- h + xlab("Sample") +
  ylab("Relative number of protein groups (%)") +
  ggtitle(plot_title) +
  guides(fill=guide_legend(title="Class"))+
  theme(axis.text.x = element_text(colour="Black",size=10,angle=-45,hjust=0,vjust=0.5,face="bold"),
        axis.text.y = element_text(colour="black",size=10,angle=0,hjust=1,vjust=0.5,face="bold"),  
        axis.title.x = element_text(colour="Black",size=12,angle=0,hjust=0.5,vjust=-1,face="bold"),
        axis.title.y = element_text(colour="Black",size=12,angle=90,hjust=0.5,vjust=1,face="bold"),
        panel.grid.minor.x = element_blank(),panel.grid.major.x = element_blank(),
        plot.title = element_text(colour="black",size=16,angle=0,hjust=0.5,vjust=2,face="bold"),
        legend.title = element_text(colour="black",size=12,angle=0,hjust=0,vjust=0,face="bold"),
        legend.text = element_text(colour="black",size=10,angle=0,hjust=0,vjust=0.5,face="bold"),
        legend.position="bottom", legend.direction="vertical",
        strip.text.x = element_text(size = 10,face="bold" ),
        panel.background = element_rect(fill = Background_colour))

h <- h + facet_wrap(~ Group, scales="free_x")

print(h)

ggsave(path= results_file, filename= paste("Class-relative_pg_numbers-",Export_name,".emf",sep=""), width = plot_width ,height = plot_height ,units = c("cm"))
ggsave(path= results_file, filename= paste("Class-relative_pg_numbers-",Export_name,".pdf",sep=""), width = plot_width ,height = plot_height ,units = c("cm"))


#### Export all Class data
write.csv(Data_Class_abundance, file.path(results_file , paste("Class-",Export_name,"-intensities",".csv", sep="")), row.names=F)
write.csv(Data_Class_rel_abundance, file.path(results_file , paste("Class-",Export_name,"-relative_intensities",".csv", sep="")), row.names=F)
write.csv(Data_Class_count, file.path(results_file , paste("Class-",Export_name,"-pg_numbers",".csv", sep="")), row.names=F)
write.csv(Data_Class_rel_count, file.path(results_file , paste("Class-",Export_name,"-relative_pg_nuumbers",".csv", sep="")), row.names=F)

######################################################################################
######################################################################################
######################################################################################

#####################################################################
#####################################################################
##### Order
#####
#####################################################################

dir.create(path=paste(results_file,"/Order/",sep=""))
results_file_Order <- paste(results_file,"/Order",sep="")

Order_abundance <- data[1:length(Order_taxa),c(2,24:ncol(data))]
Order_abundance[,2:ncol(Order_abundance)] <- ""
colnames(Order_abundance) [1] <- "Order"
Order_rel_abundance <- Order_abundance
Order_count <- Order_abundance

### Loop through taxa
for(i in 1:length(Order_taxa)){
  ### Get taxa
  taxa_i <- Order_taxa[i]
  
  ## mashine friendly pathway name
  taxa_name_i <- gsub(punct,"_",taxa_i)
  taxa_name_i <- gsub("\\s","_",taxa_name_i)
  
  ### Add taxa to result files
  Order_abundance[i,1] <- taxa_i
  Order_rel_abundance[i,1] <- taxa_i
  Order_count[i,1] <- taxa_i
  
  ### all pathway info
  Order_abundance[i,2:ncol(Order_abundance)] <- colSums(subset(data, Order== taxa_i)[,24:ncol(data)], na.rm = TRUE)
  Order_rel_abundance[i,2:ncol(Order_rel_abundance)] <- colSums(subset(data_rel_abundance_2, Order== taxa_i)[,24:ncol(data_rel_abundance_2)], na.rm = TRUE)
  Order_count[i,2:ncol(Order_count)] <- colSums(subset(data_count, Order== taxa_i)[,24:ncol(data_count)], na.rm = TRUE)
  
  ###
  data_abundance_i <- subset(data, Order== taxa_i)
  data_rel_abundance_i <- subset(data_rel_abundance_2, Order== taxa_i)
  
  ### Export files only if large enough numbers of protein groups are present
  if(as.numeric(length(data_abundance_i[,1])) >= min_number_pg){
    
    #### Get column names for wide 
    col_names_i <- paste(data_abundance_i$Protein_group_number,"_",data_abundance_i$KO,"_", data_abundance_i$Discription, sep ="")
    
    ### Get wide data; transpose, add group data and order 
    # Abundance
    data_abundance_wide_i <- as.data.frame(cbind(colnames(data_abundance_i)[24:ncol(data_abundance_i)],
                                                 t(data_abundance_i[,24:ncol(data_abundance_i)])), stringsAsFactors = FALSE)
    
    colnames(data_abundance_wide_i) <- c("Sample",col_names_i)
    data_abundance_wide_i_2 <- merge(Sample_groups,data_abundance_wide_i, by="Sample")
    
    # Relative abundance
    data_rel_abundance_wide_i <- as.data.frame(cbind(colnames(data_rel_abundance_i)[24:ncol(data_rel_abundance_i)],
                                                     t(data_rel_abundance_i[,24:ncol(data_rel_abundance_i)])), stringsAsFactors = FALSE)
    
    colnames(data_rel_abundance_wide_i) <- c("Sample",col_names_i)
    data_rel_abundace_wide_i_2 <- merge(Sample_groups,data_rel_abundance_wide_i, by="Sample")
    
    #### Export data
    # write results
    write.csv(data_abundance_i, file.path(results_file_Order , paste(Export_name,"-",taxa_name_i,"-intensities",".csv", sep="")), row.names=F)
    write.csv(data_abundance_wide_i_2, file.path(results_file_Order, paste("Data_wide-",Export_name,"-",taxa_name_i,"-intensities",".csv", sep="")), row.names=F)
    write.csv(data_rel_abundance_i, file.path(results_file_Order , paste(Export_name,"-",taxa_name_i,"-relative_intensities",".csv", sep="")), row.names=F)
    write.csv(data_rel_abundace_wide_i_2, file.path(results_file_Order, paste("Data_wide-",Export_name,"-",taxa_name_i,"-relative_intensities",".csv", sep="")), row.names=F)
  }
  
} ### End of taxa loop


### Order abundance
Data_Order_abundance <- as.data.frame(cbind(colnames(Order_abundance)[2:ncol(Order_abundance)],
                                            t(Order_abundance[,2:ncol(Order_abundance)])), stringsAsFactors = FALSE)
colnames(Data_Order_abundance) <-c("Sample",Order_taxa)
Data_Order_abundance <- merge(Sample_groups, Data_Order_abundance, by="Sample")
Data_Order_abundance <- merge(Sample_info[,c(1,4)], Data_Order_abundance, by="Sample")
Data_Order_abundance <- Data_Order_abundance[order(Data_Order_abundance$ID),]
rownames(Data_Order_abundance) <- 1:nrow(Data_Order_abundance)
Data_Order_abundance <- Data_Order_abundance[,-2]


### Order rel abundance
Data_Order_rel_abundance <- as.data.frame(cbind(colnames(Order_rel_abundance)[2:ncol(Order_rel_abundance)],
                                                t(Order_rel_abundance[,2:ncol(Order_rel_abundance)])), stringsAsFactors = FALSE)
colnames(Data_Order_rel_abundance) <-c("Sample",Order_taxa)
Data_Order_rel_abundance <- merge(Sample_groups, Data_Order_rel_abundance, by="Sample")
Data_Order_rel_abundance <- merge(Sample_info[,c(1,4)], Data_Order_rel_abundance, by="Sample")
Data_Order_rel_abundance <- Data_Order_rel_abundance[order(Data_Order_rel_abundance$ID),]
rownames(Data_Order_rel_abundance) <- 1:nrow(Data_Order_rel_abundance)
Data_Order_rel_abundance <- Data_Order_rel_abundance[,-2]

### Order protein group number
Data_Order_count <- as.data.frame(cbind(colnames(Order_count)[2:ncol(Order_count)],
                                        t(Order_count[,2:ncol(Order_count)])), stringsAsFactors = FALSE)
colnames(Data_Order_count) <-c("Sample",Order_taxa)
Data_Order_count <- merge(Sample_groups, Data_Order_count, by="Sample")
Data_Order_count <- merge(Sample_info[,c(1,4)], Data_Order_count, by="Sample")
Data_Order_count <- Data_Order_count[order(Data_Order_count$ID),]
rownames(Data_Order_count) <- 1:nrow(Data_Order_count)
Data_Order_count <- Data_Order_count[,-2]

### Order relative protein group number
Order_rel_count <- Order_count
for(i in 2: ncol(Order_count)){
  Order_rel_count[,i] <- as.numeric(Order_rel_count[,i])
  Order_rel_count[,i] <- 100 * Order_rel_count[,i]/sum(Order_rel_count[,i], na.rm = TRUE)
}


Data_Order_rel_count <- as.data.frame(cbind(colnames(Order_rel_count)[2:ncol(Order_rel_count)],
                                            t(Order_rel_count[,2:ncol(Order_rel_count)])), stringsAsFactors = FALSE)
colnames(Data_Order_rel_count) <-c("Sample",Order_taxa)
Data_Order_rel_count <- merge(Sample_groups, Data_Order_rel_count, by="Sample")
Data_Order_rel_count <- merge(Sample_info[,c(1,4)], Data_Order_rel_count, by="Sample")
Data_Order_rel_count <- Data_Order_rel_count[order(Data_Order_rel_count$ID),]
rownames(Data_Order_rel_count) <- 1:nrow(Data_Order_rel_count)
Data_Order_rel_count <- Data_Order_rel_count[,-2]

#### Plotting
# format data
for(i in 3: ncol(Data_Order_rel_abundance)){
  Data_Order_rel_abundance[,i] <- as.numeric(Data_Order_rel_abundance[,i])
}
for(i in 3: ncol(Data_Order_rel_count)){
  Data_Order_rel_count[,i] <- as.numeric(Data_Order_rel_count[,i])
}

# rel intensity
plot_rel_abundance <- reshape2::melt(Data_Order_rel_abundance)
plot_rel_abundance <- plot_rel_abundance[order(plot_rel_abundance$Group),]
rownames(plot_rel_abundance) <- 1:nrow(plot_rel_abundance)

# rel number
plot_rel_number <- reshape2::melt(Data_Order_rel_count)
plot_rel_number <- plot_rel_number[order(plot_rel_number$Group),]
rownames(plot_rel_number) <- 1:nrow(plot_rel_number)


## Plot bar chart 
plot_title <- gsub("_"," ",Export_name)

## Make colur palette
n <- as.numeric(length(Order_taxa))
colrs <- brewer.pal.info[brewer.pal.info$colorblind == TRUE, ]
col_vec = unlist(mapply(brewer.pal, colrs$maxcolors, rownames(colrs)))
col <- sample(col_vec, n)
col <-(col_vec)[1:n]

### Plot relative abundance

p <- ggplot(plot_rel_abundance, aes(x=Sample, y= value, fill=variable)) + 
  geom_bar(stat="identity",width = 0.6,
           colour="black", # Use black outlines,
           size=.3) +    # Thinner lines
  #scale_fill_manual(values= col) + 
  theme_bw()

p <- p + xlab("Sample") +
  ylab("Relative intensity (%)") +
  ggtitle(plot_title) +
  guides(fill=guide_legend(title="Order"))+
  theme(axis.text.x = element_text(colour="Black",size=10,angle=-45,hjust=0,vjust=0.5,face="bold"),
        axis.text.y = element_text(colour="black",size=10,angle=0,hjust=1,vjust=0.5,face="bold"),  
        axis.title.x = element_text(colour="Black",size=12,angle=0,hjust=0.5,vjust=-1,face="bold"),
        axis.title.y = element_text(colour="Black",size=12,angle=90,hjust=0.5,vjust=1,face="bold"),
        panel.grid.minor.x = element_blank(),panel.grid.major.x = element_blank(),
        plot.title = element_text(colour="black",size=16,angle=0,hjust=0.5,vjust=2,face="bold"),
        legend.title = element_text(colour="black",size=12,angle=0,hjust=0,vjust=0,face="bold"),
        legend.text = element_text(colour="black",size=10,angle=0,hjust=0,vjust=0.5,face="bold"),
        legend.position="bottom", legend.direction="vertical",
        strip.text.x = element_text(size = 10,face="bold" ),
        panel.background = element_rect(fill = Background_colour))

p <- p + facet_wrap(~ Group, scales="free_x")

print(p)

ggsave(path= results_file, filename= paste("Order-relative_abundance-",Export_name,".emf",sep=""), width = plot_width ,height = plot_height ,units = c("cm"))
ggsave(path= results_file, filename= paste("Order-relative_abundance-",Export_name,".pdf",sep=""), width = plot_width ,height = plot_height ,units = c("cm"))


h <- ggplot(plot_rel_number, aes(x=Sample, y= value, fill=variable)) + 
  geom_bar(stat="identity",width = 0.6,
           colour="black", # Use black outlines,
           size=.3) +    # Thinner lines
  #scale_fill_manual(values= col) + 
  theme_bw()

h <- h + xlab("Sample") +
  ylab("Relative number of protein groups (%)") +
  ggtitle(plot_title) +
  guides(fill=guide_legend(title="Order"))+
  theme(axis.text.x = element_text(colour="Black",size=10,angle=-45,hjust=0,vjust=0.5,face="bold"),
        axis.text.y = element_text(colour="black",size=10,angle=0,hjust=1,vjust=0.5,face="bold"),  
        axis.title.x = element_text(colour="Black",size=12,angle=0,hjust=0.5,vjust=-1,face="bold"),
        axis.title.y = element_text(colour="Black",size=12,angle=90,hjust=0.5,vjust=1,face="bold"),
        panel.grid.minor.x = element_blank(),panel.grid.major.x = element_blank(),
        plot.title = element_text(colour="black",size=16,angle=0,hjust=0.5,vjust=2,face="bold"),
        legend.title = element_text(colour="black",size=12,angle=0,hjust=0,vjust=0,face="bold"),
        legend.text = element_text(colour="black",size=10,angle=0,hjust=0,vjust=0.5,face="bold"),
        legend.position="bottom", legend.direction="vertical",
        strip.text.x = element_text(size = 10,face="bold" ),
        panel.background = element_rect(fill = Background_colour))

h <- h + facet_wrap(~ Group, scales="free_x")

print(h)

ggsave(path= results_file, filename= paste("Order-relative_pg_numbers-",Export_name,".emf",sep=""), width = plot_width ,height = plot_height ,units = c("cm"))
ggsave(path= results_file, filename= paste("Order-relative_pg_numbers-",Export_name,".pdf",sep=""), width = plot_width ,height = plot_height ,units = c("cm"))


#### Export all Order data
write.csv(Data_Order_abundance, file.path(results_file , paste("Order-",Export_name,"-intensities",".csv", sep="")), row.names=F)
write.csv(Data_Order_rel_abundance, file.path(results_file , paste("Order-",Export_name,"-relative_intensities",".csv", sep="")), row.names=F)
write.csv(Data_Order_count, file.path(results_file , paste("Order-",Export_name,"-pg_numbers",".csv", sep="")), row.names=F)
write.csv(Data_Order_rel_count, file.path(results_file , paste("Order-",Export_name,"-relative_pg_nuumbers",".csv", sep="")), row.names=F)

######################################################################################
######################################################################################
######################################################################################


#####################################################################
#####################################################################
##### Family
#####
#####################################################################

dir.create(path=paste(results_file,"/Family/",sep=""))
results_file_Family <- paste(results_file,"/Family",sep="")

Family_abundance <- data[1:length(Family_taxa),c(2,24:ncol(data))]
Family_abundance[,2:ncol(Family_abundance)] <- ""
colnames(Family_abundance) [1] <- "Family"
Family_rel_abundance <- Family_abundance
Family_count <- Family_abundance

### Loop through taxa
for(i in 1:length(Family_taxa)){
  ### Get taxa
  taxa_i <- Family_taxa[i]
  
  ## mashine friendly pathway name
  taxa_name_i <- gsub(punct,"_",taxa_i)
  taxa_name_i <- gsub("\\s","_",taxa_name_i)
  
  ### Add taxa to result files
  Family_abundance[i,1] <- taxa_i
  Family_rel_abundance[i,1] <- taxa_i
  Family_count[i,1] <- taxa_i
  
  ### all pathway info
  Family_abundance[i,2:ncol(Family_abundance)] <- colSums(subset(data, Family== taxa_i)[,24:ncol(data)], na.rm = TRUE)
  Family_rel_abundance[i,2:ncol(Family_rel_abundance)] <- colSums(subset(data_rel_abundance_2, Family== taxa_i)[,24:ncol(data_rel_abundance_2)], na.rm = TRUE)
  Family_count[i,2:ncol(Family_count)] <- colSums(subset(data_count, Family== taxa_i)[,24:ncol(data_count)], na.rm = TRUE)
  
  ###
  data_abundance_i <- subset(data, Family== taxa_i)
  data_rel_abundance_i <- subset(data_rel_abundance_2, Family== taxa_i)
  
  ### Export files only if large enough numbers of protein groups are present
  if(as.numeric(length(data_abundance_i[,1])) >= min_number_pg){
    
    #### Get column names for wide 
    col_names_i <- paste(data_abundance_i$Protein_group_number,"_",data_abundance_i$KO,"_", data_abundance_i$Discription, sep ="")
    
    ### Get wide data; transpose, add group data and order 
    # Abundance
    data_abundance_wide_i <- as.data.frame(cbind(colnames(data_abundance_i)[24:ncol(data_abundance_i)],
                                                 t(data_abundance_i[,24:ncol(data_abundance_i)])), stringsAsFactors = FALSE)
    
    colnames(data_abundance_wide_i) <- c("Sample",col_names_i)
    data_abundance_wide_i_2 <- merge(Sample_groups,data_abundance_wide_i, by="Sample")
    
    # Relative abundance
    data_rel_abundance_wide_i <- as.data.frame(cbind(colnames(data_rel_abundance_i)[24:ncol(data_rel_abundance_i)],
                                                     t(data_rel_abundance_i[,24:ncol(data_rel_abundance_i)])), stringsAsFactors = FALSE)
    
    colnames(data_rel_abundance_wide_i) <- c("Sample",col_names_i)
    data_rel_abundace_wide_i_2 <- merge(Sample_groups,data_rel_abundance_wide_i, by="Sample")
    
    #### Export data
    # write results
    write.csv(data_abundance_i, file.path(results_file_Family , paste(Export_name,"-",taxa_name_i,"-intensities",".csv", sep="")), row.names=F)
    write.csv(data_abundance_wide_i_2, file.path(results_file_Family, paste("Data_wide-",Export_name,"-",taxa_name_i,"-intensities",".csv", sep="")), row.names=F)
    write.csv(data_rel_abundance_i, file.path(results_file_Family , paste(Export_name,"-",taxa_name_i,"-relative_intensities",".csv", sep="")), row.names=F)
    write.csv(data_rel_abundace_wide_i_2, file.path(results_file_Family, paste("Data_wide-",Export_name,"-",taxa_name_i,"-relative_intensities",".csv", sep="")), row.names=F)
  }
  
} ### End of taxa loop


### Family abundance
Data_Family_abundance <- as.data.frame(cbind(colnames(Family_abundance)[2:ncol(Family_abundance)],
                                             t(Family_abundance[,2:ncol(Family_abundance)])), stringsAsFactors = FALSE)
colnames(Data_Family_abundance) <-c("Sample",Family_taxa)
Data_Family_abundance <- merge(Sample_groups, Data_Family_abundance, by="Sample")
Data_Family_abundance <- merge(Sample_info[,c(1,4)], Data_Family_abundance, by="Sample")
Data_Family_abundance <- Data_Family_abundance[order(Data_Family_abundance$ID),]
rownames(Data_Family_abundance) <- 1:nrow(Data_Family_abundance)
Data_Family_abundance <- Data_Family_abundance[,-2]


### Family rel abundance
Data_Family_rel_abundance <- as.data.frame(cbind(colnames(Family_rel_abundance)[2:ncol(Family_rel_abundance)],
                                                 t(Family_rel_abundance[,2:ncol(Family_rel_abundance)])), stringsAsFactors = FALSE)
colnames(Data_Family_rel_abundance) <-c("Sample",Family_taxa)
Data_Family_rel_abundance <- merge(Sample_groups, Data_Family_rel_abundance, by="Sample")
Data_Family_rel_abundance <- merge(Sample_info[,c(1,4)], Data_Family_rel_abundance, by="Sample")
Data_Family_rel_abundance <- Data_Family_rel_abundance[order(Data_Family_rel_abundance$ID),]
rownames(Data_Family_rel_abundance) <- 1:nrow(Data_Family_rel_abundance)
Data_Family_rel_abundance <- Data_Family_rel_abundance[,-2]

### Family protein group number
Data_Family_count <- as.data.frame(cbind(colnames(Family_count)[2:ncol(Family_count)],
                                         t(Family_count[,2:ncol(Family_count)])), stringsAsFactors = FALSE)
colnames(Data_Family_count) <-c("Sample",Family_taxa)
Data_Family_count <- merge(Sample_groups, Data_Family_count, by="Sample")
Data_Family_count <- merge(Sample_info[,c(1,4)], Data_Family_count, by="Sample")
Data_Family_count <- Data_Family_count[order(Data_Family_count$ID),]
rownames(Data_Family_count) <- 1:nrow(Data_Family_count)
Data_Family_count <- Data_Family_count[,-2]

### Family relative protein group number
Family_rel_count <- Family_count
for(i in 2: ncol(Family_count)){
  Family_rel_count[,i] <- as.numeric(Family_rel_count[,i])
  Family_rel_count[,i] <- 100 * Family_rel_count[,i]/sum(Family_rel_count[,i], na.rm = TRUE)
}


Data_Family_rel_count <- as.data.frame(cbind(colnames(Family_rel_count)[2:ncol(Family_rel_count)],
                                             t(Family_rel_count[,2:ncol(Family_rel_count)])), stringsAsFactors = FALSE)
colnames(Data_Family_rel_count) <-c("Sample",Family_taxa)
Data_Family_rel_count <- merge(Sample_groups, Data_Family_rel_count, by="Sample")
Data_Family_rel_count <- merge(Sample_info[,c(1,4)], Data_Family_rel_count, by="Sample")
Data_Family_rel_count <- Data_Family_rel_count[order(Data_Family_rel_count$ID),]
rownames(Data_Family_rel_count) <- 1:nrow(Data_Family_rel_count)
Data_Family_rel_count <- Data_Family_rel_count[,-2]

#### Plotting
# format data
for(i in 3: ncol(Data_Family_rel_abundance)){
  Data_Family_rel_abundance[,i] <- as.numeric(Data_Family_rel_abundance[,i])
}
for(i in 3: ncol(Data_Family_rel_count)){
  Data_Family_rel_count[,i] <- as.numeric(Data_Family_rel_count[,i])
}

# rel intensity
plot_rel_abundance <- reshape2::melt(Data_Family_rel_abundance)
plot_rel_abundance <- plot_rel_abundance[order(plot_rel_abundance$Group),]
rownames(plot_rel_abundance) <- 1:nrow(plot_rel_abundance)

# rel number
plot_rel_number <- reshape2::melt(Data_Family_rel_count)
plot_rel_number <- plot_rel_number[order(plot_rel_number$Group),]
rownames(plot_rel_number) <- 1:nrow(plot_rel_number)


## Plot bar chart 
plot_title <- gsub("_"," ",Export_name)

## Make colur palette
n <- as.numeric(length(Family_taxa))
colrs <- brewer.pal.info[brewer.pal.info$colorblind == TRUE, ]
col_vec = unlist(mapply(brewer.pal, colrs$maxcolors, rownames(colrs)))
col <- sample(col_vec, n)
col <-(col_vec)[1:n]

### Plot relative abundance

p <- ggplot(plot_rel_abundance, aes(x=Sample, y= value, fill=variable)) + 
  geom_bar(stat="identity",width = 0.6,
           colour="black", # Use black outlines,
           size=.3) +    # Thinner lines
  #scale_fill_manual(values= col) + 
  theme_bw()

p <- p + xlab("Sample") +
  ylab("Relative intensity (%)") +
  ggtitle(plot_title) +
  guides(fill=guide_legend(title="Family"))+
  theme(axis.text.x = element_text(colour="Black",size=10,angle=-45,hjust=0,vjust=0.5,face="bold"),
        axis.text.y = element_text(colour="black",size=10,angle=0,hjust=1,vjust=0.5,face="bold"),  
        axis.title.x = element_text(colour="Black",size=12,angle=0,hjust=0.5,vjust=-1,face="bold"),
        axis.title.y = element_text(colour="Black",size=12,angle=90,hjust=0.5,vjust=1,face="bold"),
        panel.grid.minor.x = element_blank(),panel.grid.major.x = element_blank(),
        plot.title = element_text(colour="black",size=16,angle=0,hjust=0.5,vjust=2,face="bold"),
        legend.title = element_text(colour="black",size=12,angle=0,hjust=0,vjust=0,face="bold"),
        legend.text = element_text(colour="black",size=10,angle=0,hjust=0,vjust=0.5,face="bold"),
        legend.position="bottom", legend.direction="vertical",
        strip.text.x = element_text(size = 10,face="bold" ),
        panel.background = element_rect(fill = Background_colour))

p <- p + facet_wrap(~ Group, scales="free_x")

print(p)

ggsave(path= results_file, filename= paste("Family-relative_abundance-",Export_name,".emf",sep=""), width = plot_width ,height = plot_height ,units = c("cm"))
ggsave(path= results_file, filename= paste("Family-relative_abundance-",Export_name,".pdf",sep=""), width = plot_width ,height = plot_height ,units = c("cm"))


h <- ggplot(plot_rel_number, aes(x=Sample, y= value, fill=variable)) + 
  geom_bar(stat="identity",width = 0.6,
           colour="black", # Use black outlines,
           size=.3) +    # Thinner lines
  #scale_fill_manual(values= col) + 
  theme_bw()

h <- h + xlab("Sample") +
  ylab("Relative number of protein groups (%)") +
  ggtitle(plot_title) +
  guides(fill=guide_legend(title="Family"))+
  theme(axis.text.x = element_text(colour="Black",size=10,angle=-45,hjust=0,vjust=0.5,face="bold"),
        axis.text.y = element_text(colour="black",size=10,angle=0,hjust=1,vjust=0.5,face="bold"),  
        axis.title.x = element_text(colour="Black",size=12,angle=0,hjust=0.5,vjust=-1,face="bold"),
        axis.title.y = element_text(colour="Black",size=12,angle=90,hjust=0.5,vjust=1,face="bold"),
        panel.grid.minor.x = element_blank(),panel.grid.major.x = element_blank(),
        plot.title = element_text(colour="black",size=16,angle=0,hjust=0.5,vjust=2,face="bold"),
        legend.title = element_text(colour="black",size=12,angle=0,hjust=0,vjust=0,face="bold"),
        legend.text = element_text(colour="black",size=10,angle=0,hjust=0,vjust=0.5,face="bold"),
        legend.position="bottom", legend.direction="vertical",
        strip.text.x = element_text(size = 10,face="bold" ),
        panel.background = element_rect(fill = Background_colour))

h <- h + facet_wrap(~ Group, scales="free_x")

print(h)

ggsave(path= results_file, filename= paste("Family-relative_pg_numbers-",Export_name,".emf",sep=""), width = plot_width ,height = plot_height ,units = c("cm"))
ggsave(path= results_file, filename= paste("Family-relative_pg_numbers-",Export_name,".pdf",sep=""), width = plot_width ,height = plot_height ,units = c("cm"))


#### Export all Family data
write.csv(Data_Family_abundance, file.path(results_file , paste("Family-",Export_name,"-intensities",".csv", sep="")), row.names=F)
write.csv(Data_Family_rel_abundance, file.path(results_file , paste("Family-",Export_name,"-relative_intensities",".csv", sep="")), row.names=F)
write.csv(Data_Family_count, file.path(results_file , paste("Family-",Export_name,"-pg_numbers",".csv", sep="")), row.names=F)
write.csv(Data_Family_rel_count, file.path(results_file , paste("Family-",Export_name,"-relative_pg_nuumbers",".csv", sep="")), row.names=F)

######################################################################################
######################################################################################
######################################################################################


#####################################################################
#####################################################################
##### Genus
#####
#####################################################################

dir.create(path=paste(results_file,"/Genus/",sep=""))
results_file_Genus <- paste(results_file,"/Genus",sep="")

Genus_abundance <- data[1:length(Genus_taxa),c(2,24:ncol(data))]
Genus_abundance[,2:ncol(Genus_abundance)] <- ""
colnames(Genus_abundance) [1] <- "Genus"
Genus_rel_abundance <- Genus_abundance
Genus_count <- Genus_abundance

### Loop through taxa
for(i in 1:length(Genus_taxa)){
  ### Get taxa
  taxa_i <- Genus_taxa[i]
  
  ## mashine friendly pathway name
  taxa_name_i <- gsub(punct,"_",taxa_i)
  taxa_name_i <- gsub("\\s","_",taxa_name_i)
  
  ### Add taxa to result files
  Genus_abundance[i,1] <- taxa_i
  Genus_rel_abundance[i,1] <- taxa_i
  Genus_count[i,1] <- taxa_i
  
  ### all pathway info
  Genus_abundance[i,2:ncol(Genus_abundance)] <- colSums(subset(data, Genus== taxa_i)[,24:ncol(data)], na.rm = TRUE)
  Genus_rel_abundance[i,2:ncol(Genus_rel_abundance)] <- colSums(subset(data_rel_abundance_2, Genus== taxa_i)[,24:ncol(data_rel_abundance_2)], na.rm = TRUE)
  Genus_count[i,2:ncol(Genus_count)] <- colSums(subset(data_count, Genus== taxa_i)[,24:ncol(data_count)], na.rm = TRUE)
  
  ###
  data_abundance_i <- subset(data, Genus== taxa_i)
  data_rel_abundance_i <- subset(data_rel_abundance_2, Genus== taxa_i)
  
  ### Export files only if large enough numbers of protein groups are present
  if(as.numeric(length(data_abundance_i[,1])) >= min_number_pg){
    
    #### Get column names for wide 
    col_names_i <- paste(data_abundance_i$Protein_group_number,"_",data_abundance_i$KO,"_", data_abundance_i$Discription, sep ="")
    
    ### Get wide data; transpose, add group data and order 
    # Abundance
    data_abundance_wide_i <- as.data.frame(cbind(colnames(data_abundance_i)[24:ncol(data_abundance_i)],
                                                 t(data_abundance_i[,24:ncol(data_abundance_i)])), stringsAsFactors = FALSE)
    
    colnames(data_abundance_wide_i) <- c("Sample",col_names_i)
    data_abundance_wide_i_2 <- merge(Sample_groups,data_abundance_wide_i, by="Sample")
    
    # Relative abundance
    data_rel_abundance_wide_i <- as.data.frame(cbind(colnames(data_rel_abundance_i)[24:ncol(data_rel_abundance_i)],
                                                     t(data_rel_abundance_i[,24:ncol(data_rel_abundance_i)])), stringsAsFactors = FALSE)
    
    colnames(data_rel_abundance_wide_i) <- c("Sample",col_names_i)
    data_rel_abundace_wide_i_2 <- merge(Sample_groups,data_rel_abundance_wide_i, by="Sample")
    
    #### Export data
    # write results
    write.csv(data_abundance_i, file.path(results_file_Genus , paste(Export_name,"-",taxa_name_i,"-intensities",".csv", sep="")), row.names=F)
    write.csv(data_abundance_wide_i_2, file.path(results_file_Genus, paste("Data_wide-",Export_name,"-",taxa_name_i,"-intensities",".csv", sep="")), row.names=F)
    write.csv(data_rel_abundance_i, file.path(results_file_Genus , paste(Export_name,"-",taxa_name_i,"-relative_intensities",".csv", sep="")), row.names=F)
    write.csv(data_rel_abundace_wide_i_2, file.path(results_file_Genus, paste("Data_wide-",Export_name,"-",taxa_name_i,"-relative_intensities",".csv", sep="")), row.names=F)
  }
  
} ### End of taxa loop


### Genus abundance
Data_Genus_abundance <- as.data.frame(cbind(colnames(Genus_abundance)[2:ncol(Genus_abundance)],
                                            t(Genus_abundance[,2:ncol(Genus_abundance)])), stringsAsFactors = FALSE)
colnames(Data_Genus_abundance) <-c("Sample",Genus_taxa)
Data_Genus_abundance <- merge(Sample_groups, Data_Genus_abundance, by="Sample")
Data_Genus_abundance <- merge(Sample_info[,c(1,4)], Data_Genus_abundance, by="Sample")
Data_Genus_abundance <- Data_Genus_abundance[order(Data_Genus_abundance$ID),]
rownames(Data_Genus_abundance) <- 1:nrow(Data_Genus_abundance)
Data_Genus_abundance <- Data_Genus_abundance[,-2]


### Genus rel abundance
Data_Genus_rel_abundance <- as.data.frame(cbind(colnames(Genus_rel_abundance)[2:ncol(Genus_rel_abundance)],
                                                t(Genus_rel_abundance[,2:ncol(Genus_rel_abundance)])), stringsAsFactors = FALSE)
colnames(Data_Genus_rel_abundance) <-c("Sample",Genus_taxa)
Data_Genus_rel_abundance <- merge(Sample_groups, Data_Genus_rel_abundance, by="Sample")
Data_Genus_rel_abundance <- merge(Sample_info[,c(1,4)], Data_Genus_rel_abundance, by="Sample")
Data_Genus_rel_abundance <- Data_Genus_rel_abundance[order(Data_Genus_rel_abundance$ID),]
rownames(Data_Genus_rel_abundance) <- 1:nrow(Data_Genus_rel_abundance)
Data_Genus_rel_abundance <- Data_Genus_rel_abundance[,-2]

### Genus protein group number
Data_Genus_count <- as.data.frame(cbind(colnames(Genus_count)[2:ncol(Genus_count)],
                                        t(Genus_count[,2:ncol(Genus_count)])), stringsAsFactors = FALSE)
colnames(Data_Genus_count) <-c("Sample",Genus_taxa)
Data_Genus_count <- merge(Sample_groups, Data_Genus_count, by="Sample")
Data_Genus_count <- merge(Sample_info[,c(1,4)], Data_Genus_count, by="Sample")
Data_Genus_count <- Data_Genus_count[order(Data_Genus_count$ID),]
rownames(Data_Genus_count) <- 1:nrow(Data_Genus_count)
Data_Genus_count <- Data_Genus_count[,-2]

### Genus relative protein group number
Genus_rel_count <- Genus_count
for(i in 2: ncol(Genus_count)){
  Genus_rel_count[,i] <- as.numeric(Genus_rel_count[,i])
  Genus_rel_count[,i] <- 100 * Genus_rel_count[,i]/sum(Genus_rel_count[,i], na.rm = TRUE)
}


Data_Genus_rel_count <- as.data.frame(cbind(colnames(Genus_rel_count)[2:ncol(Genus_rel_count)],
                                            t(Genus_rel_count[,2:ncol(Genus_rel_count)])), stringsAsFactors = FALSE)
colnames(Data_Genus_rel_count) <-c("Sample",Genus_taxa)
Data_Genus_rel_count <- merge(Sample_groups, Data_Genus_rel_count, by="Sample")
Data_Genus_rel_count <- merge(Sample_info[,c(1,4)], Data_Genus_rel_count, by="Sample")
Data_Genus_rel_count <- Data_Genus_rel_count[order(Data_Genus_rel_count$ID),]
rownames(Data_Genus_rel_count) <- 1:nrow(Data_Genus_rel_count)
Data_Genus_rel_count <- Data_Genus_rel_count[,-2]

#### Plotting
# format data
for(i in 3: ncol(Data_Genus_rel_abundance)){
  Data_Genus_rel_abundance[,i] <- as.numeric(Data_Genus_rel_abundance[,i])
}
for(i in 3: ncol(Data_Genus_rel_count)){
  Data_Genus_rel_count[,i] <- as.numeric(Data_Genus_rel_count[,i])
}

# rel intensity
plot_rel_abundance <- reshape2::melt(Data_Genus_rel_abundance)
plot_rel_abundance <- plot_rel_abundance[order(plot_rel_abundance$Group),]
rownames(plot_rel_abundance) <- 1:nrow(plot_rel_abundance)

# rel number
plot_rel_number <- reshape2::melt(Data_Genus_rel_count)
plot_rel_number <- plot_rel_number[order(plot_rel_number$Group),]
rownames(plot_rel_number) <- 1:nrow(plot_rel_number)


## Plot bar chart 
plot_title <- gsub("_"," ",Export_name)

## Make colur palette
n <- as.numeric(length(Genus_taxa))
colrs <- brewer.pal.info[brewer.pal.info$colorblind == TRUE, ]
col_vec = unlist(mapply(brewer.pal, colrs$maxcolors, rownames(colrs)))
col <- sample(col_vec, n)
col <-(col_vec)[1:n]

### Plot relative abundance

p <- ggplot(plot_rel_abundance, aes(x=Sample, y= value, fill=variable)) + 
  geom_bar(stat="identity",width = 0.6,
           colour="black", # Use black outlines,
           size=.3) +    # Thinner lines
  #scale_fill_manual(values= col) + 
  theme_bw()

p <- p + xlab("Sample") +
  ylab("Relative intensity (%)") +
  ggtitle(plot_title) +
  guides(fill=guide_legend(title="Genus"))+
  theme(axis.text.x = element_text(colour="Black",size=10,angle=-45,hjust=0,vjust=0.5,face="bold"),
        axis.text.y = element_text(colour="black",size=10,angle=0,hjust=1,vjust=0.5,face="bold"),  
        axis.title.x = element_text(colour="Black",size=12,angle=0,hjust=0.5,vjust=-1,face="bold"),
        axis.title.y = element_text(colour="Black",size=12,angle=90,hjust=0.5,vjust=1,face="bold"),
        panel.grid.minor.x = element_blank(),panel.grid.major.x = element_blank(),
        plot.title = element_text(colour="black",size=16,angle=0,hjust=0.5,vjust=2,face="bold"),
        legend.title = element_text(colour="black",size=12,angle=0,hjust=0,vjust=0,face="bold"),
        legend.text = element_text(colour="black",size=10,angle=0,hjust=0,vjust=0.5,face="bold"),
        legend.position="bottom", legend.direction="vertical",
        strip.text.x = element_text(size = 10,face="bold" ),
        panel.background = element_rect(fill = Background_colour))

p <- p + facet_wrap(~ Group, scales="free_x")

print(p)

ggsave(path= results_file, filename= paste("Genus-relative_abundance-",Export_name,".emf",sep=""), width = plot_width ,height = plot_height ,units = c("cm"))
ggsave(path= results_file, filename= paste("Genus-relative_abundance-",Export_name,".pdf",sep=""), width = plot_width ,height = plot_height ,units = c("cm"))


h <- ggplot(plot_rel_number, aes(x=Sample, y= value, fill=variable)) + 
  geom_bar(stat="identity",width = 0.6,
           colour="black", # Use black outlines,
           size=.3) +    # Thinner lines
  #scale_fill_manual(values= col) + 
  theme_bw()

h <- h + xlab("Sample") +
  ylab("Relative number of protein groups (%)") +
  ggtitle(plot_title) +
  guides(fill=guide_legend(title="Genus"))+
  theme(axis.text.x = element_text(colour="Black",size=10,angle=-45,hjust=0,vjust=0.5,face="bold"),
        axis.text.y = element_text(colour="black",size=10,angle=0,hjust=1,vjust=0.5,face="bold"),  
        axis.title.x = element_text(colour="Black",size=12,angle=0,hjust=0.5,vjust=-1,face="bold"),
        axis.title.y = element_text(colour="Black",size=12,angle=90,hjust=0.5,vjust=1,face="bold"),
        panel.grid.minor.x = element_blank(),panel.grid.major.x = element_blank(),
        plot.title = element_text(colour="black",size=16,angle=0,hjust=0.5,vjust=2,face="bold"),
        legend.title = element_text(colour="black",size=12,angle=0,hjust=0,vjust=0,face="bold"),
        legend.text = element_text(colour="black",size=10,angle=0,hjust=0,vjust=0.5,face="bold"),
        legend.position="bottom", legend.direction="vertical",
        strip.text.x = element_text(size = 10,face="bold" ),
        panel.background = element_rect(fill = Background_colour))

h <- h + facet_wrap(~ Group, scales="free_x")

print(h)

ggsave(path= results_file, filename= paste("Genus-relative_pg_numbers-",Export_name,".emf",sep=""), width = plot_width ,height = plot_height ,units = c("cm"))
ggsave(path= results_file, filename= paste("Genus-relative_pg_numbers-",Export_name,".pdf",sep=""), width = plot_width ,height = plot_height ,units = c("cm"))


#### Export all Genus data
write.csv(Data_Genus_abundance, file.path(results_file , paste("Genus-",Export_name,"-intensities",".csv", sep="")), row.names=F)
write.csv(Data_Genus_rel_abundance, file.path(results_file , paste("Genus-",Export_name,"-relative_intensities",".csv", sep="")), row.names=F)
write.csv(Data_Genus_count, file.path(results_file , paste("Genus-",Export_name,"-pg_numbers",".csv", sep="")), row.names=F)
write.csv(Data_Genus_rel_count, file.path(results_file , paste("Genus-",Export_name,"-relative_pg_nuumbers",".csv", sep="")), row.names=F)

######################################################################################
######################################################################################
######################################################################################

#####################################################################
#####################################################################
##### Species
#####
#####################################################################

dir.create(path=paste(results_file,"/Species/",sep=""))
results_file_Species <- paste(results_file,"/Species",sep="")

Species_abundance <- data[1:length(Species_taxa),c(2,24:ncol(data))]
Species_abundance[,2:ncol(Species_abundance)] <- ""
colnames(Species_abundance) [1] <- "Species"
Species_rel_abundance <- Species_abundance
Species_count <- Species_abundance

### Loop through taxa
for(i in 1:length(Species_taxa)){
  ### Get taxa
  taxa_i <- Species_taxa[i]
  
  ## mashine friendly pathway name
  taxa_name_i <- gsub(punct,"_",taxa_i)
  taxa_name_i <- gsub("\\s","_",taxa_name_i)
  
  ### Add taxa to result files
  Species_abundance[i,1] <- taxa_i
  Species_rel_abundance[i,1] <- taxa_i
  Species_count[i,1] <- taxa_i
  
  ### all pathway info
  Species_abundance[i,2:ncol(Species_abundance)] <- colSums(subset(data, Species== taxa_i)[,24:ncol(data)], na.rm = TRUE)
  Species_rel_abundance[i,2:ncol(Species_rel_abundance)] <- colSums(subset(data_rel_abundance_2, Species== taxa_i)[,24:ncol(data_rel_abundance_2)], na.rm = TRUE)
  Species_count[i,2:ncol(Species_count)] <- colSums(subset(data_count, Species== taxa_i)[,24:ncol(data_count)], na.rm = TRUE)
  
  ###
  data_abundance_i <- subset(data, Species== taxa_i)
  data_rel_abundance_i <- subset(data_rel_abundance_2, Species== taxa_i)
  
  ### Export files only if large enough numbers of protein groups are present
  if(as.numeric(length(data_abundance_i[,1])) >= min_number_pg){
    
    #### Get column names for wide 
    col_names_i <- paste(data_abundance_i$Protein_group_number,"_",data_abundance_i$KO,"_", data_abundance_i$Discription, sep ="")
    
    ### Get wide data; transpose, add group data and order 
    # Abundance
    data_abundance_wide_i <- as.data.frame(cbind(colnames(data_abundance_i)[24:ncol(data_abundance_i)],
                                                 t(data_abundance_i[,24:ncol(data_abundance_i)])), stringsAsFactors = FALSE)
    
    colnames(data_abundance_wide_i) <- c("Sample",col_names_i)
    data_abundance_wide_i_2 <- merge(Sample_groups,data_abundance_wide_i, by="Sample")
    
    # Relative abundance
    data_rel_abundance_wide_i <- as.data.frame(cbind(colnames(data_rel_abundance_i)[24:ncol(data_rel_abundance_i)],
                                                     t(data_rel_abundance_i[,24:ncol(data_rel_abundance_i)])), stringsAsFactors = FALSE)
    
    colnames(data_rel_abundance_wide_i) <- c("Sample",col_names_i)
    data_rel_abundace_wide_i_2 <- merge(Sample_groups,data_rel_abundance_wide_i, by="Sample")
    
    #### Export data
    # write results
    write.csv(data_abundance_i, file.path(results_file_Species , paste(Export_name,"-",taxa_name_i,"-intensities",".csv", sep="")), row.names=F)
    write.csv(data_abundance_wide_i_2, file.path(results_file_Species, paste("Data_wide-",Export_name,"-",taxa_name_i,"-intensities",".csv", sep="")), row.names=F)
    write.csv(data_rel_abundance_i, file.path(results_file_Species , paste(Export_name,"-",taxa_name_i,"-relative_intensities",".csv", sep="")), row.names=F)
    write.csv(data_rel_abundace_wide_i_2, file.path(results_file_Species, paste("Data_wide-",Export_name,"-",taxa_name_i,"-relative_intensities",".csv", sep="")), row.names=F)
  }
  
} ### End of taxa loop


### Species abundance
Data_Species_abundance <- as.data.frame(cbind(colnames(Species_abundance)[2:ncol(Species_abundance)],
                                              t(Species_abundance[,2:ncol(Species_abundance)])), stringsAsFactors = FALSE)
colnames(Data_Species_abundance) <-c("Sample",Species_taxa)
Data_Species_abundance <- merge(Sample_groups, Data_Species_abundance, by="Sample")
Data_Species_abundance <- merge(Sample_info[,c(1,4)], Data_Species_abundance, by="Sample")
Data_Species_abundance <- Data_Species_abundance[order(Data_Species_abundance$ID),]
rownames(Data_Species_abundance) <- 1:nrow(Data_Species_abundance)
Data_Species_abundance <- Data_Species_abundance[,-2]


### Species rel abundance
Data_Species_rel_abundance <- as.data.frame(cbind(colnames(Species_rel_abundance)[2:ncol(Species_rel_abundance)],
                                              t(Species_rel_abundance[,2:ncol(Species_rel_abundance)])), stringsAsFactors = FALSE)
colnames(Data_Species_rel_abundance) <-c("Sample",Species_taxa)
Data_Species_rel_abundance <- merge(Sample_groups, Data_Species_rel_abundance, by="Sample")
Data_Species_rel_abundance <- merge(Sample_info[,c(1,4)], Data_Species_rel_abundance, by="Sample")
Data_Species_rel_abundance <- Data_Species_rel_abundance[order(Data_Species_rel_abundance$ID),]
rownames(Data_Species_rel_abundance) <- 1:nrow(Data_Species_rel_abundance)
Data_Species_rel_abundance <- Data_Species_rel_abundance[,-2]

### Species protein group number
Data_Species_count <- as.data.frame(cbind(colnames(Species_count)[2:ncol(Species_count)],
                                                  t(Species_count[,2:ncol(Species_count)])), stringsAsFactors = FALSE)
colnames(Data_Species_count) <-c("Sample",Species_taxa)
Data_Species_count <- merge(Sample_groups, Data_Species_count, by="Sample")
Data_Species_count <- merge(Sample_info[,c(1,4)], Data_Species_count, by="Sample")
Data_Species_count <- Data_Species_count[order(Data_Species_count$ID),]
rownames(Data_Species_count) <- 1:nrow(Data_Species_count)
Data_Species_count <- Data_Species_count[,-2]

### Species relative protein group number
Species_rel_count <- Species_count
for(i in 2: ncol(Species_count)){
  Species_rel_count[,i] <- as.numeric(Species_rel_count[,i])
  Species_rel_count[,i] <- 100 * Species_rel_count[,i]/sum(Species_rel_count[,i], na.rm = TRUE)
}


Data_Species_rel_count <- as.data.frame(cbind(colnames(Species_rel_count)[2:ncol(Species_rel_count)],
                                          t(Species_rel_count[,2:ncol(Species_rel_count)])), stringsAsFactors = FALSE)
colnames(Data_Species_rel_count) <-c("Sample",Species_taxa)
Data_Species_rel_count <- merge(Sample_groups, Data_Species_rel_count, by="Sample")
Data_Species_rel_count <- merge(Sample_info[,c(1,4)], Data_Species_rel_count, by="Sample")
Data_Species_rel_count <- Data_Species_rel_count[order(Data_Species_rel_count$ID),]
rownames(Data_Species_rel_count) <- 1:nrow(Data_Species_rel_count)
Data_Species_rel_count <- Data_Species_rel_count[,-2]

#### Plotting
# format data
for(i in 3: ncol(Data_Species_rel_abundance)){
  Data_Species_rel_abundance[,i] <- as.numeric(Data_Species_rel_abundance[,i])
}
for(i in 3: ncol(Data_Species_rel_count)){
  Data_Species_rel_count[,i] <- as.numeric(Data_Species_rel_count[,i])
}

# rel intensity
plot_rel_abundance <- reshape2::melt(Data_Species_rel_abundance)
plot_rel_abundance <- plot_rel_abundance[order(plot_rel_abundance$Group),]
rownames(plot_rel_abundance) <- 1:nrow(plot_rel_abundance)

# rel number
plot_rel_number <- reshape2::melt(Data_Species_rel_count)
plot_rel_number <- plot_rel_number[order(plot_rel_number$Group),]
rownames(plot_rel_number) <- 1:nrow(plot_rel_number)


## Plot bar chart 
plot_title <- gsub("_"," ",Export_name)

## Make colur palette
n <- as.numeric(length(Species_taxa))
colrs <- brewer.pal.info[brewer.pal.info$colorblind == TRUE, ]
col_vec = unlist(mapply(brewer.pal, colrs$maxcolors, rownames(colrs)))
col <- sample(col_vec, n)
col <-(col_vec)[1:n]

### Plot relative abundance

p <- ggplot(plot_rel_abundance, aes(x=Sample, y= value, fill=variable)) + 
  geom_bar(stat="identity",width = 0.6,
           colour="black", # Use black outlines,
           size=.3) +    # Thinner lines
  #scale_fill_manual(values= col) + 
  theme_bw()

p <- p + xlab("Sample") +
  ylab("Relative intensity (%)") +
  ggtitle(plot_title) +
  guides(fill=guide_legend(title="Species"))+
  theme(axis.text.x = element_text(colour="Black",size=10,angle=-45,hjust=0,vjust=0.5,face="bold"),
        axis.text.y = element_text(colour="black",size=10,angle=0,hjust=1,vjust=0.5,face="bold"),  
        axis.title.x = element_text(colour="Black",size=12,angle=0,hjust=0.5,vjust=-1,face="bold"),
        axis.title.y = element_text(colour="Black",size=12,angle=90,hjust=0.5,vjust=1,face="bold"),
        panel.grid.minor.x = element_blank(),panel.grid.major.x = element_blank(),
        plot.title = element_text(colour="black",size=16,angle=0,hjust=0.5,vjust=2,face="bold"),
        legend.title = element_text(colour="black",size=12,angle=0,hjust=0,vjust=0,face="bold"),
        legend.text = element_text(colour="black",size=10,angle=0,hjust=0,vjust=0.5,face="bold"),
        legend.position="bottom", legend.direction="vertical",
        strip.text.x = element_text(size = 10,face="bold" ),
        panel.background = element_rect(fill = Background_colour))

p <- p + facet_wrap(~ Group, scales="free_x")

print(p)

ggsave(path= results_file, filename= paste("Species-relative_abundance-",Export_name,".emf",sep=""), width = plot_width ,height = plot_height ,units = c("cm"))
ggsave(path= results_file, filename= paste("Species-relative_abundance-",Export_name,".pdf",sep=""), width = plot_width ,height = plot_height ,units = c("cm"))


h <- ggplot(plot_rel_number, aes(x=Sample, y= value, fill=variable)) + 
  geom_bar(stat="identity",width = 0.6,
           colour="black", # Use black outlines,
           size=.3) +    # Thinner lines
  #scale_fill_manual(values= col) + 
  theme_bw()

h <- h + xlab("Sample") +
  ylab("Relative number of protein groups (%)") +
  ggtitle(plot_title) +
  guides(fill=guide_legend(title="Species"))+
  theme(axis.text.x = element_text(colour="Black",size=10,angle=-45,hjust=0,vjust=0.5,face="bold"),
        axis.text.y = element_text(colour="black",size=10,angle=0,hjust=1,vjust=0.5,face="bold"),  
        axis.title.x = element_text(colour="Black",size=12,angle=0,hjust=0.5,vjust=-1,face="bold"),
        axis.title.y = element_text(colour="Black",size=12,angle=90,hjust=0.5,vjust=1,face="bold"),
        panel.grid.minor.x = element_blank(),panel.grid.major.x = element_blank(),
        plot.title = element_text(colour="black",size=16,angle=0,hjust=0.5,vjust=2,face="bold"),
        legend.title = element_text(colour="black",size=12,angle=0,hjust=0,vjust=0,face="bold"),
        legend.text = element_text(colour="black",size=10,angle=0,hjust=0,vjust=0.5,face="bold"),
        legend.position="bottom", legend.direction="vertical",
        strip.text.x = element_text(size = 10,face="bold" ),
        panel.background = element_rect(fill = Background_colour))

h <- h + facet_wrap(~ Group, scales="free_x")

print(h)

ggsave(path= results_file, filename= paste("Species-relative_pg_numbers-",Export_name,".emf",sep=""), width = plot_width ,height = plot_height ,units = c("cm"))
ggsave(path= results_file, filename= paste("Species-relative_pg_numbers-",Export_name,".pdf",sep=""), width = plot_width ,height = plot_height ,units = c("cm"))


#### Export all Species data
write.csv(Data_Species_abundance, file.path(results_file , paste("Species-",Export_name,"-intensities",".csv", sep="")), row.names=F)
write.csv(Data_Species_rel_abundance, file.path(results_file , paste("Species-",Export_name,"-relative_intensities",".csv", sep="")), row.names=F)
write.csv(Data_Species_count, file.path(results_file , paste("Species-",Export_name,"-pg_numbers",".csv", sep="")), row.names=F)
write.csv(Data_Species_rel_count, file.path(results_file , paste("Species-",Export_name,"-relative_pg_nuumbers",".csv", sep="")), row.names=F)

######################################################################################
######################################################################################
######################################################################################

