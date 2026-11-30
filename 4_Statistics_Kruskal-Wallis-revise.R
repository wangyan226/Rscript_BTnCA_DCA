###############################################################################
###############################################################################
###############################################################################
###############################################################################
####
#### Statistics: Kruskal-Wallis with posthoc pairwise Dunn test
####
#### 
####
####
###############################################################################
###############################################################################
###############################################################################
###############################################################################


###### load required packages
if(require(dplyr)==F){install.packages('dplyr')}
if(require(miscTools)==F){install.packages('miscTools')}
if(require(multcompView)==F){install.packages('multcompView')}
if(require(dunn.test)==F){install.packages('dunn.test')}
if(require(userfriendlyscience)==F){install.packages('userfriendlyscience')}
if(require(doBy)==F){install.packages('doBy')}

require(dplyr)
require(miscTools)
require(multcompView)
require(dunn.test)
require(userfriendlyscience) 
require(doBy)
require(reshape2)

############################## Master script

####### Set working directory change \ into /
#######
###
wd <- 'Y:/Home/wangyan/Cloud/Research/~1. Manuscript/202407_RedoVan4_YW/R'
setwd(wd)

######## Files to be loaded
########
### Data file (data from after script 0), 1st column sample names, 
### 2nd column sample group, further column analyte values
###############  29.01.2024 All_abundance_info_PG_Wide for differential expression #######
#Pathway level
#raw_data <- read.delim('Data/Data_clean/KEGG_pathways-Prac-rel_intensities_CA_edited.csv', header = FALSE, sep=",", stringsAsFactors=FALSE)
#Protein level
raw_data <- read.delim('Data/Data_clean/All_abundance_info_PG_Wide_BT_edited.csv', header = FALSE, sep=",", stringsAsFactors=FALSE)



# Add Protein Group Annotation
PG_info <- read.delim('Data/Data_clean/All_abundance_info_PG_ALL.csv', header = FALSE, sep=",",stringsAsFactors=FALSE)

######## CSV export name with adjusted p-values (String)
###
#export_name <- as.character("Kegg_pathways_corrected")
export_name <- as.character("Prac_PRO_BT")


#### create directories
dir.create(path=paste(getwd(),"/Results/4_Statistics-",export_name,"/",sep=""))
results_file1 <- paste(getwd(),"/Results/4_Statistics-",export_name,"/",sep="")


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
# CHANGED: was "none". Dunn p-values are now two-sided and BH-adjusted within each
# analyte (across the pairwise comparisons) with p.adjust().
posthoc_p_adjustment_method <- "BH"

### CHANGED (new): only report pairwise differences for analytes whose
### Kruskal-Wallis test is significant after BH correction across all analytes
### (P_adjusted <= 0.05). Set to FALSE to use the pairwise p-values alone.
require_KW_adjusted <- TRUE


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
colnames(raw_data) <- c(raw_data[1,])
raw_data_1 <- data.frame(lapply(raw_data[2:nrow(raw_data),], as.character), stringsAsFactors=FALSE)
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
  # CHANGED: dunn.test() reports ONE-sided p-values by default (reject if p <= alpha/2).
  # altp = TRUE returns two-sided p-values (list element altP, not P); they are
  # adjusted below with p.adjust() (standard Benjamini-Hochberg implementation).
  posthoc <- dunn.test(data_i$value, data_i$Group, method = "none", altp = TRUE)
  comp_vec <- as.vector(as.character(posthoc$comparisons))
  
  # Posthoc (two-sided, adjusted across the pairwise comparisons of this analyte)
  posthoc_results_raw <- p.adjust(as.vector(posthoc$altP), method = posthoc_p_adjustment_method)
  
  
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

# CHANGED (new): numbers to report in Methods/Results
cat("Analytes tested:", nrow(results),
    "| Kruskal-Wallis adjusted p <= 0.05:", sum(results$P_adjusted <= 0.05, na.rm = TRUE), "\n")

#### Export results
write.csv(cdata,file=file.path(paste(results_file1,"/Data_summary-",export_name,".csv",sep="")),row.names=FALSE)
write.csv(results,file=file.path(paste(results_file1,"/Kruskal-Wallis_statistics-",export_name,".csv",sep="")),row.names=FALSE)



#######################################################################
# Add Protein Group Annotation
colnames(PG_info) = PG_info[1,]
PG_info = PG_info[-1,-c(25:60)]
PG_mg = merge(PG_info,results,by.y =  "Analyte", by.x = "Master_protein")
write.csv(PG_mg,file=file.path(paste(results_file1,"/Kruskal-Wallis_statistics-PG-Analyte.csv",sep="")),row.names=FALSE)

# Subset the comparison groups
for(i in 1:(length(Group_pairings))){
  Pair_n <- Group_pairings[i]
  # CHANGED: pairwise p-values are now two-sided and BH-adjusted; optionally also
  # require a significant (BH-adjusted) Kruskal-Wallis test for the analyte
  keep_n <- PG_mg[,Pair_n] <= 0.05
  if (require_KW_adjusted) keep_n <- keep_n & PG_mg$P_adjusted <= 0.05
  PG_Analyte_n = subset(PG_mg, keep_n)
  PG_Analyte_i = PG_Analyte_n[,-c(18:23,25:43)]
  PG_Analyte_i = cbind(PG_Analyte_i, PG_Analyte_n[,Pair_n])
  colnames(PG_Analyte_i)[19] = Pair_n
  
  cdata_l = cdata[,c(1,2,4)] 
  cdata_l = dcast(cdata_l, Analyte ~ Group)
  
  PG_Analyte_output = merge(PG_Analyte_i,cdata_l, by.x = "Master_protein", by.y = "Analyte")
  
  write.csv(PG_Analyte_output,file=file.path(paste(results_file1,"/PG-Analyte-", Pair_n, ".csv",sep="")),row.names=FALSE)
  
}