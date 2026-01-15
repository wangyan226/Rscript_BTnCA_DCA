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
raw_data <- read.delim("Data/Data_unclean/20240805_YW_RedoVan4_BTnCA_combined.txt", sep="\t")

#### Create result directory
dir.create(path=paste(getwd(),"/Data/Data_clean/",sep=""))
result_folder <- paste(getwd(),"/Data/Data_clean/",sep="")


#### in which columns are the abundances(vector of integers)
abund_cols <- c(33:66)

#### in which columns are the Founds in samples(vector of integers)
Found_cols <- c(67:100)




############################
abundance_data <- raw_data[,c(5,Found_cols, abund_cols)]

## Delete "Peak Found" | "Not Found"
  for(i in c(1:length(abund_cols))){
    for(j in c(1:nrow(abundance_data))){
      if(abundance_data[j,c(i+1)] != "High"){
        n = i+1+length(abund_cols)
        abundance_data[j,n] = NA
        }
    }
  }


####Overwrite
abundance_data_cols = c(length(abund_cols)+2):(length(abund_cols)*2+1)

data = raw_data
data[,abund_cols] = abundance_data[,abundance_data_cols]


###Output
write.table(data, file.path(result_folder ,paste("PD_output_combined_filtered.txt")), sep='\t', row.names=F, quote=F)