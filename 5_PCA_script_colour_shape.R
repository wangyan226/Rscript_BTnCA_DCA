######################################################
######################################################
######
###### Principal component analysis (PCA)
######
######################################################
######################################################



## load required packages
if(require(ggplot2)==F){install.packages('ggplot2')}
if(require(dplyr)==F){install.packages('dplyr')}
if(require(devEMF)==F){install.packages('devEMF')}
if(require(vegan)==F){install.packages('vegan')}

require(ggplot2)
require(devEMF)
require(dplyr)
require(vegan)

####Set working directory (can copy from windows.REMEMBER: CHANGE \ (back slash) into / (forward slash) !!!)
# Directory where input files are located
setwd("C:/Users/wangyan/Desktop/R") 


###### INPUT: Load data
# IMPORTENT MAKE SURE YOUR CSV FILES HAVE CORRECT NAME, Decimal symbol must be "." 
# and Separator (sep=)  is ",", can also be ";" for germn csv file, 
# or "\t" (tab-deliminated) if .txt file is used
# 1st Column sample name, 2nd column sample group, further columns analyte data
############################# KEGG_pathways-Van_func-rel_intensities.csv
raw_data <- read.delim(file="Data/Data_clean/KEGG_pathways-Prac-rel_intensities_BT_edited.csv", header = FALSE, sep=",") 


### Title of plots ("Proteomic data")
Export_name <- "Prac_B.theta"

#### create directories
dir.create(path=paste(getwd(),"/Results/5_",Export_name,"/",sep=""))
results_file1 <- paste(getwd(),"/Results/5_",Export_name,"/",sep="")



## OPTIONAL: List of sample colours csv 1st column sample group names, 2nd column R colour names, 3rd column shape
colour_data <- read.delim(file="Data/Group_colour_shape_new - BT.csv", header = TRUE , sep=",")


# Do you wish to manually define Group colours and shape for plot (Boolean: TRUE or FALSE)
Define_group_colours <- TRUE

# Should confic??dnce ellipses be drawn (Boolean: TRUE or FALSE)
do_ellipse <- TRUE

# size of points (numeric)
point_size <- 2

#Label samples in plot (Boolean: TRUE or FALSE)
label_samples_in_plot <- FALSE

#label size (good keep as point-size) (numeric)
label_size <- 3

### Background colour for Plots (can use "ivory") (R colour name or R colour code)
Background_colour <- "whitesmoke"


### Width and height in cm  (numeric)
## e.g. plot_width <- as.numeric(15)
plot_width <- as.numeric(15)
plot_height <- as.numeric(10)


##############################################################
##############################################################

# Correct data with new column names and change data to numeric
# Otherwise could have problems with machine unfriendly characters
rawdata_2 <- raw_data
colnames(rawdata_2) [1:2] <- c("Sample","Group")
colnames(rawdata_2) [3:ncol(rawdata_2)] <- c(1:(ncol(raw_data)-2))
rawdata_3 <- rawdata_2[2:nrow(rawdata_2),]
rawdata_3[,3:ncol(rawdata_3)] <- lapply(rawdata_3[,3:ncol(rawdata_3)], function(x) as.numeric(as.character(x)))
rawdata <- rawdata_3
rownames(rawdata) <- c(1:nrow(rawdata))


# If group colours defined make colour vector
if(Define_group_colours == TRUE) {
  colnames(colour_data) <- c("Group","Colour","Shape")
  Group_colours <- as.vector(colour_data$Colour)
  names(Group_colours) <- colour_data$Group
  Group_fill <- Group_colours
  Group_shape <- as.vector(colour_data$Shape)
  names(Group_shape) <- colour_data$Group
  
  ###
  if(min(Group_shape) > 20){
    Group_colours <- "Black"
  }
}

############################ PCA-plot
# Load data

# all missing values to zero
rawdata[is.na(rawdata)] <- 0 

# Remove any columns with only 0 values
data <- rawdata[ , colSums(rawdata != 0) != 0]
colnames(data)[1:2] <- c("Sample","Group")

# Statistics PERMANOVA
Significance <- adonis2(formula = data[, 3:ncol(data)] ~ data$Group, data = data, method = "bray")
stat_all <- Significance$aov.tab
stat_p <- as.numeric(stat_all[1,6])

# Get data, sample names & sample groups
sample.data <- data[,3:ncol(data)]
sample.name <- data[, 1]
sample.group <- c(as.character(data [,2]))

## PCA calculated
sample.pca <- prcomp(sample.data, center = TRUE, scale. = TRUE) 

# print method. The prcomp function returns an object of class prcomp, which have some methods available. The print method returns the standard deviation of each of the four PCs, and their rotation (or loadings), which are the coefficients of the linear combinations of the continuous variables."
print(sample.pca)

# plot pricipal component variances
plot(sample.pca, type = "l")
pdf(paste(results_file1,'PCA_diagnostic.pdf'))
plot(sample.pca, type = "l")
dev.off()
emf(paste(results_file1,'PCA_diagnostic.emf'))
plot(sample.pca, type = "l")
dev.off()

# summary method
summary(sample.pca)

# Variances
variances_pca <- as.vector((sample.pca$sdev)^2 / sum(sample.pca$sdev^2))

#### plot PCA
#make data frame from PCA results
df_out <- as.data.frame(sample.pca$x)
df_out$Group <-sample.group
df_out$Sample <- sample.name

### make simplified data frame for plotting
plot_data <- df_out[,c(ncol(df_out),ncol(df_out)-1,1,2)]
# Get names of samples
sample.name <- plot_data$Sample


# Should colours, fill and shape be user defined
# if(Define_group_colours == TRUE){
#   if(Group_colours =="Black"){
#     g <- ggplot(plot_data, aes(x=PC1, y=PC2, fill= Group, shape= Group), colour= Group_colours) +  geom_point(size = point_size)
#     g <- g + scale_fill_manual (values = Group_fill) + scale_shape_manual(values = Group_shape)
#   }else{
  g <- ggplot(plot_data, aes(x=PC1, y=PC2, colour=Group, fill= Group, shape= Group)) +  geom_point(size = point_size)
  g <- g + scale_colour_manual(values = Group_colours) + scale_fill_manual (values = Group_fill) + scale_shape_manual(values = Group_shape) 
#   }
# }

    
 
  # Ellipse with 95% confidence level and transparent
  if (do_ellipse == TRUE) {
#    plot_data1 <- plot_data[, -2]
#    colnames(plot_data1)[4] <- "Group"
#    plot_data1$Group <- factor(plot_data1$Group, levels = unique(plot_data1$Group))  # Ensure it's a factor
    
    g <- g + stat_ellipse(
#      data = plot_data1,
#      aes(x = PC1, y = PC2, colour = Group2, fill = Group2),
      geom = "polygon",
      alpha = 0.3,
      #color = "white",
      #fill = "white",
    ) #+ scale_colour_manual(values = c("BT" = "red" , "c" = "yellow")) + scale_fill_manual (values = c("BT" = "red" , "c" = "yellow"))
  
  }
 
  g <- g +  geom_point(size = point_size)
  
  print(g)
  
  
  
    
# Should labels (sample names) to be plotted ?
if(label_samples_in_plot == TRUE){
  sample.name <- as.vector(plot_data$Sample)
  g <- g + geom_text(aes(label=sample.name),hjust=0.5, vjust=1.3, size=label_size) 
}

### Formatting the figure
g <- g + theme(legend.direction = 'horizontal', legend.position = 'top') 
g <- g + theme_bw()
g <- g + ggtitle(paste("PCA of ",Export_name," (P-value = ",stat_p,")",sep="")) +
  xlab(paste("PC 1 (Var. explained ",round(100*variances_pca[1],2),"%)", sep=""))+
  ylab(paste("PC 2 (Var. explained ",round(100*variances_pca[2],2),"%)", sep=""))+ 
  theme(axis.text.x = element_text(colour="Black",size=8,angle=0,hjust=0.5,vjust=0,face="bold"),
        axis.text.y = element_text(colour="black",size=8,angle=0,hjust=1,vjust=0.5,face="bold"),  
        axis.title.x = element_text(colour="Black",size=8,angle=0,hjust=0.5,vjust=-1,face="bold"),
        axis.title.y = element_text(colour="Black",size=8,angle=90,hjust=0.5,vjust=1,face="bold"),
        plot.title = element_text(colour="black",size=10,angle=0,hjust=0.5,vjust=2,face="bold"),
        legend.title = element_text(colour="black",size=8,angle=0,hjust=0,vjust=2,face="bold"),
        legend.text = element_text(colour="black",size=8,angle=0,hjust=0,vjust=0.5,face="bold"),
        panel.background = element_rect(fill = Background_colour), legend.background = element_rect(fill = Background_colour))

g <- g + theme(aspect.ratio=1) 
g <- g + guides(fill=guide_legend(title="Sample Group"), colour=guide_legend(title="Sample Group"), shape= guide_legend(title="Sample Group"))


#print figure
print(g)

#export figures
ggsave(file=file.path(paste(results_file1,"/PCA-",Export_name,".emf",sep="")), width = plot_width, height = plot_height, units = c("cm"))
ggsave(file=file.path(paste(results_file1,"/PCA-",Export_name,".pdf",sep="")), width = plot_width, height = plot_height, units = c("cm"))

##################################################