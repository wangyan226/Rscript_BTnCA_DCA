######################################################
###### Principal component analysis (PCA)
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

#### Set working directory
setwd("Y:/Home/wangyan/Cloud/Research/~1. Manuscript/202407_RedoVan4_YW/R")

###### INPUT: Load data
raw_data <- read.delim(file="Data/Data_clean/KEGG_pathways-Revise-rel_intensities_CA_edited.csv", header=FALSE, sep=",")

### Title of plots
Export_name <- "C. aero"

#### create directories
dir.create(path=paste(getwd(),"/Results/5_",Export_name,"/",sep=""), showWarnings=FALSE, recursive=TRUE)
results_file1 <- paste0(getwd(),"/Results/5_",Export_name,"/")

## OPTIONAL: List of sample colours
colour_data <- read.delim(file="Data/Group_colour_shape_new - CA.csv", header=TRUE, sep=",")

Define_group_colours <- TRUE
do_ellipse <- TRUE
point_size <- 2
label_samples_in_plot <- FALSE
label_size <- 3
Background_colour <- "whitesmoke"
plot_width <- as.numeric(15)
plot_height <- as.numeric(10)

##############################################################
## Correct data with new column names and change data to numeric
rawdata_2 <- raw_data
colnames(rawdata_2)[1:2] <- c("Sample","Group")
colnames(rawdata_2)[3:ncol(rawdata_2)] <- as.character(1:(ncol(raw_data)-2))
rawdata_3 <- rawdata_2[2:nrow(rawdata_2),]
rawdata_3[,3:ncol(rawdata_3)] <- lapply(rawdata_3[,3:ncol(rawdata_3),drop=FALSE], function(x) as.numeric(as.character(x)))
rawdata <- rawdata_3
rownames(rawdata) <- seq_len(nrow(rawdata))

## If group colours defined make colour vector
if(Define_group_colours == TRUE) {
  colnames(colour_data) <- c("Group","Colour","Shape")
  Group_colours <- as.vector(colour_data$Colour)
  names(Group_colours) <- colour_data$Group
  Group_fill <- Group_colours
  Group_shape <- as.numeric(as.character(colour_data$Shape))
  names(Group_shape) <- colour_data$Group
  if(min(Group_shape, na.rm=TRUE) > 20){Group_colours <- "Black"}
}

############################ PCA-plot
## all missing values to zero
rawdata[is.na(rawdata)] <- 0

rawdata <- rawdata[!rawdata$Group %in% c("Bt_0h","Ca_0h"), ]   

## Remove any columns with only 0 values
data <- rawdata[,colSums(rawdata[,3:ncol(rawdata),drop=FALSE] != 0) != 0 | seq_len(ncol(rawdata)) <= 2,drop=FALSE]
colnames(data)[1:2] <- c("Sample","Group")
data$Group <- factor(data$Group)

## Statistics PERMANOVA
set.seed(123)
Significance <- adonis2(data[,3:ncol(data)] ~ Group, data=data, method="bray", permutations=999)
stat_p <- Significance$`Pr(>F)`[1]
stat_label <- if (stat_p <= 0.001) {  "p ≤ 0.001"} else {
  paste0("p = ", formatC(stat_p, format = "f", digits = 4))
}

## >>> <<<
meta <- data.frame(
  culture = ifelse(grepl("^Co", data$Group), "Co", "mono"),
  DCA     = ifelse(grepl("DCA", data$Group), "DCA", "control"))
set.seed(123)
res_terms <- adonis2(data[,3:ncol(data)] ~ culture * DCA, data = meta,
                     method = "bray", permutations = 999, by = "terms")
print(res_terms)
write.csv(as.data.frame(res_terms),
          paste0(results_file1, "PERMANOVA_terms_", Export_name, ".csv"))
## >>>  <<<

## Get data, sample names & sample groups
sample.data <- data[,3:ncol(data),drop=FALSE]
sample.name <- data[,1]
sample.group <- data$Group

## PCA calculated
sample.pca <- prcomp(sample.data, center=TRUE, scale.=TRUE)
print(sample.pca)
summary(sample.pca)

## plot principal component variances
plot(sample.pca, type="l")
pdf(paste0(results_file1,"PCA_diagnostic.pdf"))
plot(sample.pca, type="l")
dev.off()
emf(paste0(results_file1,"PCA_diagnostic.emf"))
plot(sample.pca, type="l")
dev.off()

## Variances
variances_pca <- as.vector((sample.pca$sdev)^2 / sum(sample.pca$sdev^2))

#### plot PCA
df_out <- as.data.frame(sample.pca$x)
df_out$Group <- sample.group
df_out$Sample <- sample.name
plot_data <- df_out[,c("Sample","Group","PC1","PC2")]
sample.name <- plot_data$Sample

## Define group colours and shapes
g <- ggplot(plot_data, aes(x=PC1, y=PC2, colour=Group, fill=Group, shape=Group)) + geom_point(size=point_size)
if(Define_group_colours == TRUE) {
  g <- g + scale_colour_manual(values=Group_colours) + scale_fill_manual(values=Group_fill) + scale_shape_manual(values=Group_shape)
}

## Ellipse with 95% confidence level
if(do_ellipse == TRUE) {
  g <- g + stat_ellipse(geom="polygon", level=0.95, alpha=0.3)
}

g <- g + geom_point(size=point_size)

## Label samples
if(label_samples_in_plot == TRUE) {
  g <- g + geom_text(aes(label=Sample), hjust=0.5, vjust=1.3, size=label_size)
}

### Formatting the figure
g <- g + theme(legend.direction="horizontal", legend.position="top")
g <- g + theme_bw()
g <- g + ggtitle(paste0("PCA of ",Export_name," (PERMANOVA ",stat_label,")")) +
  xlab(paste0("PC 1 (Variance explained ",round(100*variances_pca[1],2),"%)")) +
  ylab(paste0("PC 2 (Variance explained ",round(100*variances_pca[2],2),"%)")) +
  theme(axis.text.x=element_text(colour="Black",size=8,angle=0,hjust=0.5,vjust=0,face="bold"),
        axis.text.y=element_text(colour="black",size=8,angle=0,hjust=1,vjust=0.5,face="bold"),
        axis.title.x=element_text(colour="Black",size=8,angle=0,hjust=0.5,vjust=-1,face="bold"),
        axis.title.y=element_text(colour="Black",size=8,angle=90,hjust=0.5,vjust=1,face="bold"),
        plot.title=element_text(colour="black",size=10,angle=0,hjust=0.5,vjust=2,face="bold"),
        legend.title=element_text(colour="black",size=8,angle=0,hjust=0,vjust=2,face="bold"),
        legend.text=element_text(colour="black",size=8,angle=0,hjust=0,vjust=0.5,face="bold"),
        panel.background=element_rect(fill=Background_colour),
        legend.background=element_rect(fill=Background_colour))
g <- g + theme(aspect.ratio=1)
g <- g + guides(fill=guide_legend(title="Sample Group"), colour=guide_legend(title="Sample Group"), shape=guide_legend(title="Sample Group"))

## print figure
print(g)

## export figures
ggsave(file=file.path(paste0(results_file1,"/PCA-revise-",Export_name,".emf")), plot=g, width=plot_width, height=plot_height, units="cm", device=devEMF::emf)
ggsave(
  filename=file.path(results_file1, paste0("PCA-revise-", Export_name, ".pdf")),
  plot=g, width=plot_width, height=plot_height,
  units="cm", device=cairo_pdf
)
##################################################