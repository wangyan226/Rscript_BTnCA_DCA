####### Set working directory change \ into /
###
wd <- 'C:/Users/wangyan/Desktop/R'
setwd(wd)

######## Files to be loaded
########
### Data file (data from after script 0), 1st column sample names, 
### 2nd column sample group, further column analyte values
##
Data_summary <- read.delim('Data/Data_clean/Data_summary-Prac_PRO_BT.csv', header = FALSE, sep=",",stringsAsFactors=FALSE)
statistics <- read.delim('Data/Data_clean/Kruskal-Wallis_statistics-Prac_PRO_BT.csv', header = FALSE, sep=",",stringsAsFactors=FALSE)
Protein_info <- read.delim("Data/Data_clean/1_Metaproteomic_Analysis_Protein_group_Functions_Taxa_Abundance-Prac_edited.csv", 
                           sep=",", stringsAsFactors = FALSE)


######## CSV export name with adjusted p-values (String)
###
folder = paste(getwd(),"/","Results/","3_KEGG_Pathway-Prac-Bacteroides_thetaiotaomicron","/Relative_intensity/",sep="")
file_list = list.files(path=folder, pattern = "Data_wide-Prac-KO-", all.files=FALSE, full.names=FALSE)


#######################
#### create directories
dir.create(path=paste(getwd(),"/","Results/7_Prac_PRO_BT/",sep=""))
results_file <- paste(getwd(),"/","Results/7_Prac_PRO_BT/",sep="")


#########Order
#Order = c("Ca_DCA  /  Ca_control","Co_DCA  /  Co_control","Co_control  /  Ca_control", "Co_DCA  /  Ca_DCA" )
#Order = c("Bt_DCA  /  Bt_control","Co_DCA  /  Co_control","Co_control  /  Bt_control", "Co_DCA  /  Bt_DCA" )
 Order = c("Bt_DCA  /  Bt_control","Ca_DCA  /  Ca_control","Co_DCA  /  Co_control",   "Co_control  /  Bt_control",  "Co_DCA  /  Bt_DCA","Co_control  /  Ca_control", "Co_DCA  /  Ca_DCA", "Ca_control  /  Bt_control", "Ca_DCA  /  Bt_DCA")



IS.PATHWAY = FALSE



##########################
#############################
###### load required packages
if(require(dplyr)==F){install.packages('dplyr')}
if(require(miscTools)==F){install.packages('miscTools')}
if(require(multcompView)==F){install.packages('multcompView')}
if(require(dunn.test)==F){install.packages('dunn.test')}
if(require(userfriendlyscience)==F){install.packages('userfriendlyscience')}
if(require(doBy)==F){install.packages('doBy')}
if(require(paletteer)==F){install.packages('paletteer')}
if(require(ggplot2)==F){install.packages('ggplot2')}

require(dplyr)
require(miscTools)
require(multcompView)
require(dunn.test)
require(userfriendlyscience) 
require(doBy)
require(reshape2)
require(paletteer)
require(ggplot2)
  
library(dplyr)
library(ggplot2)


#Trim the raw data
data = Data_summary[,-cbind(3,5:7)]
colnames(data) = data[1,]
data = data[-1,]
library(reshape2)
data2 = dcast(data, Analyte ~ Group, value.var = "Mean")

p_value = statistics[,-cbind(2:5)]
colnames(p_value) = p_value[1,]
p_value = p_value[-1,]


#Merge
Sum = merge(p_value,data2,by = "Analyte")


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

# Subset the comparison groups
i=1
No_d = c()
Pair_compr_summary = c()
for(i in 1:(length(Group_pairings))){
  Pair_n <- Group_pairings[i]
  Group_1 = strsplit(Pair_n,split = " - ") [[1]][1]
  Group_2 = strsplit(Pair_n,split = " - ")[[1]][2]
  
  if (Pair_n %in% colnames(Sum)){
    Pair_n = Pair_n
  }else{Pair_n = paste(Group_2, "-", Group_1)}
  
  Pair_compr_n = subset(Sum,Sum[,Pair_n]<= 0.05)
  
  if (nrow(Pair_compr_n) != 0){
    
    Pair_compr_i = Pair_compr_n[,c("Analyte",Pair_n,Group_1,Group_2)]
    
    Pair_compr_output = Pair_compr_i
    Pair_compr_output[,c(2:4)] = as.numeric(unlist(Pair_compr_output[,c(2:4)]))
    Pair_compr_output$Log2FC = log2(Pair_compr_output[,Group_2] / Pair_compr_output[,Group_1])
    
    Pair_compr_m =  Pair_compr_output[,c("Analyte",Pair_n,"Log2FC")]
    Pair_compr_m$Pair = Pair_n
    colnames(Pair_compr_m)[2] = "P_adjust"
    
    Pair_compr_summary = rbind(Pair_compr_summary,Pair_compr_m)
    #write.csv(Pair_compr_output,file=file.path(paste(results_file1,"/P_Log2FC_", Pair_n, ".csv",sep="")),row.names=FALSE)
  }else{
    No_d = rbind(No_d,Pair_n)
    #write.csv(No_d,file=file.path(paste(results_file1,"/P_no_differences.csv",sep="")),row.names=FALSE)
  }
}
Pair_compr_summary$stars <- symnum(Pair_compr_summary$P_adjust, 
                                   symbols   = c("***","**","*",".",NA),
                                   cutpoints = c(0,  .001,.01,.05, .1, 1),
                                   corr      = FALSE
)
#write.csv(Pair_compr_summary,file=file.path(paste(results_file1,"/P_Log2FC_summary.csv",sep="")),row.names=FALSE)

####################################################################################
# Calculate log2FC
i=1
Pair_log2FC = c()

for(i in 1:(length(Group_pairings))){
  Pair_n <- Group_pairings[i]
  Group_1 = strsplit(Pair_n,split = " - ") [[1]][1]
  Group_2 = strsplit(Pair_n,split = " - ")[[1]][2]
  
  Pair_log2FC_i = Sum[,c("Analyte",Pair_n,Group_1,Group_2)]
  Pair_log2FC_i[,c(2:4)] = as.numeric(unlist(Pair_log2FC_i[,c(2:4)]))
  Pair_log2FC_i$Log2FC = log2(Pair_log2FC_i[,Group_2] / Pair_log2FC_i[,Group_1])
  Pair_log2FC_i$Pair = paste(Group_2, " - ", Group_1)
  Pair_log2FC_i = Pair_log2FC_i[,-c(3,4)]
  colnames(Pair_log2FC_i)[2]="P_adjust"
  
  Pair_log2FC = rbind(Pair_log2FC, Pair_log2FC_i)
}

Pair_log2FC$stars <- symnum(Pair_log2FC$P_adjust, 
                            symbols   = c("***","**","*",".",NA),
                            cutpoints = c(0,  .001,.01,.05, .1, 1),
                            corr      = FALSE
)


if(IS.PATHWAY == TRUE){
  Order_c = gsub("/","-",Order)
  Pair_log2FC_extend = subset(Pair_log2FC, Pair_log2FC$Pair %in% Order_c)
  write.csv(Pair_log2FC_extend,file=file.path(paste(results_file,"/P_Log2FC_extend.csv",sep="")),row.names=FALSE)}
 

#Annotate the P_Log2FC_extend file with functions
Sum_2 = merge(Pair_log2FC, Protein_info, by.x = "Analyte", by.y = "Master_protein")


################################
#######Input all the protein files for heatmap

for (f in 1:length(file_list)) {
  export_name = strsplit(file_list[f], split = "-")[[1]][4]
  
  #### create directories
  dir.create(path=paste(results_file,export_name,"/",sep=""))
  results_file1 <- paste(results_file,export_name,"/",sep="")
  
  ###################################
  ######################################
  file = paste(folder,"/",file_list[f],sep="")
  Pathway <- read.delim(file, header = FALSE, sep=",",stringsAsFactors=FALSE)
  

#Select wanted Pathway related proteins
colnames(Pathway) = Pathway[1,]
Pathway = Pathway[-1,]

prot_list = colnames(Pathway)[3:ncol(Pathway)]
prot_name = c()
prot_selected = c()
for (i in 1:length(prot_list)) {
  prot_name_i = strsplit(prot_list[i],split = "-") [[1]][1]
  prot_name = rbind (prot_name, prot_name_i)
  
  prot_selected_i = subset(Sum_2, Sum_2$KO_Function == prot_name_i)
  prot_selected = rbind(prot_selected, prot_selected_i)
}




prot_selected = prot_selected [,1:27]
prot_selected[,2:3] = as.numeric(unlist(prot_selected[,2:3]))

prot_selected$Pair = gsub("-","/",prot_selected$Pair)


#####################################
##################################
#################################
###################
Raw_fig <- prot_selected

#######################
############Heatmap
Fig = Raw_fig
Fig$LogLabel = Fig$Log2FC
Fig$LogLabel[is.na(Fig$stars)] = NA

Fig_sig = subset(Fig, Fig$P_adjust <= 0.05)
Analyte_ploted = unique(Fig_sig$Analyte)

if (length(Analyte_ploted)>1){

Fig_filtered = c()
for (j in 1:length(Analyte_ploted)) {
  Analyte_ploted_j = Analyte_ploted[j]
  Fig_filtered_j = subset(Fig, Fig$Analyte == Analyte_ploted_j)
  Fig_filtered = rbind(Fig_filtered,Fig_filtered_j)
}
}else{Fig_filtered = Fig}

Fig_filtered = Fig_filtered[,c(1:5,7:15, 21:28)]
Fig_filtered = distinct(Fig_filtered)
Fig_filtered [,c(2:3,22)] = as.numeric(unlist(Fig_filtered[,c(2:3,22)]))


Fig_plot = Fig_filtered[Fig_filtered$Pair %in% Order,]
Fig_plot$Pair =factor(Fig_plot$Pair, levels = Order)
Fig_plot$y = paste(Fig_plot$Analyte,":",Fig_plot$Discription)

q = ggplot(Fig_plot, aes(Pair,y, fill= Log2FC)) +  geom_tile() + geom_text(aes(label = stars), size = 3,vjust=2)  + scale_fill_gradient2(low = "blue", mid = "white", high= "red", midpoint = 0,na.value = 'grey88')
q
q + geom_text(aes(label = round(Fig_plot$LogLabel,3)), size = 3,vjust=(-0.5)) + theme(text = element_text(size=15),axis.text.x = element_text(angle = 45, hjust=1))


###############################
plot_width = 30
plot_height = 18
ggsave(filename= paste(results_file1,"Heatmap_",export_name,".pdf",sep=""), width = plot_width ,height = plot_height ,units = c("cm"))
ggsave(filename= paste(results_file1,"Heatmap_",export_name,".png",sep=""), width = plot_width ,height = plot_height ,units = c("cm"))


###########Volcano
my_colors <- paletteer::paletteer_d("lisa::FridaKahlo")
Fig_volcano = Fig[Fig$Pair %in% Order,]
Fig_volcano$Pair =factor(Fig_volcano$Pair, levels = Order)
write.csv(Fig_volcano,file=file.path(paste(results_file1,"/P_Log2FC_",export_name,".csv",sep="")),row.names=FALSE)

p = ggplot(data=Fig_volcano, aes(x=Log2FC, y=-log10(P_adjust), color = Fig_volcano$Pair)) + geom_point(color.codes = my_colors) + theme_minimal() 
p + geom_text(aes(label = Fig_volcano$Analyte), size = 3,vjust= -1,hjust="inward",check_overlap = TRUE) + theme(text = element_text(size=15),axis.text.x = element_text(angle = 45, hjust=1))

plot_width = 25
plot_height = 25
ggsave(filename= paste(results_file1,"Volcano_",export_name,".pdf",sep=""), width = plot_width ,height = plot_height ,units = c("cm"))
ggsave(filename= paste(results_file1,"Volcano_",export_name,".png",sep=""), width = plot_width ,height = plot_height ,units = c("cm"))


}




#############################
Sum_3 = merge(Sum,Sum_2,by = "Analyte")
write.csv(Sum_3,file=file.path(paste(results_file,"/P_Log2FC_proteins_sum.csv",sep="")),row.names=FALSE)

#####################################
##################################
#################################
###################
library(ggplot2)
Sum_3$Pair = gsub("-","/",Sum_3$Pair)

Raw_fig = Sum_3[Sum_3$Pair %in% Order,]
Raw_fig$Pair =factor(Raw_fig$Pair, levels = Order)


pair_list = unique(Raw_fig$Pair)
inf_list = subset(Raw_fig, Raw_fig$Log2FC == Inf|Raw_fig$Log2FC == (-Inf))
write.csv(inf_list,file=file.path(paste(results_file,"/~P_Log2FC_inf_list.csv",sep="")),row.names=FALSE)

for (i in 1:length(pair_list)) {
  
  pair_list_i = subset(Raw_fig, Raw_fig$Pair == pair_list[i])
  plot = distinct(pair_list_i)
  
  
  plot [,c(17:18)] = as.numeric(unlist(plot[,c(17:18)]))

  plot = subset(plot, plot$Log2FC != "Inf" & plot$Log2FC != "-Inf")
  plot$Pair = gsub("/","-",plot$Pair)
  
  p = ggplot(data=plot, aes(x=Log2FC, y=-log10(P_adjust))) + geom_point() + theme_minimal() 
  p + geom_text(aes(label = plot$Analyte), size = 3,vjust= -1,hjust="inward",check_overlap = TRUE) + theme(text = element_text(size=15),axis.text.x = element_text(angle = 45, hjust=1))
  
  plot_width = 60
  plot_height = 30
  ggsave(filename= paste(results_file,"Volcano_",unique(plot$Pair),".pdf",sep=""), width = plot_width ,height = plot_height ,units = c("cm"))
  ggsave(filename= paste(results_file,"Volcano_",unique(plot$Pair),".png",sep=""), width = plot_width ,height = plot_height ,units = c("cm"))
}



###########Plot
library(ggplot2)
Inf_FC <- inf_list
inf_list_name = unique(Inf_FC$Analyte)
Inf_FC_extend = c()
for (i in 1:length(inf_list_name)) {
  Inf_FC_extend_i = subset(Raw_fig, Raw_fig$Analyte == inf_list_name[i])
  Inf_FC_extend = rbind(Inf_FC_extend,Inf_FC_extend_i)
}

write.csv(Inf_FC_extend,file=file.path(paste(results_file,"/~P_Log2FC_inf_extend.csv",sep="")),row.names=FALSE)

#Inf_FC_extend$Y = paste( Inf_FC_extend$Analyte,":",Inf_FC_extend$Discription)
Fig_filtered_plot = Inf_FC_extend[,c(1,13:16)]
Fig_filtered_plot = unique(Fig_filtered_plot)
write.csv(Fig_filtered_plot,file=file.path(paste(results_file,"/~Inf_FC_abundance.csv",sep="")),row.names=FALSE)

Fig_filtered_plot2 = melt(Fig_filtered_plot, id = "Analyte")
Fig_filtered_plot2 [,c(2:3)] = as.numeric(unlist(Fig_filtered_plot2[,c(2:3)]))

p = ggplot(Fig_filtered_plot2,aes(variable,Analyte)) + geom_point(size = abs(log10(Fig_filtered_plot2$value)))

p + theme_bw()

plot_width = 10
plot_height = 100
#ggsave(filename= paste(results_file,"Inf_FC_plot.pdf",sep=""), width = plot_width ,height = plot_height ,units = c("cm"))
ggsave(filename= paste(results_file,"Inf_FC_plot.png",sep=""), width = plot_width ,height = plot_height ,units = c("cm"))
