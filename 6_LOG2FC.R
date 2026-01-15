####### Set working directory change \ into /
#######
### e.g 'W:/Sven_Haange/1_Statics_course-Trier'
###
wd <- 'C:/Users/wangyan/Desktop/R'
setwd(wd)

######## Files to be loaded
########
###
Data_summary <- read.delim('Data/Data_clean/Data_summary-Prac_PTW_CA.csv', header = FALSE, sep=",",stringsAsFactors=FALSE)
statistics <- read.delim('Data/Data_clean/Kruskal-Wallis_statistics-Prac_PTW_CA.csv', header = FALSE, sep=",",stringsAsFactors=FALSE)

######## CSV export name with adjusted p-values (String)
###
export_name <- as.character("Prac_PTW_CA")

#### create directories
dir.create(path=paste(getwd(),"/","Results/6_",export_name,"/",sep=""))
results_file1 <- paste(getwd(),"/","Results/6_",export_name,"/",sep="")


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
  write.csv(Pair_compr_output,file=file.path(paste(results_file1,"/P_Log2FC_", Pair_n, ".csv",sep="")),row.names=FALSE)
  }else{
    No_d = rbind(No_d,Pair_n)
    write.csv(No_d,file=file.path(paste(results_file1,"/P_no_differences.csv",sep="")),row.names=FALSE)
  }
}
  Pair_compr_summary$stars <- symnum(Pair_compr_summary$P_adjust, 
                                     symbols   = c("****","***","**","*",NA),
                                     cutpoints = c(0,.0001,  .001,.01,.05, 1),
                            corr      = FALSE
                            )
  write.csv(Pair_compr_summary,file=file.path(paste(results_file1,"/P_Log2FC_summary.csv",sep="")),row.names=FALSE)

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
                              symbols   = c("****","***","**","*",NA),
                              cutpoints = c(0,.0001,  .001,.01,.05, 1),
                     corr      = FALSE
  )
  
  
  write.csv(Pair_log2FC,file=file.path(paste(results_file1,"/P_Log2FC_extend.csv",sep="")),row.names=FALSE)
  
##########Visulization
########## Set working directory change \ into /
##########Modified files to be loaded
  #######
  library(ggplot2)
  library(tidyr)
  
  Raw_fig <- read.delim('Data/Data_clean/P_Log2FC_extend_BT_edited.csv', header = FALSE, sep=",",stringsAsFactors=FALSE)
  
  colnames(Raw_fig) = Raw_fig[1,]
  Raw_fig = Raw_fig[-1,]
  Raw_fig[,2:3] = as.numeric(unlist(Raw_fig[,2:3]))

  Raw_fig$stars <- symnum(Raw_fig$P_adjust, 
                              symbols   = c("****","***","**","*",NA),
                              cutpoints = c(0,.0001,  .001,.01,.05, 1),
                              corr      = FALSE
  )
  Raw_fig$Pair = gsub("-","/",Raw_fig$Pair)
  
###################################################
  ############Heatmap
  Fig = Raw_fig
  Fig$LogLabel = Fig$Log2FC
  Fig$LogLabel[is.na(Fig$stars)] = NA
  
  Fig_sig = subset(Fig, Fig$P_adjust <= 0.05)
  Analyte_ploted = unique(Fig_sig$Analyte)
  Fig_filtered = c()
  for (i in 1:length(Analyte_ploted)) {
    Analyte_ploted_i = Analyte_ploted[i]
    Fig_filtered_i = subset(Fig, Fig$Analyte == Analyte_ploted_i)
    Fig_filtered = rbind(Fig_filtered,Fig_filtered_i)
  }
  #Fig_filtered$Analyte <- gsub("^.", "", Fig_filtered$Analyte)
  #Fig_filtered$Pair =factor(Fig_filtered$Pair, levels = c("Ca_DCA  /  Ca_control","Co_DCA  /  Co_control","Co_control  /  Ca_control", "Co_DCA  /  Ca_DCA" ))
   Fig_filtered$Pair =factor(Fig_filtered$Pair, levels = c("Bt_DCA  /  Bt_control","Co_DCA  /  Co_control","Co_control  /  Bt_control", "Co_DCA  /  Bt_DCA" ))
  #Fig_filtered$Pair =factor(Fig_filtered$Pair, levels = c("Bt_DCA  /  Bt_control","Ca_DCA  /  Ca_control","Co_DCA  /  Co_control",   "Co_control  /  Bt_control",  "Co_DCA  /  Bt_DCA","Co_control  /  Ca_control", "Co_DCA  /  Ca_DCA")) #, "Ca_control  /  Bt_control", "Ca_DCA  /  Bt_DCA"))
  
  # #Time course
  # Fig_filtered$Pair =factor(Fig_filtered$Pair, levels = c("Bt_control_6h  /  Bt_control_3h","Bt_DCA_6h  /  Bt_DCA_3h","Ca_control_6h  /  Ca_control_3h","Ca_DCA_6h  /  Ca_DCA_3h",  "Co_control_6h  /  Co_control_3h","Co_DCA_6h  /  Co_DCA_3h")) 
  # 
  # 
  # #6h
  # Fig_filtered$Pair =factor(Fig_filtered$Pair, levels = c("Bt_DCA_6h  /  Bt_control_6h","Ca_DCA_6h  /  Ca_control_6h",  "Co_DCA_6h  /  Co_control_6h","Co_control_6h  /  Ca_control_6h" ,"Co_DCA_6h  /  Ca_DCA_6h" ,"Co_control_6h  /  Bt_control_6h" ,"Co_DCA_6h  /  Bt_DCA_6h" , "Ca_control_6h  /  Bt_control_6h", "Ca_DCA_6h  /  Bt_DCA_6h"))
  # 
  # #3h
  # Fig_filtered$Pair =factor(Fig_filtered$Pair, levels = c("Bt_DCA_3h  /  Bt_control_3h","Ca_DCA_3h  /  Ca_control_3h",  "Co_DCA_3h  /  Co_control_3h","Co_control_3h  /  Ca_control_3h" ,"Co_DCA_3h  /  Ca_DCA_3h" ,"Co_control_3h  /  Bt_control_3h" ,"Co_DCA_3h  /  Bt_DCA_3h" , "Ca_control_3h  /  Bt_control_3h", "Ca_DCA_3h  /  Bt_DCA_3h"))
  # 
  # #DCA
  # Fig_filtered$Pair =factor(Fig_filtered$Pair, levels = c("Bt_DCA_3h  /  Bt_control_3h","Bt_DCA_6h  /  Bt_control_6h","Ca_DCA_3h  /  Ca_control_3h", "Ca_DCA_6h  /  Ca_control_6h", "Co_DCA_3h  /  Co_control_3h","Co_DCA_6h  /  Co_control_6h"))
  #                           
  # #Co-culture
  # Fig_filtered$Pair =factor(Fig_filtered$Pair, levels = c("Co_control_3h  /  Ca_control_3h" ,"Co_control_6h  /  Ca_control_6h" ,"Co_DCA_3h  /  Ca_DCA_3h" ,"Co_DCA_6h  /  Ca_DCA_6h" ,"Co_control_3h  /  Bt_control_3h" ,"Co_control_6h  /  Bt_control_6h" ,"Co_DCA_3h  /  Bt_DCA_3h" ,"Co_DCA_6h  /  Bt_DCA_6h"))
  # 
  # #Difference between species
  # Fig_filtered$Pair =factor(Fig_filtered$Pair, levels = c("Ca_control_3h  /  Bt_control_3h","Ca_control_6h  /  Bt_control_6h", "Ca_DCA_3h  /  Bt_DCA_3h","Ca_DCA_6h  /  Bt_DCA_6h"))
  # 


  
  Fig_filtered_plot = Fig_filtered %>% drop_na(Pair)
  p = ggplot(Fig_filtered_plot, aes(Pair,Analyte, fill= Log2FC)) +  geom_tile() + geom_text(aes(label = stars), size = 3#,vjust=2
 )  + scale_fill_gradient2(low = "blue", mid = "white", high= "red", midpoint = 0)
  p
  #p + geom_text(aes(label = round(Fig_filtered$LogLabel,3)), size = 3,vjust=(-0.5)) 
 p + theme(text = element_text(size=10),axis.text.x = element_text(angle = 30, hjust=1))
  
 
  #######################
 export_name <- as.character("Prac_PTW_BT")
 
 #### create directories
 dir.create(path=paste(getwd(),"/","Results/6_",export_name,"/",sep=""))
 results_file1 <- paste(getwd(),"/","Results/6_",export_name,"/",sep="")
 
 
  Export_name = "Prac_PTW_BT"
  plot_width = 12
  plot_height = 16
  ggsave(filename= paste(results_file1,"Heatmap_ptw_withP_",Export_name,".pdf",sep=""), width = plot_width ,height = plot_height ,units = c("cm"))
  ggsave(filename= paste(results_file1,"Heatmap_ptw_withP_",Export_name,".png",sep=""), width = plot_width ,height = plot_height ,units = c("cm"))
  
  
  
  
  
  
  
  
  
#############################  
###########################
############Bar
  Fig_filtered = c()
  for (i in 1:length(Analyte_ploted)) {
    Analyte_ploted_i = Analyte_ploted[i]
    Fig_filtered_i = subset(Fig_sig, Fig_sig$Analyte == Analyte_ploted_i)
    Fig_filtered = rbind(Fig_filtered,Fig_filtered_i)
  }
  Fig_filtered$Analyte <- gsub("^.", "", Fig_filtered$Analyte)
  #  Fig_filtered$Pair =factor(Fig_filtered$Pair, levels = c("Ca_DCA  /  Ca_control","Co_DCA  /  Co_control","Co_control  /  Ca_control", "Co_DCA  /  Ca_DCA" ))
  #  Fig_filtered$Pair =factor(Fig_filtered$Pair, levels = c("Bt_DCA  /  Bt_control","Co_DCA  /  Co_control","Co_control  /  Bt_control", "Co_DCA  /  Bt_DCA" ))
  Fig_filtered$Pair =factor(Fig_filtered$Pair, levels = c("Bt_DCA  /  Bt_control","Ca_DCA  /  Ca_control","Co_DCA  /  Co_control",   "Co_control  /  Bt_control",  "Co_DCA  /  Bt_DCA","Co_control  /  Ca_control", "Co_DCA  /  Ca_DCA", "Ca_control  /  Bt_control", "Ca_DCA  /  Bt_DCA"))
  
  p = ggplot(data = Fig_filtered, mapping = aes(x = -log10(P_adjust), y = Analyte, fill= Log2FC)) + geom_bar(stat = 'identity') + scale_fill_gradient2(low = "navy", mid = "white", high= "tomato", midpoint = 0)
  p  + facet_grid(cols = vars(Fig_filtered$Pair)) + theme_bw()

  
  #######################
  Export_name = "CA_without0h"
  plot_width = 26
  plot_height = 18
  ggsave(filename= paste(results_file1,"Bar_ptw_withP_",Export_name,".pdf",sep=""), width = plot_width ,height = plot_height ,units = c("cm"))
  ggsave(filename= paste(results_file1,"Bar_ptw_withP_",Export_name,".png",sep=""), width = plot_width ,height = plot_height ,units = c("cm"))
  
  
  
  ###########Volcano
  #########Order
  Order = c("Ca_DCA  /  Ca_control","Co_DCA  /  Co_control","Co_control  /  Ca_control", "Co_DCA  /  Ca_DCA" )
#  Order = c("Bt_DCA  /  Bt_control","Co_DCA  /  Co_control","Co_control  /  Bt_control", "Co_DCA  /  Bt_DCA" )
  
  
 # my_colors <- paletteer::paletteer_d("lisa::FridaKahlo")   , color = Fig_volcano_i$Pair
  Fig_volcano = subset(Raw_fig,Raw_fig$Pair %in% Order)
  Fig_volcano$Pair =factor(Fig_volcano$Pair, levels = Order)
  
  
  pair_list = unique(Fig_volcano$Pair)
  for (i in 1:length(pair_list)) {
    pair_i = pair_list[i]
    Fig_volcano_i = subset(Fig_volcano,Fig_volcano$Pair == pair_i)
    
    p = ggplot(data=Fig_volcano_i, aes(x=Log2FC, y=-log10(P_adjust))) + geom_point() + theme_minimal() 
    p + geom_text(aes(label = Fig_volcano_i$Analyte), size = 3, vjust=-1,hjust="inward",check_overlap = TRUE) + theme(text = element_text(size=15),axis.text.x = element_text(angle = 0, hjust=1))
    
    
    pair_i = gsub("/","-",pair_i)
    plot_width = 30
    plot_height = 20
    ggsave(filename= paste(results_file1,"Volcano_",pair_i,".pdf",sep=""), width = plot_width ,height = plot_height ,units = c("cm"))
    ggsave(filename= paste(results_file1,"Volcano_",pair_i,".png",sep=""), width = plot_width ,height = plot_height ,units = c("cm"))
    
  }
  
  
  
  
  
  
  
############Plots  
  p = ggplot(Fig_filtered,aes(P_adjust,Analyte)) + geom_point(size = abs(Raw_fig$Log2FC))  
  p  + facet_grid(cols = vars(Fig_filtered$Pair)) + theme_bw()



#######################
  p = axis.text.x = element_text(angle = 45, hjust=1) 
  p + facet_grid(cols = vars(Raw_fig$Pair)) + theme_bw()
#  , colour = Treatment+ xlab("Incubation time (days)") + ylab("Sequence ID : Taxonomy") + scale_y_discrete(position = "right") + scale_color_manual(values = treat)
  

 
  
