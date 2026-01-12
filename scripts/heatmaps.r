#!/usr/bin/env Rscript
args = commandArgs(trailingOnly=TRUE)
# Uploading important libraries 
library(ggplot2)
library(ggalluvial)
library(reshape2)
library(RColorBrewer)

print(args)
a = read.table(args[1],header=T) 	
b = read.table(args[2],header=T) 	
c = read.table(args[3],header=T)
d = read.table(args[4],header=T)
target<-paste(args[5],'/',sep='') 				# output folder
file_name=args[6]								# file name
nstates = as.integer(args[7])					# number of states	
histone_marks_number = as.integer(args[8]) 		# number of histone marks 
sample_smoothing_window=args[9]					# smoothing window size
#key=toString(args[10])							# key either ChromHMM or EpiCSeg Not neede for this script
mode=toString(args[10])							# mode broad or narrow

# Remove DNA_methyl_column for chromHMM and EpiCseg
b$DNA_methyl = NULL
c$DNA_methyl = NULL

# Remove the  nu and sigma parameters from the emission matrix
emission_matrix = d[,-grep("nu|sigma|tau",colnames(d))]
colnames(emission_matrix) = colnames(a[1,c(4:dim(a)[2])]) # should put this in the try catch block to avoid error in future. 
colnames(emission_matrix)=c("states",c(colnames(emission_matrix)[2:dim(emission_matrix)[2]]))
em_ov = emission_matrix
# Column wise Normalization
for(x in 2:dim(emission_matrix)[2]){
	emission_matrix[,x]=(emission_matrix[,x] - min(emission_matrix[,x]))/(max(emission_matrix[,x]-min(emission_matrix[,x])))
}
emission_matrix_melt = melt(data=emission_matrix,id.vars="states")
emission_matrix_plot = ggplot(emission_matrix_melt, aes(x=variable, y=as.factor(states), fill=value)) + geom_tile() + scale_fill_gradient(low = "white", high = "#56B1F7") + geom_text(aes(label=round(value,2))) + ggtitle(paste(file_name,"emission_matrix",sep="_")) + theme(axis.text=element_text(size=16), axis.title=element_text(size=14,face="bold")) + ylab("States") + xlab("Marks")
ggsave(filename=paste(target,"/",file_name,'_Depmix_emission_matrix.png',sep=""),plot=emission_matrix_plot,device="png")

# Emission matrix with transformed values. 
emission_matrix = d[,-grep("nu|sigma|tau",colnames(d))]
colnames(emission_matrix) = colnames(a[1,c(4:dim(a)[2])]) # should put this in the try catch block to avoid error in future. 
colnames(emission_matrix)=c("states",c(colnames(emission_matrix)[2:dim(emission_matrix)[2]]))
DNA_methyl = 1/(1+exp(-emission_matrix$DNA_methyl))
emission_matrix$DNA_methyl = NULL
for(x in 2:dim(emission_matrix)[2]){
	 emission_matrix[,x]=exp(emission_matrix[,x])
}
emission_matrix$DNA_methyl = DNA_methyl
temp_em = emission_matrix
# Column wise Normalization
for(x in 2:dim(emission_matrix)[2]){
	emission_matrix[,x]=(emission_matrix[,x] - min(emission_matrix[,x]))/(max(emission_matrix[,x]-min(emission_matrix[,x])))
}
emission_matrix_melt = melt(data=emission_matrix,id.vars="states")
emission_matrix_plot = ggplot(emission_matrix_melt, aes(x=variable, y=as.factor(states), fill=value)) + geom_tile() + scale_fill_gradient(low = "white", high = "#56B1F7") + geom_text(aes(label=round(value,2))) + ggtitle(paste(file_name,"emission_matrix",sep="_")) + theme(axis.text=element_text(size=16), axis.title=element_text(size=14,face="bold")) + ylab("States") + xlab("Marks")
ggsave(filename=paste(target,"/",file_name,'_Depmix_emission_matrix_transformed.png',sep=""),plot=emission_matrix_plot,device="png")

# Emission matrix using percentile normalization
perc.rank <- function(x) trunc(rank(x))/length(x)
for(x in 2:dim(temp_em)[2]){
	temp_em[,x]=perc.rank(temp_em[,x])
	em_ov[,x]=perc.rank(em_ov[,x])
}
emission_matrix_melt = melt(data=temp_em,id.vars="states")
emission_matrix_plot = ggplot(emission_matrix_melt, aes(x=variable, y=as.factor(states), fill=value)) + geom_tile() + scale_fill_gradient(low = "white", high = "#56B1F7") + geom_text(aes(label=round(value,2))) + ggtitle(paste(file_name,"emission_matrix",sep="_")) + theme(axis.text=element_text(size=16), axis.title=element_text(size=14,face="bold")) + ylab("States") + xlab("Marks")
ggsave(filename=paste(target,"/",file_name,'_Depmix_emission_matrix_percentize_transformed.png',sep=""),plot=emission_matrix_plot,device="png")

# Emission matrix percentize nontransformed 
emission_matrix_melt = melt(data=em_ov,id.vars="states")
emission_matrix_plot = ggplot(emission_matrix_melt, aes(x=variable, y=as.factor(states), fill=value)) + geom_tile() + scale_fill_gradient(low = "white", high = "#56B1F7") + geom_text(aes(label=round(value,2))) + ggtitle(paste(file_name,"emission_matrix",sep="_")) + theme(axis.text=element_text(size=16), axis.title=element_text(size=14,face="bold")) + ylab("States") + xlab("Marks")
ggsave(filename=paste(target,"/",file_name,'_Depmix_emission_matrix_percentize.png',sep=""),plot=emission_matrix_plot,device="png")



# Function to create Heatmap plot
heatmap_plot = function(data_frame,color_states,file_name,output_dir,nstates,plot_code){
	data_frame$length = data_frame$end - data_frame$start
	data_frame = data_frame[!is.na(as.numeric(as.character(data_frame$state))),] # converting states to numeric so states other then numeric (LMR.UMR,outliers etc) would be converted to NAs and then finally removed 
	temp = data_frame[,c(4:dim(data_frame)[2])]
	# Normalize the read counts by length 
	for(x in 2:(2 + histone_marks_number-1)){
		temp[,x]=log(1 + temp[,x]/temp$length)
	}
	temp$length = NULL
	heatmap = aggregate(.~state,data=temp,mean,na.rm=TRUE)
	colnames(heatmap)=c("states",c(colnames(heatmap)[2:dim(heatmap)[2]]))
	# Column wise Normalization
	for(x in 2:dim(heatmap)[2]){
		heatmap[,x]=(heatmap[,x] - min(heatmap[,x]))/(max(heatmap[,x]-min(heatmap[,x])))
	}
	heatmap_melt = melt(data=heatmap,id.vars="states")
	heatmap = ggplot(heatmap_melt, aes(x=variable, y=as.factor(states), fill=value)) + geom_tile() + scale_fill_gradient(low = "white", high = "#56B1F7") + geom_text(aes(label=round(value,2))) + ggtitle(paste(file_name,"heatmap",sep="_")) + theme(axis.text=element_text(size=16), axis.title=element_text(size=14,face="bold")) + ylab("States") + xlab("Marks")
	ggsave(filename=paste(target,"/",plot_code,file_name,'_heatmap.png',sep=""),plot=heatmap,device="png")
}


heatmap_plot(a,cols,paste(file_name,"_",sample_smoothing_window,"_mix",sep=""),target,nstates,"001_")
heatmap_plot(b,cols,paste(file_name,"_","ChromHMM",sep=""),target,nstates,"002_")
heatmap_plot(c,cols,paste(file_name,"_","EpiCSeg",sep=""),target,nstates,"003_")



#/vol/NGSEpiSB/projects/researchers/nihit/Mixture_model_segmentation/Mouse/output/test_folder_2022_03_15$ singularity exec -B /vol/NGSEpiSB/  /vol/NGSEpiSB/projects/researchers/nihit/Mixture_model_segmentation/Mouse/src/singularity/mixmodel mixture_model -i /vol/NGSEpiSB/projects/researchers/nihit/Mixture_model_segmentation/Mouse/src/scripts/input_sheets/lv_1_13_5_input_sheet.txt -b 1000 -n 5 -o /vol/NGSEpiSB/projects/researchers/nihit/Mixture_model_segmentation/Mouse/output/test_folder_2022_03_15 -f lv_1_13_5 -g mm10 -s 50000 -m broad