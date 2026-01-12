#!/usr/bin/env Rscript

# Loading necessary libraries
library(ggplot2)
library(reshape2)



args = commandArgs(trailingOnly=TRUE)
data = read.table(args[1],header=TRUE) # Remove the 1000 after the script is optimised
gf_data =read.table(args[2]) # Remove the 1000 after the script is optimised
output = dirname(args[1])
#temp_name = strsplit(basename(args[1]),split="_")
#filename = paste(unlist(temp_name)[1:5],collapse="_") # In case working with t7600 or DEEP sample. 
histone_marks_number = as.integer(args[3])
filename = args[4]

cat("Report file will be saved in the ",output,"/ directory as ",paste(filename,"_preprocessing_report.txt","\n",sep=""))
cat("==========================================================\n")
# Setting the data
colnames(gf_data) = colnames(data)

# Setting the threshold for filtering step (* for quantile method refer to the old_scripts)
cat("Threshold for hisone marks is 1000 reads, whereas for DNA methylation data is 75 read coverage. \n")
d_cutoff = 75
pruned_data=gf_data
# Applying Histone marks cutoff // for loop starts at 4th column (first histone mark) until + number of histone marks after 3 columns(chr,start,end)
for(i in 4:(3+histone_marks_number)){
	pruned_data=subset(pruned_data,pruned_data[,i]<=quantile(pruned_data[,i],prob=.999))
}
# Temporary variable to store information of data removed
temp = dim(subset(gf_data,gf_data[,3+histone_marks_number+1] > d_cutoff))[1] *1000
temp2=(dim(gf_data)[1]-dim(pruned_data)[1])*1000

# Applying DNA methylation cutoff (Coverage is the next column after histone mark that is why +1)
pruned_data=subset(pruned_data,pruned_data[,3+histone_marks_number+1]<= d_cutoff)

# Creating report for pruned data
# Printing report on the screen. 
genome_size = dim(data)[1]*1000
genome_filt_size = dim(gf_data)[1]*1000
filtered_gaps_bp = genome_size - genome_filt_size
genome_pruned_size = dim(pruned_data)[1]*1000
sink(paste(output,paste(filename,"_preprocessing_report.txt",sep=""),sep="/"))
print(paste0("Original genome size (bp): ", genome_size),row.names=FALSE)
print(paste0("Size after filtering gaps (bp): ", genome_filt_size ),row.names=FALSE)
print(paste0("Size of the final matrix (bp): ", genome_pruned_size),row.names=FALSE)
print(paste0("Total bp filtered based on gaps(file):", filtered_gaps_bp,", ",round(((filtered_gaps_bp/genome_size)*100),4)," percentage removal"),row.names=FALSE)
print(paste0("Total bp filtered based on histone marks cutoff: ", temp2,", ",round(((temp2/genome_size)*100),4)," percentage removal"),row.names=FALSE)
print(paste0("Total bp filtered based on DNA methylation cutoff: ", temp,", ",round(((temp/genome_size)*100),4)," percentage removal"),row.names=FALSE)
sink()
rm(temp,temp2)
summary(pruned_data)
# adding methyl percentage
pruned_data$sm_meth_perc = round((pruned_data$smooth.meth/pruned_data$smooth.cov),2)
pruned_data$raw_meth_perc = round((pruned_data$raw.meth/pruned_data$raw.cov),2)
# Printing the summary on the screen of the final matrix


# Prepare data for the distribution graph. Adding new column with raw methylation percentage and id for the dataframe 
data$raw_meth_perc = round((data$raw.meth/data$raw.cov),2)
data$id = c(rep("original",dim(data)[1]))
gf_data$raw_meth_perc = round((gf_data$raw.meth/gf_data$raw.cov),2)
gf_data$id = c(rep("original_gap_filtered",dim(gf_data)[1]))
pruned_data$raw_meth_perc = round((pruned_data$raw.meth/pruned_data$raw.cov),2)
pruned_data$id = c(rep("preprocessed",dim(pruned_data)[1]))

# Dataframes can be written to a file for future mixture model


########### WRITE THE FILE TO THE OUTPUT FOLDER FOR THE START OF THE MIXTURE MODEL #########################################
write.table(pruned_data,file=paste(output,paste(filename,"_50kbS_mixtureModel_filtered_matrix.txt",sep=""),sep="/"),sep="\t",quote=FALSE,row.names=F) # row.names=F added on 2020.08.24 if does not work remove the part and also change $1,$2,$3 in $2,$3,$4 in main script.


# Reshaping the dataframe for the density plots 
a = melt(data[,c(seq(4, 3+histone_marks_number,1),dim(data)[2])],id.vars="id")
b = melt(gf_data[,c(seq(4, 3+histone_marks_number,1),dim(gf_data)[2])],id.vars="id")
c = melt(pruned_data[,c(seq(4, 3+histone_marks_number,1),dim(pruned_data)[2])],id.vars="id")
e = rbind(a,b,c)
temp_plot = ggplot(data=e,aes(x=value,fill=as.factor(variable))) + geom_density(alpha=0.5) + facet_grid(~id) + xlim(0,150) + labs(fill="Histone marks",title=paste(filename,"_distribution",sep="")) + theme(legend.position="top",plot.title = element_text(hjust=0.5))
ggsave(paste(output,paste(filename,"_histone_distribution.png",sep=""),sep="/"),plot=temp_plot,device="png")

a = melt(data[,c("raw_meth_perc","id")],id.vars="id")
b = melt(gf_data[,c("raw_meth_perc","id")],id.vars="id")
c = melt(pruned_data[,c("raw_meth_perc","id")],id.vars="id")
e = rbind(a,b,c)
temp_plot = ggplot(data=e,aes(x=value,fill=as.factor(variable))) + geom_density(alpha=0.5) + facet_grid(~id) + xlim(0,1) + labs(fill="DNA methylation",title=paste(filename,"_DNA_methylation_distribution",sep="")) + theme(legend.position="none",plot.title = element_text(hjust=0.5))
ggsave(paste(output,paste(filename,"_DNA_methylation_distribution.png",sep=""),sep="/"),plot=temp_plot,device="png")

a = melt(data[,c("raw.meth","raw.cov","id")],id.vars="id")
b = melt(gf_data[,c("raw.meth","raw.cov","id")],id.vars="id")
c = melt(pruned_data[,c("raw.meth","raw.cov","id")],id.vars="id")
e = rbind(a,b,c)
temp_plot = ggplot(data=e,aes(x=value,fill=as.factor(variable))) + geom_density(alpha=0.5) + facet_grid(~id) + xlim(0,100) + labs(fill="DNA (reads)",title=paste(filename,"_DNA_reads_distribution",sep="")) + theme(legend.position="top",plot.title = element_text(hjust=0.5))
ggsave(paste(output,paste(filename,"_DNA_reads_distribution.png",sep=""),sep="/"),plot=temp_plot,device="png")

# Check to which distribution our data fits to the nearest. 
# Clearing the environment
rm(list=ls())
quit()
