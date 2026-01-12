#!/usr/bin/env Rscript
args = commandArgs(trailingOnly=TRUE)
# Uploading important libraries 
library(ggplot2)
library(reshape2)
library(RColorBrewer)


a = read.table(gzfile(args[1]),header=F) # chromatin model bedfile.gz
b = read.table(gzfile(args[2]),header=F) # mixture model bedfile.gz 
c = read.table(gzfile(args[3]),skip=1,header=F) # methylseekR model bedfile.gz
target<-paste(args[4],'/',sep='')
file_name=args[5]
nstates = as.integer(args[6])
cols_rgb = list()
getPalette = colorRampPalette(brewer.pal(9, "Paired")) 
cols = getPalette(nstates)
############################################################### Average length ##############################################################
a_plot = ggplot(a, aes(x=V4,y=(V3-V2),group=V4)) + geom_boxplot(width=.5,fill=c(cols)) +  coord_flip() + labs(x= "States", y = "Average segment length (bp)") + theme(axis.text=element_text(size=18), axis.title=element_text(size=16)) +  scale_y_log10(breaks = scales::trans_breaks("log10", function(x) 10^x),labels = scales::trans_format("log10", scales::math_format(10^.x))) + ggtitle(paste(file_name,"_chr_avg_length",sep=""))

ggsave(filename=paste(target,'42_',file_name,'chr_avg_length.png',sep=""),plot=a_plot,device="png")

b_plot = ggplot(b, aes(x=V4,y=(V3-V2),group=V4)) + geom_boxplot(width=.5,fill=c(cols)) +  coord_flip() + labs(x= "States", y = "Average segment length (bp)") + theme(axis.text=element_text(size=18), axis.title=element_text(size=16)) +  scale_y_log10(breaks = scales::trans_breaks("log10", function(x) 10^x),labels = scales::trans_format("log10", scales::math_format(10^.x))) + ggtitle(paste(file_name,"_50KbS_avg_length",sep=""))

ggsave(filename=paste(target,'41_',file_name,'_50KbS_avg_length.png',sep=""),plot=b_plot,device="png")

levels(c$V4) <- gsub("HMD", "FMR", levels(c$V4))
c_plot = ggplot(c, aes(x=V4,y=(V3-V2),group=V4)) + geom_boxplot(width=.5,fill=c("FMR"="#ca0020","PMD"="#F4A582","LMR"="#92c5de","UMR"="#0571b0")) +  coord_flip() + labs(x= "States", y = "Average segment length (bp)") + theme(axis.text=element_text(size=18), axis.title=element_text(size=16)) +  scale_y_log10(breaks = scales::trans_breaks("log10", function(x) 10^x),labels = scales::trans_format("log10", scales::math_format(10^.x))) + ggtitle(paste(file_name,"_methyl_avg_length",sep="")) + xlim("FMR","PMD","LMR","UMR")

ggsave(filename=paste(target,'43_',file_name,'_methyl_avg_length.png',sep=""),plot=c_plot,device="png")

# Coverage fraction and average methylation for methylseekR bedfile
coverage = data.frame(matrix(nrow=4,ncol=2))
colnames(coverage) = c("states","state_coverage")
methylseekR_states = c("PMD","FMR","LMR","UMR")
for(x in 1:4){
coverage$states[x] = methylseekR_states[x]
coverage$state_coverage[x]=round((sum(c$V3[c$V4==(methylseekR_states[x])]-c$V2[c$V4==(methylseekR_states[x])]))/(sum(c$V3-c$V2)),3)
}

coverage_m_plot = ggplot(coverage, aes(x=states,y=state_coverage)) + geom_bar(stat="identity",width=.5,fill=c("FMR"="#ca0020","PMD"="#F4A582","LMR"="#92c5de","UMR"="#0571b0")) + coord_flip() + ggtitle(paste(file_name,"_methSeekR_coverage",sep="")) + labs(x= "state", y = "coverage fraction") + theme(axis.text=element_text(size=18), axis.title=element_text(size=16)) + xlim("FMR","PMD","LMR","UMR")

ggsave(filename=paste(target,'23_',file_name,'_methSeekR_coverage.png',sep=""),plot=coverage_m_plot,device="png")

#Avg. Methylation plot - MethylSeekR model
meth_methyl_plot = ggplot(c, aes(x=as.factor(V4), y=V5, fill=as.factor(V4))) + geom_boxplot(fill=c("FMR"="#ca0020","PMD"="#F4A582","LMR"="#92c5de","UMR"="#0571b0")) + coord_flip() + ggtitle(paste(file_name,"_50Kbs_methylation",sep="")) + labs(x= "States", y = "Average methylation") + theme(axis.text=element_text(size=18), axis.title=element_text(size=16)) + xlim("FMR","PMD","LMR","UMR")
ggsave(filename=paste(target,'13_',file_name,'_methSeekR_avg_methyl.png',sep=""),plot=meth_methyl_plot,device="png")
quit()
