#!/usr/bin/env Rscript
args = commandArgs(trailingOnly=TRUE)
# Uploading important libraries 
library(ggplot2)
library(ggalluvial)
library(reshape2)
library(RColorBrewer)

a = read.table(args[1],header=T) # States_cpg file
b = read.table(args[2],header=T) # mixturemodel_matrix
target<-paste(args[3],'/',sep='')
file_name=args[4]
nstates = as.integer(args[5])
mix_methyl = read.table(args[6],header=F) 
histone_marks_number = as.integer(args[7])
# temp saving states intersection to d 

levels(mix_methyl$V3) <- gsub("HMD", "FMR", levels(mix_methyl$V3))
c = cbind(a,b[,c(seq(4,4+histone_marks_number),dim(b)[2]-1)]) # select and merge the columns of interest(histone marks + DNA methylation information) 

na_rows = dim(b)[1] - dim(c)[1]


##Colors for different states
cols_rgb = list()
getPalette = colorRampPalette(brewer.pal(9, "Paired")) 
cols = getPalette(nstates)
# . <- "#000000" : pmd_col <-"#F4A582" : fmr_col <-"#ca0020" : lmr_col <-"#92c5de" : umr_col <-"#0571b0"
methyl_cols = c("#F4A582","#ca0020","#92c5de","#0571b0")
methyl_cols_PMD_FMR = c("#F4A582","#ca0020")
############################################################################# HEATMAP-Mixture model ###################################################################
# Heatmap mixture model
## CpG and coverage excluded from both heatmap
temp = c[,c(4,7:(7+histone_marks_number-1))]
temp$DNA_methyl = c$raw_meth_perc 
heatmap = aggregate(.~mix_state,data=temp,mean,na.rm=TRUE)
colnames(heatmap)=c("states",c(colnames(heatmap)[2:dim(heatmap)[2]]))

#Normalization of the heatmap matrix
for(x in 2:dim(heatmap)[2]){
heatmap[,x]=(heatmap[,x] - min(heatmap[,x]))/(max(heatmap[,x]-min(heatmap[,x])))
}
heatmap_melt = melt(data=heatmap,id.vars="states")
mix_heatmap = ggplot(heatmap_melt, aes(x=variable, y=as.factor(states), fill=value)) + geom_tile() + scale_fill_gradient(low = "white", high = "#56B1F7") + geom_text(aes(label=round(value,2))) + ggtitle(paste(file_name,"_50Kbs_heatmap",sep="")) + theme(axis.text=element_text(size=16), axis.title=element_text(size=14,face="bold")) + ylab("States") + xlab("Marks")
ggsave(filename=paste(target,'01_',file_name,'_50KbS_heatmap_additional.png',sep=""),plot=mix_heatmap,device="png")

############################################################################# Average methylation -mix ###################################################################
#Avg. Methylation plot - Mixture model
mix_methyl_plot = ggplot(c, aes(x=as.factor(mix_state), y=raw_meth_perc, fill=as.factor(mix_state))) + geom_boxplot(fill=c(cols)) + coord_flip() + ggtitle(paste(file_name,"_50Kbs_methylation",sep="")) + theme(axis.text=element_text(size=18), axis.title=element_text(size=16)) + labs(x= "state", y = "average methylation")
ggsave(filename=paste(target,'11_',file_name,'_50KbS_avg_methyl.png',sep=""),plot=mix_methyl_plot,device="png")

############################################################################# Coverage fraction -mix and chr ###################################################################

# Coverage matrix
coverage = data.frame(matrix(nrow=nstates,ncol=3))
colnames(coverage) = c("states","mix_state_coverage","chr_state_coverage")
for(x in 1:nstates){
coverage$states[x] = x
coverage$mix_state_coverage[x]=round((sum(c$end[c$mix_state==x]-c$start[c$mix_state==x]))/(sum(c$end-c$start)),3)
coverage$chr_state_coverage[x]=round((sum(c$end[c$chr_state==x]-c$start[c$chr_state==x]))/(sum(c$end-c$start)),3)
}

# mixture model coverage plot
coverage_mix_plot = ggplot(coverage, aes(x=states,y=mix_state_coverage)) + geom_bar(stat="identity",width=.5,fill=c(cols)) + coord_flip() + ggtitle(paste(file_name,"_50Kbs_coverage",sep="")) + labs(x= "state", y = "coverage fraction") + theme(axis.text=element_text(size=18), axis.title=element_text(size=16))

ggsave(filename=paste(target,'21_',file_name,'_50KbS_coverage.png',sep=""),plot=coverage_mix_plot,device="png")

# chromatin model coverage plot
coverage_chr_plot = ggplot(coverage, aes(x=states,y=chr_state_coverage)) + geom_bar(stat="identity",width=.5,fill=c(cols)) + coord_flip() + ggtitle(paste(file_name,"_chr_coverage",sep="")) + labs(x= "state", y = "coverage fraction") + theme(axis.text=element_text(size=18), axis.title=element_text(size=16))

ggsave(filename=paste(target,'22_',file_name,'_chr_coverage.png',sep=""),plot=coverage_chr_plot,device="png")

############################################################################# HEATMAP - Chromatin model ###################################################################
# Heatmap chromatin model
temp = c[,c(6,7:(7+histone_marks_number-1))]
heatmap = aggregate(.~chr_state,data=temp,mean,na.rm=TRUE)
colnames(heatmap)=c("states",c(colnames(heatmap)[2:dim(heatmap)[2]]))
#Normalization of the heatmap matrix
for(x in 2:dim(heatmap)[2]){
heatmap[,x]=(heatmap[,x] - min(heatmap[,x]))/(max(heatmap[,x]-min(heatmap[,x])))
}
heatmap_melt = melt(data=heatmap,id.vars="states")
chr_heatmap= ggplot(heatmap_melt, aes(x=variable, y=as.factor(states), fill=value)) + geom_tile() + scale_fill_gradient(low = "white", high = "#56B1F7") + geom_text(aes(label=round(value,2))) + ggtitle(paste(file_name,"_chr_heatmap",sep="")) + theme(axis.text=element_text(size=16), axis.title=element_text(size=14,face="bold")) + ylab("States") + xlab("Marks")
ggsave(filename=paste(target,'02_',file_name,'_chr_heatmap_additional.png',sep=""),plot=chr_heatmap,device="png")

############################################################################# Average methylation -chr ###################################################################
chr_methyl_plot = ggplot(c, aes(x=as.factor(chr_state), y=raw_meth_perc, fill=as.factor(chr_state))) + geom_boxplot(fill=c(cols)) + coord_flip() + ggtitle(paste(file_name,"_chr_methylation",sep="")) + theme(axis.text=element_text(size=18), axis.title=element_text(size=16)) + labs(x= "state", y = "average methylation")
ggsave(filename=paste(target,'12_',file_name,'_chr_avg_methyl.png',sep=""),plot=chr_methyl_plot,device="png")

############################################################################# Sankeyplot -mix and chr ################################################################### 
# temp saving states intersection to d 
d = mix_methyl
#creating matrix for sankey plot  
temp = as.data.frame(table(d$V1,d$V2))
temp_plot= ggplot(temp,aes(y=Freq,axis1=Var1,axis2=Var2)) + geom_alluvium(aes(fill=Var1), width= 1/20) + geom_stratum(width=1/25,fill=c(rep(rev(cols),2))) + scale_x_discrete(limits = c("Depmix", "EpiCSeg")) + scale_fill_manual(values  = c(cols)) + theme(axis.text=element_text(size=16), axis.title=element_text(size=14,face="bold")) + ggtitle(paste(file_name,"mix_chr",sep="_")) + labs(fill="Source(mix_states)")

ggsave(filename=paste(target,'31_',file_name,'_50KbS_mix_chr_sankey.pdf',sep=""),plot=temp_plot,device="pdf")
ggsave(filename=paste(target,'31_',file_name,'_50KbS_mix_chr_sankey.png',sep=""),plot=temp_plot,device="png")

rm(temp_plot)
############################################################################# Sankeyplot -mix and methyl ###################################################################
# creating temporary data frame for sankey plot, always take care that the following plots should be altered to use 
#geom_stratum(width=1/25,fill=c(rev(cols),methyl_cols))  
# or 
#geom_stratum(width=1/25,fill=c(rev(cols),methyl_cols_PMD_FMR)) 
#depending on if UMR and LMR filtered 
temp = as.data.frame(table(d$V1,d$V3))
temp_plot= ggplot(temp,aes(y=Freq,axis1=Var1,axis2=Var2)) + geom_alluvium(aes(fill=Var1), width= 1/20) + geom_stratum(width=1/25,fill=c(rev(cols),methyl_cols)) + scale_x_discrete(limits = c("Depmix", "MethylSeekR")) + scale_fill_manual(values  = c(cols)) + theme(axis.text=element_text(size=16), axis.title=element_text(size=14,face="bold")) + ggtitle(paste(file_name,"mix_methyl",sep="_")) + labs(fill="Source(mix_states)")
ggsave(filename=paste(target,'32_',file_name,'_50KbS_mix_methyl_sankey.pdf',sep=""),plot=temp_plot,device="pdf")
ggsave(filename=paste(target,'32_',file_name,'_50KbS_mix_methyl_sankey.png',sep=""),plot=temp_plot,device="png")

############################################################################# Sankeyplot -chr and methyl ###################################################################
# creating temporary data frame for sankey plot
temp = as.data.frame(table(d$V2,d$V3))
temp_plot= ggplot(temp,aes(y=Freq,axis1=Var1,axis2=Var2)) + geom_alluvium(aes(fill=Var1), width= 1/20) + geom_stratum(width=1/25,fill=c(rev(cols),methyl_cols)) + scale_x_discrete(limits = c("EpiCSeg", "MethylSeekR")) + scale_fill_manual(values  = c(cols)) + theme(axis.text=element_text(size=16), axis.title=element_text(size=14,face="bold")) + ggtitle(paste(file_name,"chr_methyl",sep="_")) + labs(fill="Source(mix_states)")
ggsave(filename=paste(target,'33_',file_name,'_chr_methyl_sankey.pdf',sep=""),plot=temp_plot,device="pdf")
ggsave(filename=paste(target,'33_',file_name,'_chr_methyl_sankey.png',sep=""),plot=temp_plot,device="png")

rm(temp_plot)
quit()