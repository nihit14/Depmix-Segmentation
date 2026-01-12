#!/usr/bin/env Rscript
args = commandArgs(trailingOnly=TRUE)
suppressPackageStartupMessages(library(bsseq))


# Reading arguments
data=read.table(args[1],header=F)
smoothing=as.integer(args[2])
target<-paste(args[3])
core=as.integer(args[4])

# Smoothing
chromosome <- as.vector(as.matrix(data[1]))
position <-as.vector(as.matrix(data[2]))
coverage <-as.matrix(data[3])
methylation <-as.matrix(data[4])
BS_methyl_smooth <- BSseq(M=methylation, Cov=coverage, pos= position, chr=chromosome)
BS_methyl_after_smooth <- BSmooth(BS_methyl_smooth, ns=70,h=smoothing,BPPARAM = MulticoreParam(workers = 1, progressbar = TRUE))

# Storing the  smooth values.
temp=getMeth(BS_methyl_after_smooth,type="smooth")
temp1=getCoverage(BS_methyl_after_smooth,type="Cov")
temp2=round(temp*temp1,0)
data_bed_file = data.frame(chromosome,position,position +1,coverage,methylation,temp1,temp2)
write.table(data_bed_file,file=paste(target,tools::file_path_sans_ext(basename(args[1])),"_raw.smooth.bed",sep=""),quote=FALSE,sep="\t",col.names=F,row.names=F)
#write.table(data_bed_file,file=paste(target,tools::file_path_sans_ext(basename(args[1])),"_smooth_maskedCpG.bed",sep=""),quote=FALSE,sep="\t",col.names=F,row.names=F)
rm(list=ls())
