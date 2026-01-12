#!/vol/NGSEpiSB/projects/conda/miniconda3/envs/epicseg/lib/R/bin/Rscript
cat('loading epicseg\n')
library(epicseg, lib.loc="/vol/NGSEpiSB/projects/conda/miniconda3/envs/epicseg/lib/R/library")
library(showtext)
showtext_auto()
epicseg:::CLI(args=commandArgs(trailingOnly=TRUE), epicseg:::getProg())
