#!/bin/bash
#### How to use this script
####library installion required ######
#BSmooth (Bsseq)
#Bedtools
#Samtools
#awk

script_name="preprocess_mixmodel.sh"

# Help
printHelp() {
   echo -e "$(tput bold)Description:$(tput sgr0)"
   echo -e " This script preprocess the data that will be used to generate segmentation mixture model. Input is the reference bedfile with count matrix and methylation tab file. Output is the preprocessed matrix that can be used directly for the mixture model. "
   echo -e ""
   echo -e "$(tput bold)Usage:$(tput sgr0)"
   echo -e " bash $script_name  $(tput bold)$(tput setaf 1) -r reference bed-counts file  -m methylation(.tab) file -b binsize -s smoothing window $(tput sgr0) [-w core numbers] [-f output file Name] [-d output folder] "
   echo -e ""
   echo -e " $(tput bold)Mandatory:$(tput sgr0)"
   echo -e "  -r complete path to the Reference bedfile with histone count matrix."
   echo -e "  -b binsize in base pairs"
   echo -e "  -m complete path to the methylation .tab file"
   echo -e "  -s smoothing window paramter in basepairs"
   echo -e "  -o output directory "
   echo -e "  -d working directory"
   echo -e "  -w number of cores (workers to be used for smoothing)"
   echo -e "  -c count matrix generated using epicseg "
   echo -e "  -n working directory"
   echo -e "  -g genome sepeicific gap file"
   echo -e "  -a CpG Islands coordinate bed file "
}

# Taking all the parameters....
while getopts ":hr:m:s:o:b:f:w:d:c:g:a:" OPTION
do
	case $OPTION in
		h) 
			printHelp; exit 0 ;;		
		r)
			ref_bed_count=$OPTARG ;;
		m)
			methyl_tab=$OPTARG ;;
		s)
			smoothing_window=$OPTARG ;;
		o)
			output_folder=$OPTARG ;;
		b) 
			binsize=$OPTARG ;;
		f)
			filename=$OPTARG ;;
		w)
			core=$OPTARG ;;
		d)
			work_directory=$OPTARG ;;
		c)
			count_file=$OPTARG ;;
		g) 
			genome_version_gap_file=$OPTARG ;;
		a) 
			cpg_island_coord=$OPTARG ;;

	esac
done
echo $@
# Setting the directory 
scripts_dir=$(dirname $0)
home=$scripts_dir
#base_env="/vol/NGSEpiSB/projects/conda/miniconda3/bin/activate"
#mixtureModel_env="/vol/NGSEpiSB/projects/conda/miniconda3/envs/mixtureModel/"
#methylseekR_env="/vol/NGSEpiSB/projects/conda/miniconda3/envs/methylseekR/"
#epicseg_env="/vol/NGSEpiSB/projects/conda/miniconda3/envs/epicseg/"
#BSsmooth_env="/vol/NGSEpiSB/projects/conda/miniconda3/envs/Bssmooth/"
base_env="/usr/local/miniconda/bin/activate"
mixtureModel_env="/usr/local/miniconda/envs/mixtureModel/"
methylseekR_env="/usr/local/miniconda/envs/methylseekR/"
epicseg_env="/usr/local/miniconda/envs/epicseg/"
BSsmooth_env="/usr/local/miniconda/envs/Bssmooth/"
# Deactivating if any other conda environment is active
#conda deactivate 
# Converting the tab file to bed file so that CpG Islands can be masked (using bedtools subtract)
echo $smoothing_window
ref_filename=$(basename $methyl_tab ".tab")
echo $output_folder
awk -vOFS="\t" '{print $1,$2,$2+1,$3,$4,$3,$4}' $methyl_tab  > $output_folder/$ref_filename"_raw.smooth.bed"

# Smoothing step skipped tp check the functionalaity of the script. 
source $base_env $BSsmooth_env


Rscript --vanilla $home/smoothing.r $methyl_tab $smoothing_window $output_folder $core
#bash -i $home/CpGIslandsmooth.sh -m $methyl_tab -s 50000 -n 30 -b 5000 -w 4 -o $output_folder -c $cpg_island_coord
conda deactivate
source $base_env $mixtureModel_env
# Retreiving number of histone marks and names for matrix
histone_mark_number=$(awk 'NR==1{print}' $count_file|wc -w)
histone_mark_names=$(awk -v OFS="\t" 'NR==1{print}' $count_file)

# Preparing commands for bedtools merge later
bedtools_cmd_argument_1="4"  # Column number where the histone marks starts
bedtools_cmd_argument_op_1="first"
for ((i=1;i<$histone_mark_number;++i)) 
do
  	bedtools_cmd_argument_1+=",$((i+4))" 
  	bedtools_cmd_argument_op_1+=",first" 
done

DNA_col_start="$((3+histone_mark_number+3+1))"  # 3 columns (chr,start,end), followed by histone marks followed by 3 columns(chr,start,end) from DNA file and than the first column for DNA raw coverage
bedtools_cmd_argument_2="$DNA_col_start"
bedtools_cmd_argument_op_2+="mean" 
for ((i=1;i<4;++i))    # since number of last columns are 4 for DNA methylation 
do
  	bedtools_cmd_argument_2+=",$((i+DNA_col_start))" 
  	bedtools_cmd_argument_op_2+=",mean" 
done

bedtools_cmd_argument="$bedtools_cmd_argument_1,$bedtools_cmd_argument_2"
bedtools_cmd_argument_op="$bedtools_cmd_argument_op_1,$bedtools_cmd_argument_op_2"


#Bedtools intersection of bedfile(containing raw and smooth counts) with the reference bedfile-count file to have a mixture model matrix before preprocessing. 
#Second line with awk consider first three columns to be chr_start_end = 3 columns and last 4 columns contains DNA methylation information therefore start_column+a+start_column+{1-4}.
bedtools intersect -a <(awk -vOFS="\t" 'NR>1{print $0}' $ref_bed_count) -b $output_folder/$ref_filename"_raw.smooth.bed" -wao \
			|awk -v a="$histone_mark_number" -v start_columns=3 -v OFS="\t" '{if ($(start_columns+a+1)==".") {$(start_columns+a+start_columns+1)=0;$(start_columns+a+start_columns+2)=0;$(start_columns+a+start_columns+3)=0;$(start_columns+a+start_columns+4)=0};print}'  \
			|bedtools merge -i - -c $bedtools_cmd_argument -o $bedtools_cmd_argument_op -d -1 \
			|awk -v a="$histone_mark_names" -vOFS='\t' 'BEGIN{print "chr\tstart\tend\t"a"\traw.cov\traw.meth\tsmooth.cov\tsmooth.meth"}{$1=$1;print}' \
			|awk -vOFS="\t" '{print}' > $output_folder/$filename".txt"

# Filtering using gap file  Where do I get the gap file from 
bedtools subtract -a  $output_folder/$filename".txt" -b $genome_version_gap_file >  $output_folder/$filename"_gap_filtered.bed"


# Rscript that filters based on histone counts and DNA methylation cutoff, should also provide the histone number and names to the following R script.   
Rscript --vanilla $home/preprocess_mixmodel.r $output_folder/$filename".txt"  $output_folder/$filename"_gap_filtered.bed" $histone_mark_number $filename
