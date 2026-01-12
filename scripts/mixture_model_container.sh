#!/bin/bash
#### How to use this script
####library installion required ######
# Bash/conda setups
	# EpiCSeg
	# Bedtools
	# Samtools
	# ChromHMM
	# MethylseekR
	# awk
	# zcat & bgzip
# R libraries
	# Depmix
	# Gamlss and gamlss.dist
	# Reshape2 
	# BSmooth 
	# ggplot2
	# Rcolorbrewer
	# dplyr

##########################################################
#This is the adapted container version of the script!!!!!!
##########################################################

script_name="mixture_model_container.sh"
timestamp() {
	  date +"%T"
}
bold=$(tput bold)
red=$(tput setaf 1)
purple=$(tput setaf 125)
green=$(tput setaf 2)
yellow=$(tput setaf 3)
blue=$(tput setaf 4)
magenta=$(tput setaf 5)
cyan=$(tput setaf 6)
normal=$(tput sgr0)
scripts_dir=$(dirname $0)
paired_end=TRUE
echo $scripts_dir
# Help
printHelp() {
   echo -e "${bold}Description:${normal}"
   echo -e "This script performs mixture model segmentation using chromatin modification and DNA methylation. The inputs of this script are epigenetic marks , number of states for segmentation and bin-size for making equal sized bins of the genome. It outputs mixture model segmentation with charachterstics plots. "
   echo -e "* For histone marks please provide .bam file for each mark."
   echo -e "* For DNA methylation marks please provide two files: "
   echo -e " 		a) .tab file containg methylation calling information (Total coverage and methylated reads)"
   echo -e "		b) .segment(.gz) file, ouput of methylated segment using MethylSeekR tool." 
   echo -e ""
   echo -e "${bold}Usage:${normal}"
   echo -e " bash $script_name  ${bold}$(tput setaf 1)-i Input sheet containing epigenetic marks  -b binsize  -n number of states -o output directory -f output file stem name -s smoothing window -a path to base container directory -r directory which should be mounted to container ${normal} [-d input directory] [-m mode] [-t temp directory] [-p paired end TRUE/FALSE] [-c number of cores]"
   echo -e ""
   echo -e "${bold}${red}Please give always absolute paths!${normal}"
   echo -e "${bold}Mandatory:$(tput sgr0)"
   echo -e "  -i Input sheet- Epigenetic marks label (first column) and corresponding epigentic mark files (second column )as tab seperated sheet." 
   echo -e "	* See sample input sheet "
   echo -e "	* Either provide complete path to the files or "
   echo -e "	* use -d argument to provide the complete path to the folder containing all marks and provide only file name in the input sheet. "
   echo -e "  -b binsize in base pairs"
   echo -e "  -n number of states for segmentation"
   echo -e "  -f output file stem name or sample name which will be used as prefix for the files generated during mixute model segmentation."
   echo -e "  -o complete path to the output directory where the output files would be generated. "
   echo -e "  -s smoothing window size in basepairs for DNA methylation."
   echo -e "  -g choosing apppropriate genome. Valid inputs: "
   echo -e "		mm10 - mouse genome version 10"
   echo -e "		hg19 - Human genome version 19 (Ensembl-37)"
   echo -e "		hg38 - Human genome version 38 (Ensembl-38)"
   echo -e "  -a directory which contains all needed containers to run this script (METHYLSEEKR, CHROMHMM, EPICSEG, BSSMOOTH)"
   echo -e "  -r directory which is given to the containers with -B flag, i.e. the base directory where data etc. is stored, to grant the container access to the files"

   echo -e "${bold}Optional:${normal}"
   echo -e "  -d complete path to the directory containing input files"
   echo -e "  -m choose the mode to run the pipeline. Valid inputs:"
   echo -e "  		broad"
   echo -e "  		narrow"
   echo -e "  -t temporary directory for the pipeline"
   echo -e "  -p boolean TRUE if paired end else FALSE for single end"
   echo -e "  -c number of cores"
}

# Taking all the parameters....
while getopts ":hi:s:n:d:f:b:o:g:m:t:p:c:a:r:" OPTION
do
	case $OPTION in
		h) 
			printHelp; exit 0 ;;

		i)
			input_mark_files="${input_mark_files} $OPTARG" ;;
		
		n)
			states=$OPTARG ;;
		
		d)
			user_folder=$OPTARG ;;

		f)
			name=$OPTARG ;;
		
		b)
			binsize=$OPTARG ;;

		o)
			output_folder=$OPTARG ;;

		s) 
			smoothing_window=$OPTARG ;;

		g)
			genome_version_gap=$OPTARG ;;
		
		m)
			mode=$OPTARG ;;

		t)
			temporary_dir=$OPTARG ;; 

		p)
			paired_end=$OPTARG ;;

		c)
			nrCores=$OPTARG ;;

		a)
			container_dir=$OPTARG ;;

		r)
			container_mount_dir=$OPTARG ;;

	esac
done

#echo "${bold}${red} GIVEN PARAMETERS: ${normal}"
#echo $@
#echo ""
#temporary_dir="/vol/NGSEpiSB/tmp/"
#export TMPDIR=$temporary_dir

# Setting up directories
if [ ! -z "$temporary_dir" ]
 	then 
 		user_provided_output_folder=${output_folder}
		export TMPDIR=${temporary_dir}
		# If scratch folder is other then temporary directory then should be changed here
		tmpdir="$(mktemp -d ${temporary_dir}MixmodelSeg.XXXXXXXXXXXXXXXX)"
		output_folder=${tmpdir}/
	else
		user_provided_output_folder=${output_folder}
		#temporary_dir=/vol/NGSEpiSB/tmp/
		#export TMPDIR=${temporary_dir}
fi

echo "${bold}${cyan}The mixture model segmentation pipeline starts at $(date) ${normal}"

if [ $# -lt 16 ]
  then
    echo "Please provide all mandatory arguments!. Use bash mixture_model_container.sh -h or --help for help."
    exit 1 
fi

echo -e ""
echo -e "${bold}${magenta}The following command was used:${normal} ${bold}bash mixture_model_container.sh" $@ ${normal} 
echo -e ""

#Environments arent necessary anymore, because of the containers!

# Declaring array for storing the epigenetic input mark files and names
declare -a input_files
declare -a input_mark_names 

input_files=($(cut -f 2 $input_mark_files))
input_mark_names=($(cut -f 1 $input_mark_files))

# Calculating the number of files provided......
input_files_number=${#input_files[@]}

# Default naming for the file-name based on the file system at t-7600/DEEP cluster 
# For actual script user will be asked to provide sample name (which will be the root name ) , input and output directory. 
# At the moment switch case implemented for naming as the script will be run sometimes on t-7600 using this data. Later for final t-7600 case would be removed. 

## Naming syntax ##       
#script_type="t-7600"
#script_type="user_provided"
script_type=container
case $script_type in 
	t-7600)
		echo -e "Script output naming will taking into account the naming structure of t-7600 cluster."
		home="/projects/student/nihit/data" 
		output_folder=$home/DEEP_output/$sample_name/$output_file_name  
		sample_name=$(basename ${input_files[1]} | cut -d '_' -f 1-4) ;;
	user_provided)
		echo -e "Script output naming will be based on the user provided root/stem name."
		sample_name=$name 
		home=$scripts_dir
		output_folder=$output_folder ;;
	container)
	echo -e "Script output naming is based on the given name."
		sample_name=$name
		#home=/mixturemodel/ #########################################?
		home=$scripts_dir
		output_folder=$output_folder;;
esac

# binSize in name
if [[ $binsize -lt 999 ]]
	then
		 sample_bin_size=$((binsize))bW
	else
		 sample_bin_size=$((binsize/1000))kbW
fi
if [[ $smoothing_window -lt 999 ]]
	then
		 sample_smoothing_window=$((smoothing_window))bS
	else
		 sample_smoothing_window=$((smoothing_window/1000))KbS
fi

# Number of states in name
sample_states=$((states))"N"

output_file_name=${sample_name}_${sample_bin_size}_${sample_states}
mixture_file_name=${sample_name}_${sample_bin_size}_${sample_states}_${sample_smoothing_window}
chromatin_file_name=${sample_name}_${sample_bin_size}_${sample_states}
methyl_file_name=${sample_name}

# Setting up directories 
home=$scripts_dir
output_folder=$output_folder 

# Output folder check if the user did not create the output folder than it would be created 
if [ ! -d $output_folder ]
	then
		mkdir -p ${output_folder}
	else
		echo -e "Failed to create an output directory! Directory may already exist, in this case files will be overwritten." 
fi
echo -e "Working directory containing scripts: "${home}
echo -e "Output directory: "${output_folder}
echo -e "" 

mkdir -p $output_folder/{Depmix,plots,EpiCSeg,ChromHMM,Files}

# creating chromHMM directory and input files
mkdir -p ${output_folder}/chromhmm/{chromhmm_bin,chromhmm_output,chromhmm_output_ov}

<< 'EPICSEG_CMD'
EPICSEG_CMD
cellmarkfiletable=${output_folder}chromhmm/${chromatin_file_name}_chromhmm_input.txt

if [ -f ${cellmarkfiletable} ]
	then
   	rm ${cellmarkfiletable}
   else
   	touch $cellmarkfiletable
fi

#NEW_UUID=$(cat /dev/urandom | tr -dc 'a-zA-Z0-9' | fold -w 16 | head -n 1)
 
#TMPWD=$scripts_dir/MixModSeg_Pipeline_$NEW_UUID
#mkdir $TMPWD
#echo $TMPWD

# Preparing command for EpiCSeg run using only histone marks. 
declare -a epicseg_cmd_argument
# I
j=0
while [ "$j" -le "$((input_files_number-1))" ]; do
if [ -z "$user_folder" ]
then
	case $(basename ${input_files[$j]}) in  
		*.bam)
			chromhmm_file_name=$(basename ${input_files[$j]})
			echo -e "${chromatin_file_name}\t${input_mark_names[$j]}\t${chromhmm_file_name}" >> ${cellmarkfiletable}
			bam_input_dir=$(dirname ${input_files[1]})/
			epicseg_cmd_argument[$j]="--mark ${input_mark_names[$j]}:${input_files[$j]}" ;;
	 	*.bed.gz)
			methyl_bed_file=${input_files[$j]} ;;
	esac
else 
	case ${input_files[$j]} in  
		*.bam) 
			chromhmm_file_name=$(basename ${input_files[$j]})
			echo -e "${chromatin_file_name}\t${input_mark_names[$j]}\t${chromhmm_file_name}" >> ${cellmarkfiletable}
			bam_input_dir=${user_folder}/
			epicseg_cmd_argument[$j]="--mark ${input_mark_names[$j]}:$user_folder/${input_files[$j]}" ;;
	 	*.bed.gz)
			methyl_bed_file=${user_folder}/${input_files[$j]} ;;
	esac
fi
j=$(($j + 1))
done	

# GAP and coordinate files
case $script_type in
	container)
		case $genome_version_gap in 
			mm10)
				chromhmm_chr_length_file="/usr/local/src/CHROMSIZES/mm10.txt"
				gap_file="/usr/local/src/gaps/mouse_mm10_gaps_sorted.bed"
				cpg_island_coord="/usr/local/src/coordinates/mm10/CpGIsland.mm10.bed.gz" ;;
			hg19)
				chromhmm_chr_length_file="/usr/local/src/CHROMSIZES/hg19.txt"
				gap_file="/usr/local/src/gaps/human_hg19_gaps_sorted.bed"
				cpg_island_coord="/usr/local/src/coordinates/hg19/CpGIsland.hg19.bed.gz" ;;
			hg38)
				chromhmm_chr_length_file="/usr/local/src/CHROMSIZES/hg38.txt"
				gap_file="/usr/local/src/gaps/human_hg38_gaps_sorted.bed"
				cpg_island_coord="/usr/local/src/coordinates/hg38/CpGIsland.hg38.bed.gz" ;;
		esac ;;
	*)
		case $genome_version_gap in 
			mm10)
				chromhmm_chr_length_file=${home}/ChromHMM/CHROMSIZES/mm10.txt
				gap_file=${home}/gaps/mouse_mm10_gaps_sorted.bed
				cpg_island_coord=${home}/coordinates/mm10/CpGIsland.mm10.bed.gz ;;
			hg19)
				chromhmm_chr_length_file=${home}/ChromHMM/CHROMSIZES/hg19.txt
				gap_file=${home}/gaps/human_hg19_gaps_sorted.bed 
				cpg_island_coord=${home}/coordinates/hg19/CpGIsland.hg19.bed.gz ;;
			hg38)
				chromhmm_chr_length_file=${home}/ChromHMM/CHROMSIZES/hg38.txt
				gap_file=${home}/gaps/human_hg38_gaps_sorted.bed 
				cpg_island_coord=${home}/coordinates/hg38/CpGIsland.hg38.bed.gz ;;
		esac ;;
esac

echo -e "${bold}${green}..................[1%]${normal}"

##############################################################MethylseeekR Started #################################################################################################################################

#methylseekr container
echo -e "${bold}${red}MethylseekR container starts at $(timestamp)${normal}"
#singularity exec -B /vol/NGSEpiSB/projects/ /vol/NGSEpiSB/projects/students/L_Laufer/container/Mixture_Model/MethylseekR/methylseekR/ run_wgbs_pipeline -i $methyl_bed_file -g $genome_version_gap -n $output_file_name -o $output_folder -t $TMPWD
singularity exec -B ${container_mount_dir} ${container_dir}methylseekR/ run_wgbs_pipeline -i ${methyl_bed_file} -g ${genome_version_gap} -n ${chromatin_file_name} -o ${output_folder} -t ${tmpdir}
#singularity exec -B ${container_mount_dir} ${container_dir}methylseekR/ run_wgbs_pipeline -h

singularity exec -B ${container_mount_dir} ${container_dir}methylseekR/ run_bigwig -o ${output_folder} -c ${chromhmm_chr_length_file} -r ${ref_filename}
#singularity exec -B ${container_mount_dir} ${container_dir}methylseekR/ run_bigwig -h

tab_file=$(find ${output_folder}MethylseekR_output/ -name *.MethylSeekR.tab) 

echo -e "${bold}${red}MethylseekR container finished at $(timestamp)${normal}"

##############################################################MethylseekR ENDED #################################################################################################################################

echo -e "${bold}${green}##...............[17%]${normal}"

############################################################## ChromHMM BroadMode Started ##################################################################################################################################
# Chromhmm_chr_length_file # Currently modifying for broad mode. Change later for more flexibility. 
#chromhmm container
echo -e "${bold}${red}ChromHMM container starts at $(timestamp)${normal}"

### MODE ADJUSTED!!!!
singularity exec -B ${container_mount_dir} ${container_dir}chromhmm/ run_chromhmm -o ${output_folder} -m "normal" -s ${states} -c ${chromatin_file_name} -l ${chromhmm_chr_length_file} -d ${bam_input_dir} -g ${genome_version_gap} -f ${cellmarkfiletable} -b ${binsize}
#singularity exec -B ${container_mount_dir} ${container_dir}chromhmm/ run_chromhmm -h
echo -e "${bold}${red}ChromHMM container finished at $(timestamp)${normal}"

############################################################## ChromHMM ENDED #################################################################################################################################

echo -e "${bold}${green}#####............[34%]${normal}"

############################################################## EPICSEG Started #################################################################################################################################
# Storing number of histone marks which can be later used in all scripts for automation. 
histone_marks_number=${#epicseg_cmd_argument[@]}
datapath=$input_mark_files

#epicseg container
echo -e "${bold}${red}Epicseg container starts at $(timestamp)${normal}"
#singularity exec -B /vol/NGSEpiSB/projects/ /vol/NGSEpiSB/projects/students/L_Laufer/container/Mixture_Model/Epicseg/epicseg/ run_epicseg -i ${input_files[1]} -t $TMPWD -o $output_file_name -b $binsize -s $states -e $datapath -u $user_folder
singularity exec -B ${container_mount_dir} ${container_dir}epicseg/ run_epicseg -i ${input_files[1]} -t ${tmpdir}/EpiCSeg/ -o ${output_file_name} -b ${binsize} -s ${states} -e ${datapath} -u ${user_folder}
#singularity exec -B ${container_mount_dir} ${container_dir}epicseg/ run_epicseg -h
echo -e "${bold}${red}Epicseg container finished at $(timestamp)${normal}"

############################################################## EPICSEG ENDED #################################################################################################################################

echo -e "${bold}${green}########.........[51%]${normal}"

############################################################## Preprocessing Started ##########################################################################################################################

#preprocess Bssmooth container
echo -e "${bold}${red}Bssmooth container starts at $(timestamp)${normal}"
#singularity exec -B /vol/NGSEpiSB/projects /vol/NGSEpiSB/projects/students/L_Laufer/container/Mixture_Model/Bssmooth/Bssmooth/ run_smoothing -r $TMPWD/$output_file_name"_reference_bed_count.bed" -m $tab_file -s $smoothing_window -o $output_folder -b 1000 -w 4 -f $output_file_name -d $TMPWD/ -c $TMPWD/$output_file_name"_counts.txt" -g $gap_file -a $genome_version_gap
#singularity exec -B ${container_mount_dir} ${container_dir}Bssmooth/ run_smoothing -r $TMPWD/$output_file_name"_reference_bed_count.bed" -m $tab_file -s $smoothing_window -o $output_folder -b 1000 -w 4 -f $output_file_name -d $TMPWD/ -c $TMPWD/$output_file_name"_counts.txt" -g $gap_file -a $genome_version_gap
singularity exec -B ${container_mount_dir} ${container_dir}Bssmooth/ run_smoothing -h
echo -e "${bold}${red}Bssmooth container finished at $(timestamp)${normal}"

############################################################## Preprocessing Ended ##########################################################################################################################

echo -e "${bold}${green}##########.......[68%]${normal}"

############################################################## MixModel Started ########################################################################################################################
#mixmodel container
echo -e "${bold}${red}MixModel container starts at $(timestamp)${normal}"
singularity exec -B ${container_mount_dir} ${container_dir}mixmodel_new/ run_mixmodel -h
echo -e "${bold}${red}MixModel container finished at $(timestamp)${normal}"
############################################################## MixModel Ended ##########################################################################################################################

echo -e "${bold}${green}#############....[85%]${normal}"

############################################################### Plotting Started ##########################################################################################################################
#mixmodel container
echo -e "${bold}${red}MixModel container for plotting starts at $(timestamp)${normal}"

# RECHECK ARGUMENTS!!!!!!!!!!!!!
#singularity exec -B ${container_mount_dir} ${container_dir}mixmodel_new/ run_plots -m ${mode} -s ${sample_smoothing_window} -o ${output_folder} -r ${chromhmm_segmentation_file} -n ${histone_marks_number} -c ${chromatin_file_name} -g ${methyl_segment_file} -f ${mixture_file_name} -d ${average_methyl_depmix} -e ${average_methyl_epicseg} -u ${average_methyl_chromHMM}
singularity exec -B ${container_mount_dir} ${container_dir}mixmodel_new/ run_plots -h

echo -e "${bold}${red}MixModel container for plotting finished at $(timestamp)${normal}"
############################################################### Plotting Ended ##########################################################################################################################

echo -e "${bold}${green}#################.[99%]${normal}"

############################################################### Organizing Started ####################################################################################################################################################################################################################################################
# removing files 
<< 'COMMENT'
rm ${output_folder}/${mixture_file_name}_chromHMM_states_intersection.txt && rm ${output_folder}/${mixture_file_name}_EpiCSeg_states_intersection.txt
rm ${output_folder}/${mixture_file_name}_mix_chromHMM_chr_states_cpgs.bed && rm ${output_folder}/${mixture_file_name}_mix_EpiCSeg_chr_states_cpgs.bed
rm ${output_folder}/EpiCSeg/${chromatin_file_name}_EpiCSeg_average_methylation_states.txt && rm ${output_folder}/chromhmm/chromhmm_output/${chromatin_file_name}_ChromHMM_average_methylation_states.txt
rm ${output_folder}/${mixture_file_name}_average_methylation_states.txt
# moving files

mkdir ${output_folder}/{MethylSeekR,Plots}
mv ${output_folder}/chromhmm/* ${output_folder}/ChromHMM && rmdir ${output_folder}/chromhmm/
mv ${output_folder}/WGBS_Seg_Pipeline/* ${output_folder}/MethylSeekR && rmdir ${output_folder}/WGBS_Seg_Pipeline/
mv ${output_folder}/plots/* ${output_folder}/Plots && rmdir ${output_folder}/plots/
mv ${output_folder}/Plots/*Depmix_emission_matrix*png ${output_folder}/Depmix/

mv $raw_smooth_bed ${output_folder}/Files/
mv ${output_folder}/${mixture_file_name}_states_interaction_v*.txt  ${output_folder}/Files/
mv ${output_folder}/${mixture_file_name}.RData ${output_folder}/Files/
mv ${output_folder}/${mixture_file_name}_mixtureModel_filtered_matrix.txt ${output_folder}/Files/
mv ${output_folder}/${mixture_file_name}{_preprocessing_report.txt,_filtered_regions.bed} ${output_folder}/Files/
mv ${output_folder}/${chromatin_file_name}_filtered_regions.bed ${output_folder}/Files/
mv ${output_folder}/${mixture_file_name}_segmentation_reference.bed ${output_folder}/Files/

mv ${output_folder}/${mixture_file_name}_segmentation* ${output_folder}/Depmix/
rm ${output_folder}/epicseg_heatmap.txt 
rm ${output_folder}/chromhmm_heatmap.txt 
rm ${output_folder}/depmix_heatmap.txt
rm ${output_folder}/${chromatin_file_name}{*reference_bed*,.bed,_counts.txt}
#rm ${output_folder}/${chromatin_file_name}{*reference_bed*,.bed}
rm ${output_folder}/${mixture_file_name}{*_gap_filtered.bed,.txt}

if [ ! -z "$temporary_dir" ]
 then 
		mkdir -p ${user_provided_output_folder}
		cp -r ${output_folder}/* ${user_provided_output_folder}/
		rm -r ${output_folder}/*
		rmdir ${output_folder}/
		if [ -d ${user_provided_output_folder}/chromhmm ]
			then
				rm -r ${user_provided_output_folder}/chromhmm 
		fi
		if [ -d ${user_provided_output_folder}/plots ]
			then
				rm -r ${user_provided_output_folder}/plots 
		fi
fi
COMMENT
############################################################### Organizing Ended ####################################################################################################################################################################################################################################################
echo "${bold}${cyan}The mixture model segmentation pipeline finished at $(date) ${normal}"