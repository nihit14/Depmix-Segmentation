#!/bin/bash

# output folder
# chromhmm_segmentation_file
# mixture file name
# histone marks number
# methyl_segment_file
# chromatin_file_name
# sample_smoothing_window
# mode
# average_methyl_chromHMM
# average_methyl_depmix
# average_methyl_epicseg

bold=$(tput bold)
red=$(tput setaf 1)
normal=$(tput sgr0)

printHelp() {
   echo -e "${bold}Description:${normal}"
   echo -e "This script performs plotting for the mixture model pipeline."
   echo -e ""
   echo -e "${bold}Mandatory parameters:${normal}"
   echo -e "  -o output folder"
   echo -e "  -m mode [broad vs narrow]"
   echo -e "  -s sample smoothing window"
   echo -e "  -c chromatin file name"
   echo -e "  -n histone marks number"
   echo -e "  -f mixture file name"
   echo -e "  -g methyl segment file"
   echo -e "  -r chromhmm segmentation file"
   echo -e "  -d average methyl depmix file"
   echo -e "  -e average methyl epicseg file"
   echo -e "  -u average methyl chromHMM file"
}

# Taking all the parameters....
while getopts ":ho:m:s:c:n:b:f:r:" OPTION
do
	case $OPTION in
		h) 
			printHelp; exit 0 ;;
		o)
            output_folder=OPTARG ;;
        m)
            mode=OPTARG ;;
        r)
            chromhmm_segmentation_file=OPTARG ;;
        n)
            histone_marks_number=OPTARG ;;
        f)
            mixture_file_name=OPTARG ;;
        g)
            methyl_segment_file=OPTARG ;;
        c)
            chromatin_file_name=OPTARG ;;
        s)
            sample_smoothing_window=OPTARG ;;
        d)
            average_methyl_depmix=OPTARG ;;
        e)
            average_methyl_epicseg=OPTARG ;;
        u)
            average_methyl_chromHMM=OPTARG ;;
	esac
done

home="/usr/local/src"
source /usr/local/miniconda/bin/activate base
conda activate mixtureModel

# Rcript that take both files to generate all plots 
# rewrite depmix model file in proper format
awk '{if(NR==1)print "States\t"$0 ;else print $0}' ${output_folder}/Depmix/${mixture_file_name}_model.txt > temp && mv temp ${output_folder}/Depmix/${mixture_file_name}_model.txt
# Temporary plots for testing. 

Rscript --vanilla $home/heatmaps.r ${output_folder}/depmix_heatmap.txt ${output_folder}/chromhmm_heatmap.txt ${output_folder}/epicseg_heatmap.txt ${output_folder}/Depmix/${mixture_file_name}_model.txt ${output_folder}/plots ${chromatin_file_name} ${states} ${histone_marks_number} ${sample_smoothing_window} ${mode}

# Plots from main pipeline 
Rscript --vanilla $home/mixturemodel_plots_I.r ${output_folder}/${mixture_file_name}_mix_chromHMM_chr_states_cpgs.bed ${output_folder}/${mixture_file_name}_mixtureModel_filtered_matrix.txt ${output_folder}/plots ${chromatin_file_name} ${states} ${output_folder}/${mixture_file_name}_chromHMM_states_intersection.txt ${histone_marks_number} ${sample_smoothing_window} ChromHMM ${mode} ${average_methyl_chromHMM} ${average_methyl_epicseg} ${average_methyl_depmix}
Rscript --vanilla $home/mixturemodel_plots_I.r ${output_folder}/${mixture_file_name}_mix_EpiCSeg_chr_states_cpgs.bed ${output_folder}/${mixture_file_name}_mixtureModel_filtered_matrix.txt ${output_folder}/plots ${chromatin_file_name} ${states} ${output_folder}/${mixture_file_name}_EpiCSeg_states_intersection.txt ${histone_marks_number} ${sample_smoothing_window} EpiCSeg ${mode} ${average_methyl_chromHMM} ${average_methyl_epicseg} ${average_methyl_depmix}

# Average length plots 
Rscript --vanilla $home/mixturemodel_plots_II.r ${chromhmm_segmentation_file} ${output_folder}/${mixture_file_name}_segmentation.bed.gz ${methyl_segment_file} ${output_folder}/plots $chromatin_file_name $states ${sample_smoothing_window} ChromHMM ${mode}
Rscript --vanilla $home/mixturemodel_plots_II.r ${output_folder}/EpiCSeg/${chromatin_file_name}_EpiCSeg_segmentation.bed.gz ${output_folder}/${mixture_file_name}_segmentation.bed.gz ${methyl_segment_file} ${output_folder}/plots $chromatin_file_name $states ${sample_smoothing_window} EpiCSeg ${mode}

conda deactivate
conda deactivate