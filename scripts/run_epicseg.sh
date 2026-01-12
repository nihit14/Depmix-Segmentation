#!/bin/bash
#run_epicseg.sh
#script for running Epicseg in the container

timestamp() {
	  date +"%T"
}

# Help
printHelp() {
   echo -e "$(tput bold)Description:$(tput sgr0)"
   echo -e "This script is part of the mixture-model segmentation. Its purpose is the MethylseekR part."
   echo -e "* For DNA methylation marks please provide two files: "
   echo -e " 		a) .tab file containg methylation calling information (Total coverage and methylated reads)"
   echo -e "		b) .segment(.gz) file, ouput of methylated segment using MethylSeekR tool."
   echo -e "It will call WGBS_seg_pipeline.sh from Abdul during the process."
   echo -e ""
   echo -e "$(tput bold)Usage:$(tput sgr0)"
   echo -e " For correct usage, see the script mixture_model_V2.sh!!!"
   echo -e ""
   echo -e "$(tput bold)Mandatory:$(tput sgr0)"
   echo -e "  For correct parameters, see the script mixture_model_V2.sh!!!"
}

# Taking all the parameters....
while getopts ":hi:t:o:u:e:n:b:s:" OPTION
do
	case $OPTION in
		h) 
			printHelp; exit 0 ;;
		i)
			input_files=$OPTARG ;;	
		t)
			TMPWD=$OPTARG ;;
		o)
			output_file_name=$OPTARG ;;
		u)
			user_folder=$OPTARG ;;
        e)
            epicseg_cmd_argument=$OPTARG ;;
        n)
            home=$OPTARG ;;
        b) 
            binsize=$OPTARG ;;
        s)
            states=$OPTARG ;;
	esac
done

source /usr/local/miniconda/bin/activate
conda activate epicseg

echo "Epicseg container"
<< 'EPICSEG'
##############################################################Epicseg Started #################################################################################################################################
histone_marks_number=${#epicseg_cmd_argument[@]}

echo -e "..................[5%]"
echo -e "Generating the genomic regions using SAMTOOLS !!!!!!"

# Preparing the genomic bedfile using samtools and awk
samtools view -H $user_folder${input_files[1]} 	| grep "@SQ"|cut -f 2,3|cut -d ":" -f 2,3|awk -F"\t|:" '{print $1,$3}' \
																|awk -vOFS='\t' '{print $1,1,$2}' | awk '$1~/^chr[1-9XY][0-9]$/ || $1~/^chr[1-9XY]$/ ||$1~/^[1-9XY][0-9]$/ || $1~/^[1-9XY]$/' \
																> $TMPWD/$output_file_name"_genomic_regions.bed"

echo -e "Producing the Chromatin counts matrix (EpiCSeg getcounts .......)"
Rscript $home/epicseg.R getcounts ${epicseg_cmd_argument[@]} --target $TMPWD/$output_file_name"_counts.txt" --regions $TMPWD/$output_file_name"_genomic_regions.bed" --binsize $binsize
echo -e "Chromatin count matrix generated:  $(timestamp)"

# Creating bedfile from the *counts_refined_regions.bed and add the count matrix to the bedfile storing it for later use. 
bedtools makewindows -b $TMPWD/$output_file_name"_counts_refined_regions.bed" -w $binsize > $TMPWD/$output_file_name".bed" 

# Add the bedfile and then merge it with the count matrix for future reference 
paste <(awk 'BEGIN{print "Chr\tStart\tEnd"}{print $1,$2,$3}' $TMPWD/$output_file_name".bed") <(awk '{print}' $TMPWD/$output_file_name"_counts.txt")  \
																|awk -v OFS='\t' '{gsub(/chr/,""); print}' \
																> $TMPWD/$output_file_name"_reference_bed_count.txt"

# Generating bedfile from the mix bedfile counts
awk -v OFS='\t' 'NR>1{$1=$1;print}' $TMPWD/$output_file_name"_reference_bed_count.txt" > $TMPWD/$output_file_name"_reference_bed_count.bed"

# Generating the model using segment (Unfiltered)
echo "Producing the chromatin model segementation:  $(timestamp)"
Rscript $home/epicseg.R segment --counts $TMPWD/$output_file_name"_counts.txt"  --regions $TMPWD/$output_file_name"_counts_refined_regions.bed" --nstates $states --outdir $TMPWD --prefix $output_file_name"_"
echo "######............[33%]"
# Removing file not required
rm $TMPWD/$output_file_name"_counts_refined_regions.bed"  
rm $TMPWD/$output_file_name"_genomic_regions.bed"

# removing chr from the first column from  file. 
awk -vOFS="\t" '{gsub(/chr/,"");print}' $TMPWD/$output_file_name".bed" > $TMPWD/tmp.bed && mv $TMPWD/tmp.bed $TMPWD/$output_file_name".bed"
awk -vOFS="\t" '{gsub(/chr/,"");print}' $TMPWD/$output_file_name"_segmentation.bed" > $TMPWD/tmp.bed  && mv $TMPWD/tmp.bed $TMPWD/$output_file_name"_segmentation.bed"
#rm $TMPWD/tmp.bed

echo "Chromatin matix generated ......................."
##############################################################Epicseg ENDED #################################################################################################################################
EPICSEG
conda deactivate
conda deactivate