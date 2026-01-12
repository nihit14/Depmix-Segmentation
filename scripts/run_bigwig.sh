#!/bin/bash
#run_wgbs_pipeline.sh
#script for running methylseekR in the container

# Help
printHelp() {
   echo -e "$(tput bold)Description:$(tput sgr0)"
   echo -e "This script is part of the mixture-model segmentation. Its purpose is the BigWig creation."
   echo -e ""
   echo -e "$(tput bold)Mandatory parameters:$(tput sgr0)"
   echo -e "  -c chromhmm chr length file"
   echo -e "  -o output folder"
   echo -e "  - r ref filename"
}

# Taking all the parameters....
while getopts ":hc:o:r:" OPTION
do
	case $OPTION in
		h) 
			printHelp; exit 0 ;;
		
		c)
			chromhmm_chr_length_file=$OPTARG ;;

		o)
			output_folder=$OPTARG ;;

		r)
			ref_filename=$OPTARG ;;
	esac
done

source /usr/local/miniconda/bin/activate base
conda activate /usr/local/miniconda/envs/methylseekR/

tab_file=$(find $output_folder/WGBS_Seg_Pipeline/ -name *.MethylSeekR.tab) 
methyl_segment_file=$(find $output_folder/WGBS_Seg_Pipeline/ -name *.segments.bed.gz)
echo -e "Found tab file: $tab_file"
echo -e "Found methyl segment file: $methyl_segment_file"

ref_filename=$(basename ${tab_file} .tab)

echo -e "Found raw smoothing file: $raw_smooth_bed"

awk -vOFS="\t" '{print "chr"$1,$2,$2+1,$4/$3}' ${tab_file} > ${output_folder}/Files/${ref_filename}_meth.bedGraph
awk -vOFS="\t" '{print "chr"$1,$2,$2+1,$3}' ${tab_file} > ${output_folder}/Files/${ref_filename}_cov.bedGraph
bedGraphToBigWig ${output_folder}/Files/${ref_filename}_meth.bedGraph ${chromhmm_chr_length_file} ${output_folder}/Files/${ref_filename}_meth.bw  
bedGraphToBigWig ${output_folder}/Files/${ref_filename}_cov.bedGraph ${chromhmm_chr_length_file} ${output_folder}/Files/${ref_filename}_cov.bw

rm ${output_folder}/Files/*.bedGraph


conda deactivate
conda deactivate