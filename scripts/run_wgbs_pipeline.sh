#!/bin/bash
#run_wgbs_pipeline.sh
#script for running methylseekR in the container

# Help
printHelp() {
   echo -e "$(tput bold)Description:$(tput sgr0)"
   echo -e "This script is part of the mixture-model segmentation. Its purpose is the MethylseekR part."
   echo -e "* For DNA methylation marks please provide two files: "
   echo -e " 		a) .tab file containg methylation calling information (Total coverage and methylated reads)"
   echo -e "		b) .segment(.gz) file, ouput of methylated segment using MethylSeekR tool."
   echo -e "It will call WGBS_seg_pipeline.sh from Abdul during the process."
   echo -e ""
   echo -e "$(tput bold)Mandatory parameters:$(tput sgr0)"
   echo -e "  -i methyl bed file"
   echo -e "  -n outputfile name"
   echo -e "  -t temporary working directory"
   echo -e "  -o output folder"
   echo -e "  -g genome version gap file"
}

# Taking all the parameters....
while getopts ":hi:n:t:o:g:" OPTION
do
	case $OPTION in
		h) 
			printHelp; exit 0 ;;

		i)
			methyl_bed_file=$OPTARG ;;
		
		n)
			output_file_name=$OPTARG ;;
		
		t)
			TMPWD=$OPTARG ;;

		o)
			output_folder=$OPTARG ;;

		g)
			genome_version_gap=$OPTARG ;;
	esac
done
echo $@

echo -e "$(tput bold)$(tput setaf 1)WGBS pipeline container$(tput sgr0)"

<< 'COMMENT'
COMMENT
source /usr/local/miniconda/bin/activate base
conda activate /usr/local/miniconda/envs/methylseekR/

#echo "MethylseekR container"
##############################################################MethylseeekR Started #################################################################################################################################

bash /usr/local/src/WGBS_seg_pipeline.sh -i ${methyl_bed_file} -g ${genome_version_gap} -l 1 -m 0.5 -f 5 -n ${output_file_name} -o ${output_folder} -t ${TMPWD}

##############################################################MethylseekR ENDED #################################################################################################################################

conda deactivate
conda deactivate
