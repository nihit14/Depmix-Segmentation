#!/bin/bash

# output folder
# binsize
# chromatin file name
# mixture file name
# states
# histone marks number
# mode
# raw smooth bed

bold=$(tput bold)
red=$(tput setaf 1)
normal=$(tput sgr0)

printHelp() {
   echo -e "${bold}Description:${normal}"
   echo -e "This script performs mixture model segmentation adn some file manipulation for the mixture model pipeline."
   echo -e ""
   echo -e "${bold}Mandatory parameters:${normal}"
   echo -e "  -o output folder"
   echo -e "  -m mode [broad vs narrow]"
   echo -e "  -s number of states"
   echo -e "  -c chromatin file name"
   echo -e "  -n histone marks number"
   echo -e "  -b binsize"
   echo -e "  -f mixture file name"
   echo -e "  -r raw smooth bed"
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
        s) 
            states=OPTARG ;;
        c)
            chromatin_file_name=OPTARG ;;
        n)
            histone_marks_number=OPTARG ;;
        b)
            binsize=OPTARG ;;
        f)
            mixture_file_name=OPTARG ;;
        r)
            raw_smooth_bed=OPTARG ;;
	esac
done

## adding filtered regions to one file
if [[ $mode == "broad" ]]; then
	# Adding LMR/UMR
	awk -v OFS='\t' 'NR>1{$1=$1;print $0}' ${output_folder}/${chromatin_file_name}_reference_bed_count.txt \
															|bedtools intersect -a - -b <(zcat $methyl_segment_file |awk -vOFS="\t" '{gsub(/chr/,"");if($4=="UMR" || $4=="LMR")print}') -wo \
															|awk -v OFS="\t" -v a="$histone_marks_number" '{b=3+a+4;print $1,$2,$3,$b}' \
															|bedtools groupby -i - -g 1,2,3 -c 4 -o distinct |sort -k1,1 -k2,2n > ${output_folder}/${mixture_file_name}_filtered_regions.bed
fi

# Adding Gaps 
awk -v OFS="\t" 'NR>1{print}' ${output_folder}/${mixture_file_name}.txt \
															|bedtools intersect -a - -b <(awk -vOFS="\t" '{gsub(/chr/,"");print}' ${gap_file}) -wo \
															|awk -v OFS="\t" -v c="$histone_marks_number" '{d=3+c+4+7;print $1,$2,$3,$d}' \
															|bedtools groupby -i - -g 1,2,3 -c 4 -o distinct |sort -k1,1 -k2,2n \
															>> ${output_folder}/${mixture_file_name}_filtered_regions.bed
# Adding Oultiers
awk -vOFS="\t" 'NR>1{print}' ${output_folder}/${mixture_file_name}_mixtureModel_filtered_matrix.txt|bedtools subtract -a /${output_folder}/${mixture_file_name}_gap_filtered.bed -b - -A \
															|awk -vOFS="\t" '{print $1,$2,$3,"Outliers"}' \
															|bedtools groupby -i - -g 1,2,3 -c 4 -o distinct |sort -k1,1 -k2,2n \
															>> ${output_folder}/${mixture_file_name}_filtered_regions.bed

echo "############......[60%]"
echo "Final Input matrix generated"

echo "Calling the mixture model script"

echo "Begining of training and prediction of the mixture model: $(timestamp)"

Rscript --vanilla ${home}/mixturemodel.r ${output_folder}/${mixture_file_name}_mixtureModel_filtered_matrix.txt ${states} ${histone_marks_number} ${mixture_file_name}

echo "Finishing prediction of the mixture model: $(timestamp)"

# TABIX #?????????????????????????????????????????????? + bedtools => PLOT CONTAINER?

# Producing the final segment file
cat ${output_folder}/${mixture_file_name}_segmentation_repeat.bed|cat - <(awk -v OFS="\t" '$4!="Outliers"{print $1,$2,$3,$4,0,".",$2,$3,"0,0,0"}' ${output_folder}/${mixture_file_name}_filtered_regions.bed) \
			|sort -k1,1 -k2,2n -k3,3n \
			|bedtools groupby -i - -g 1,4 -c 2,3,5,6,7,8,9 -o min,max,first,first,min,max,first \
			|awk -v OFS="\t" '{print $1,$3,$4,$2,$5,$6,$7,$8,$9}' |sort -k 1,1 -k2,2n \
			> ${output_folder}/temp.bed
cat ${output_folder}/temp.bed	|cat - <(bedtools intersect -b <(cat ${output_folder}/temp.bed) -a <(awk -v OFS="\t" '$4=="Outliers"{print $1,$2,$3,$4,0,".",$2,$3,"0,0,0"}' ${output_folder}/${mixture_file_name}_filtered_regions.bed) -v ) \
			|sort -k1,1 -k2,2n -k3,3n \
			> ${output_folder}/${mixture_file_name}_segmentation.bed
rm ${output_folder}/temp.bed

cat ${output_folder}/${mixture_file_name}_segmentation_repeat.bed |cat - <(awk -v OFS="\t" '{print $1,$2,$3,$4,0,".",$2,$3,"0,0,0"}' ${output_folder}/${mixture_file_name}_filtered_regions.bed) \
						|sort -k1,1 -k2,2n -k3,3n \
						|bedtools groupby -i - -g 1,4 -c 2,3,5,6,7,8,9 -o min,max,first,first,min,max,first \
						|awk -v OFS="\t" '{print $1,$3,$4,$2,$5,$6,$7,$8,$9}' \
						|sort -k 1,1 -k2,2n \
						> ${output_folder}/${mixture_file_name}_segmentation_reference.bed

# Sorting and zipping the segmentation files
# ChromHMM 

if [[ $mode == "broad" ]]; then
	zcat ${output_folder}/chromhmm/chromhmm_output/${chromatin_file_name}_ChromHMM_segmentation.bed.gz|sort -k 1,1 -k2,2n|awk -vOFS="\t" '{gsub(/chr/,"");print}' > ${output_folder}/temp.bed && mv ${output_folder}/temp.bed ${output_folder}/chromhmm/chromhmm_output/${chromatin_file_name}_ChromHMM_segmentation.bed 
	rm ${output_folder}/chromhmm/chromhmm_output/${chromatin_file_name}_ChromHMM_segmentation.bed.gz
	bgzip ${output_folder}/chromhmm/chromhmm_output/${chromatin_file_name}_ChromHMM_segmentation.bed && tabix -p bed -S 1 ${output_folder}/chromhmm/chromhmm_output/${chromatin_file_name}_ChromHMM_segmentation.bed.gz
	awk -vOFS="\t" 'NR>1{gsub(/chr/,"");print}' ${output_folder}/chromhmm/chromhmm_output_ov/${chromatin_file_name}_${states}_ChromHMM_NoFilter_dense.bed  > ${output_folder}/temp.bed && mv ${output_folder}/temp.bed ${output_folder}/chromhmm/chromhmm_output_ov/${chromatin_file_name}_ChromHMM_segmentation.bed
	bgzip ${output_folder}/chromhmm/chromhmm_output_ov/${chromatin_file_name}_ChromHMM_segmentation.bed && tabix -p bed -S 1 ${output_folder}/chromhmm/chromhmm_output_ov/${chromatin_file_name}_ChromHMM_segmentation.bed.gz
elif [[ $mode == "narrow" ]]; then
	awk -vOFS="\t" 'NR>1{gsub(/chr/,"");print}' ${output_folder}/chromhmm/chromhmm_output_ov/${chromatin_file_name}_${states}_ChromHMM_NoFilter_dense.bed  > ${output_folder}/temp.bed && mv ${output_folder}/temp.bed ${output_folder}/chromhmm/chromhmm_output_ov/${chromatin_file_name}_ChromHMM_segmentation.bed
	bgzip ${output_folder}/chromhmm/chromhmm_output_ov/${chromatin_file_name}_ChromHMM_segmentation.bed && tabix -p bed -S 1 ${output_folder}/chromhmm/chromhmm_output_ov/${chromatin_file_name}_ChromHMM_segmentation.bed.gz
else
		echo "Incorrect mode! Neither broad nor narrow provided."
fi

# Depmix
sort -k 1,1 -k2,2n ${output_folder}/${mixture_file_name}_segmentation_repeat.bed > ${output_folder}/temp.bed && mv ${output_folder}/temp.bed ${output_folder}/${mixture_file_name}_segmentation_repeat.bed
bgzip ${output_folder}/${mixture_file_name}_segmentation_repeat.bed && tabix -p bed -S 1 ${output_folder}/${mixture_file_name}_segmentation_repeat.bed.gz # Mixturemodel segmentation file
bgzip ${output_folder}/${mixture_file_name}_segmentation.bed && tabix -p bed -S 1  ${output_folder}/${mixture_file_name}_segmentation.bed.gz 				 # Mixturemodel segmentation file
# EpiCSeg
bgzip ${output_folder}/EpiCSeg/${chromatin_file_name}_EpiCSeg_segmentation.bed && tabix -p bed -S 1  ${output_folder}/EpiCSeg/${chromatin_file_name}_EpiCSeg_segmentation.bed.gz # EpiCSeg segmentation file
echo "${bold}${red}Mixture model script completion: $(timestamp)${normal}"

echo "Generating plots: $(timestamp)"

# Temporary files for producing plots from EpiCSeg,MixtureModel and MethylseekR
raw_smooth_bed=$(find ${output_folder}/ -name *_raw.smooth.bed)
bedtools intersect -a <(zcat ${output_folder}/${mixture_file_name}_segmentation_repeat.bed.gz) -b ${raw_smooth_bed} -wao \
						|awk -vOFS="\t" '{if ($10==".") {$10=0;$11=0;$12=0;$13=0};print}' \
						|bedtools merge -i - -c 4,5,6,7,8,9,17 -o first,first,first,first,first,first,sum -d -1 \
						|bedtools intersect -a - -b <(zcat ${output_folder}/EpiCSeg/${chromatin_file_name}_EpiCSeg_segmentation.bed.gz) -wo \
						|awk -vOFS="\t" 'BEGIN{print "chr\tstart\tend\tmix_state\tcpg\tchr_state"} {print $1,$2,$3,$4,$10,$14}' \
						> ${output_folder}/${mixture_file_name}_mix_EpiCSeg_chr_states_cpgs.bed

bedtools intersect -a <(awk -vOFS="\t" 'NR>1{print}' ${output_folder}/${mixture_file_name}_mix_EpiCSeg_chr_states_cpgs.bed) -b <(zcat $methyl_segment_file |awk -vOFS="\t" 'NR>1{print}') -wa -wb -f 1.0|cut -f 4,6,10 \
						> ${output_folder}/${mixture_file_name}_EpiCSeg_states_intersection.txt

# Temporary files for producing plots from chromHMM,MixtureModel and MethylseekR
if [[ $mode == "broad" ]]; then
	bedtools intersect -a <(zcat ${output_folder}/${mixture_file_name}_segmentation_repeat.bed.gz) -b ${raw_smooth_bed} -wao \
						|awk -vOFS="\t" '{if ($10==".") {$10=0;$11=0;$12=0;$13=0};print}' \
						|bedtools merge -i - -c 4,5,6,7,8,9,17 -o first,first,first,first,first,first,sum -d -1 \
						|bedtools intersect -a - -b <(zcat ${output_folder}/chromhmm/chromhmm_output/${chromatin_file_name}_ChromHMM_segmentation.bed.gz|awk -vOFS="\t" '{gsub(/chr/,"");print}') -wo \
						|awk -vOFS="\t" 'BEGIN{print "chr\tstart\tend\tmix_state\tcpg\tchr_state"} {print $1,$2,$3,$4,$10,$14}' \
						> ${output_folder}/${mixture_file_name}_mix_chromHMM_chr_states_cpgs.bed
elif [[ $mode == "narrow" ]]; then
	bedtools intersect -a <(zcat ${output_folder}/${mixture_file_name}_segmentation_repeat.bed.gz) -b ${raw_smooth_bed} -wao \
						|awk -vOFS="\t" '{if ($10==".") {$10=0;$11=0;$12=0;$13=0};print}' \
						|bedtools merge -i - -c 4,5,6,7,8,9,17 -o first,first,first,first,first,first,sum -d -1 \
						|bedtools intersect -a - -b <(zcat ${output_folder}/chromhmm/chromhmm_output_ov/${chromatin_file_name}_ChromHMM_segmentation.bed.gz|awk -vOFS="\t" '{gsub(/chr/,"");print}') -wo \
						|awk -vOFS="\t" 'BEGIN{print "chr\tstart\tend\tmix_state\tcpg\tchr_state"} {print $1,$2,$3,$4,$10,$14}' \
						> ${output_folder}/${mixture_file_name}_mix_chromHMM_chr_states_cpgs.bed
else 
	echo "Incorrect mode! Neither broad nor narrow provided."
fi


bedtools intersect -a <(awk -vOFS="\t" 'NR>1{print}' ${output_folder}/${mixture_file_name}_mix_chromHMM_chr_states_cpgs.bed) -b <(zcat $methyl_segment_file |awk -vOFS="\t" 'NR>1{print}') -wa -wb -f 1.0|cut -f 4,6,10 \
						> ${output_folder}/${mixture_file_name}_chromHMM_states_intersection.txt


# Generating files for Heatmaps based on non-repeat files 
# Temporary variables 
temp=$(expr 13 + $histone_marks_number - 1)  # temporary variable to store column number where the histone marks end  for first command
temp1=$(echo $(seq 13  $temp)|tr ' ' ',')    # temporary variable to store column number where the histone marks starts and end for first command
temp2=$(expr 3 + $histone_marks_number)			# column number for the cut command operation for first command
temp3=$(expr 4 + $histone_marks_number)	 # temporary variable to store column number where the histone marks starts for second command
temp4=$(echo $(seq 5  $temp3)|tr ' ' ',')	 	# temporary variable to store column number where the histone marks starts and end for second command
temp5=$(expr 4 + $histone_marks_number + 4)  # column number for the operation
a=$(printf 'first,%.0s' {seq 1 $histone_marks_number})  # temporary variable to store column operations
b=$(echo $a"mean")																	# temporary variable to store column operations
c=$(head -n 1 ${output_folder}/${mixture_file_name}_mixtureModel_filtered_matrix.txt|cut -f 4-$temp2)  
d=$(echo "chr start end state "$c" DNA_methyl" |tr ' ' '\t')
#e=$(echo "states "$c" DNA_methyl"|tr ' ' ',') #column header for emission matrix 

# All the three files below needs header for the later heatmap. 

# Depmix
bedtools intersect -a <(zcat ${output_folder}/${mixture_file_name}_segmentation.bed.gz) -b <(cut -f 1-$temp2 ${output_folder}/${mixture_file_name}_mixtureModel_filtered_matrix.txt) -wa -wb|bedtools groupby -i - -g 1,2,3,4 -c $temp1 -o sum \
					>  ${output_folder}/depmix_heatmap_temp.txt
bedtools intersect -a <(cat  ${output_folder}/depmix_heatmap_temp.txt) -b <(awk -vOFS="\t" '$4!=0{print $1,$2,$2+1,$5/$4}' ${raw_smooth_bed}) -wa -wb |bedtools groupby -i - -g 1,2,3,4 -c $temp4,$temp5 -o $b \
					|awk -vOFS="\t" -v header="$d" 'BEGIN{print header}{print $0}' \
					>  ${output_folder}/depmix_heatmap.txt
rm  ${output_folder}/depmix_heatmap_temp.txt

# ChromHMM
if [[ $mode == "broad" ]]; then
		bedtools intersect -a <(zcat ${output_folder}/chromhmm/chromhmm_output/${chromatin_file_name}_ChromHMM_segmentation.bed.gz|awk -vOFS="\t" '{gsub(/chr/,"");print}') -b <(cut -f 1-$temp2 ${output_folder}/${mixture_file_name}_mixtureModel_filtered_matrix.txt) -wa -wb|bedtools groupby -i - -g 1,2,3,4 -c $temp1 -o sum \
					>  ${output_folder}/chromhmm_heatmap_temp.txt
elif [[ $mode == "narrow" ]]; then
		bedtools intersect -a <(zcat ${output_folder}/chromhmm/chromhmm_output_ov/${chromatin_file_name}_ChromHMM_segmentation.bed.gz|awk -vOFS="\t" '{gsub(/chr/,"");print}') -b <(cut -f 1-$temp2 ${output_folder}/${mixture_file_name}_mixtureModel_filtered_matrix.txt) -wa -wb|bedtools groupby -i - -g 1,2,3,4 -c $temp1 -o sum \
					>  ${output_folder}/chromhmm_heatmap_temp.txt
else
		echo "Incorrect mode! Neither broad nor narrow provided."
fi

bedtools intersect -a <(cat  ${output_folder}/chromhmm_heatmap_temp.txt) -b <(awk -vOFS="\t" '$4!=0{print $1,$2,$2+1,$5/$4}' ${raw_smooth_bed}) -wa -wb |bedtools groupby -i - -g 1,2,3,4 -c $temp4,$temp5 -o $b \
			|awk -vOFS="\t" -v header="$d" 'BEGIN{print header}{print $0}' \
			>  ${output_folder}/chromhmm_heatmap.txt
rm  ${output_folder}/chromhmm_heatmap_temp.txt

# EpiCSeg
bedtools intersect -a <(zcat ${output_folder}/EpiCSeg/${chromatin_file_name}_EpiCSeg_segmentation.bed.gz) -b <(cut -f 1-$temp2 ${output_folder}/${mixture_file_name}_mixtureModel_filtered_matrix.txt) -wa -wb|bedtools groupby -i - -g 1,2,3,4 -c $temp1 -o sum \
					>  ${output_folder}/epicseg_heatmap_temp.txt
bedtools intersect -a <(cat  ${output_folder}/epicseg_heatmap_temp.txt) -b <(awk -vOFS="\t" '$4!=0{print $1,$2,$2+1,$5/$4}' ${raw_smooth_bed}) -wa -wb |bedtools groupby -i - -g 1,2,3,4 -c $temp4,$temp5 -o $b \
					|awk -vOFS="\t" -v header="$d" 'BEGIN{print header}{print $0}' \
					>  ${output_folder}/epicseg_heatmap.txt
rm  ${output_folder}/epicseg_heatmap_temp.txt


# Generating files for Average DNA methylation
# EpiCSeg
bedtools intersect -a <(zcat ${output_folder}/EpiCSeg/${chromatin_file_name}_EpiCSeg_segmentation.bed.gz) -b <(awk -vOFS="\t" '$4!=0{print $1,$2,$3,$5/$4}' ${raw_smooth_bed}) -wa -wb|bedtools groupby -i - -g 1,2,3,4 -c 13 -o mean | cut -f 4,5 >  ${output_folder}/EpiCSeg/${chromatin_file_name}_EpiCSeg_average_methylation_states.txt
average_methyl_epicseg=${output_folder}/EpiCSeg/${chromatin_file_name}_EpiCSeg_average_methylation_states.txt
# ChromHMM
if [[ $mode == "broad" ]]; then
		bedtools intersect -a <(zcat ${output_folder}/chromhmm/chromhmm_output/${chromatin_file_name}_ChromHMM_segmentation.bed.gz|awk -vOFS="\t" '{gsub("chr","");print}') -b <(awk -vOFS="\t" '$4!=0{print $1,$2,$3,$5/$4}' ${raw_smooth_bed}) -wa -wb|bedtools groupby -i - -g 1,2,3,4 -c 13 -o mean | cut -f 4,5 >  ${output_folder}/chromhmm/chromhmm_output/${chromatin_file_name}_ChromHMM_average_methylation_states.txt
		average_methyl_chromHMM=${output_folder}/chromhmm/chromhmm_output/${chromatin_file_name}_ChromHMM_average_methylation_states.txt
		chromhmm_segmentation_file=${output_folder}/chromhmm/chromhmm_output/${chromatin_file_name}_ChromHMM_segmentation.bed.gz
elif [[ $mode == "narrow" ]]; then
		bedtools intersect -a <(zcat ${output_folder}/chromhmm/chromhmm_output_ov/${chromatin_file_name}_ChromHMM_segmentation.bed.gz|awk -vOFS="\t" '{gsub("chr","");print}') -b <(awk -vOFS="\t" '$4!=0{print $1,$2,$3,$5/$4}' ${raw_smooth_bed}) -wa -wb|bedtools groupby -i - -g 1,2,3,4 -c 13 -o mean | cut -f 4,5 >  ${output_folder}/chromhmm/chromhmm_output_ov/${chromatin_file_name}_ChromHMM_average_methylation_states.txt
		average_methyl_chromHMM=${output_folder}/chromhmm/chromhmm_output_ov/${chromatin_file_name}_ChromHMM_average_methylation_states.txt
		chromhmm_segmentation_file=${output_folder}/chromhmm/chromhmm_output_ov/${chromatin_file_name}_ChromHMM_segmentation.bed.gz
else
		echo "Incorrect mode! Neither broad nor narrow provided."
fi

# Depmix
bedtools intersect -a <(zcat ${output_folder}/${mixture_file_name}_segmentation.bed.gz) -b <(awk -vOFS="\t" '$4!=0{print $1,$2,$3,$5/$4}' ${raw_smooth_bed}) -wa -wb|bedtools groupby -i - -g 1,2,3,4 -c 13 -o mean | cut -f 4,5 >  ${output_folder}/${mixture_file_name}_average_methylation_states.txt
average_methyl_depmix=${output_folder}/${mixture_file_name}_average_methylation_states.txt



# hard coded !!!!!!--> need to be change for general purpose use (column names)
bedtools intersect -a ${output_folder}/${mixture_file_name}_mix_EpiCSeg_chr_states_cpgs.bed -b ${output_folder}/${mixture_file_name}_mix_chromHMM_chr_states_cpgs.bed -wo |awk -vOFS="\t" 'BEGIN{print "Chr\tStart\tEnd\tMix\tCpGs\tEpiCSeg\tChr\tStart\tEnd\tMix\tCpGs\tChromHMM\tOverlap_bp"}{print}' > ${output_folder}/${mixture_file_name}_states_interaction_v1.txt
paste -d '\t' ${output_folder}/${mixture_file_name}_EpiCSeg_states_intersection.txt ${output_folder}/${mixture_file_name}_chromHMM_states_intersection.txt |awk -vOFS="\t" 'BEGIN{print "Mix\tEpiCseg\tMethyl\tChromHMM"}{print $1,$2,$3,$5}' > ${output_folder}/${mixture_file_name}_states_interaction_v2.txt