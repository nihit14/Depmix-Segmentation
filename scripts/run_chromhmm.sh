# !/bin/bash
# run_chromhmm

# output_folder
# binsize
# mode
# states
# chromatin_file_name
# chromhmm_chr_length_file
# bam_input_dir
# cellmarkfiletable
# genome_version_gap

bold=$(tput bold)
red=$(tput setaf 1)
normal=$(tput sgr0)

printHelp() {
   echo -e "${bold}Description:${normal}"
   echo -e "This script performs the ChromHMM part for the mixture model segmentation pipeline."
   echo -e "This step includes: ChromHMM, Samtool, Tabix, Bedtools, BGZIP."
   echo -e ""
   echo -e "${bold}Mandatory parameters:${normal}"
   echo -e "  -o output folder"
   echo -e "  -b binsize"
   echo -e "  -m mode [broad vs narrow]"
   echo -e "  -s number of states"
   echo -e "  -c chromatin file name"
   echo -e "  -l chromhmm chr length file"
   echo -e "  -d bam input dir"
   echo -e "  -f cellmark file table"
   echo -e "  -g genome version gap"
}

# Taking all the parameters....
while getopts ":ho:b:m:s:c:l:d:f:g:" OPTION
do
	case $OPTION in
		h) 
			printHelp; exit 0 ;;
		o)
			output_folder=$OPTARG ;;
		b)
			binsize=$OPTARG ;;
		m)
			mode=$OPTARG ;;
		s)
			states=$OPTARG ;;
		c)
			chromatin_file_name=$OPTARG ;;
		l)
			chromhmm_chr_length_file=$OPTARG ;;
		d)
			bam_input_dir=$OPTARG ;;
		f)
			cellmarkfiletable=$OPTARG ;;
		g)
			genome_version_gap=$OPTARG ;;

	esac
done

java -mx6000M -jar /ChromHMM/ChromHMM.jar BinarizeBam -b ${binsize} ${chromhmm_chr_length_file} ${bam_input_dir} ${cellmarkfiletable} ${output_folder}chromhmm/chromhmm_bin  
java -mx6000M -Djava.awt.headless=true -jar /ChromHMM/ChromHMM.jar LearnModel -b ${binsize} -i ChromHMM_NoFilter -noautoopen ${output_folder}chromhmm/chromhmm_bin/ ${output_folder}chromhmm/chromhmm_output_ov ${states} ${genome_version_gap} 
# remove previously existing filter_regions_file and creating new
[ -f ${output_folder}/${chromatin_file_name}_filtered_regions.bed ] && rm ${output_folder}/${chromatin_file_name}_filtered_regions.bed
touch ${output_folder}/${chromatin_file_name}_filtered_regions.bed

if [ ${mode} == "broad" ]
then
	for files in $(ls ${output_folder}/chromhmm/chromhmm_bin/*binary.txt)
	do
		sample=$(head -n 1 $files |cut -f 1 )
		chrom=$(head -n 1 $files|cut -f 2 )
		marks=$(head -n 2 $files|tail -1 )
		a=$(basename $files _binary.txt|rev|cut -d '_' -f 1|rev)
		paste <(bedtools makewindows -g <(awk -vOFS='\t' -v chromosome="$a" '$1==chromosome {print}' $chromhmm_chr_length_file) -w ${binsize} |awk -vOFS="\t" -v bins="$binsize" '$3-$2==bins{print}') <(awk 'NR>2{print}' $files)  |awk -vOFS="\t" '{print}' |sort -k1,1 -k2,2n > ${output_folder}/chromhmm/bed/tmp_${a}.bed
		bedtools subtract -a ${output_folder}/chromhmm/bed/tmp_${a}.bed -b <(zcat ${methyl_segment_file} |  awk -vOFS="\t" '{gsub(/chr/,"");print}' |awk -vOFS="\t" '{print "chr"$0}'|awk -vOFS="\t" '$4=="UMR" || $4=="LMR" {print}' |sort -k1,1 -k2,2n) -A |sort -k1,1 -k2,2n > ${output_folder}/chromhmm/bed/${chromatin_file_name}_reference_${a}_binary.bed 
		bedtools intersect -a ${output_folder}/chromhmm/bed/tmp_${a}.bed -b <(zcat ${methyl_segment_file} |  awk -vOFS="\t" '{gsub(/chr/,"");print}' |awk -vOFS="\t" '{print "chr"$0}'|awk -vOFS="\t" '$4=="UMR" || $4=="LMR" {print}' |sort -k1,1 -k2,2n) -wo |awk -vOFS="\t" -v a="$histone_marks_number" '{b=a+7;print $1,$2,$3,$b}' |bedtools groupby -i - -g 1,2,3 -c 4 -o distinct |sort -k1,1 -k2,2n >> ${output_folder}/${chromatin_file_name}_filtered_regions.bed
		echo -e ${sample}"\t"${chrom}"\n"${marks}|cat  - <(cut  -f 4- ${output_folder}/chromhmm/bed/${chromatin_file_name}_reference_${a}_binary.bed ) > ${output_folder}/chromhmm/chromhmm_binaries/${chromatin_file_name}_UMR_LMR_filt_${a}_binary.txt  #|awk -v b=$sample -v c=$marks 'BEGIN{print b"\n"c}{print}' > ${output_folder}/chromhmm/chromhmm_binaries/${chromatin_file_name}_UMR_LMR_filt_${a}_binary.txt 
		sed -e 's/ /\t/g'  ${output_folder}/chromhmm/chromhmm_binaries/${chromatin_file_name}_UMR_LMR_filt_${a}_binary.txt  > temp && mv temp ${output_folder}/chromhmm/chromhmm_binaries/${chromatin_file_name}_UMR_LMR_filt_${a}_binary.txt
	done
	java -mx6000M  -Djava.awt.headless=true -jar /ChromHMM/ChromHMM.jar LearnModel -b ${binsize} -i ChromHMM -noautoopen -nobed -nobrowser -noenrich ${output_folder}/chromhmm/chromhmm_binaries/ ${output_folder}/chromhmm/chromhmm_output/ ${states} ${genome_version_gap}
	java -mx4000M  -jar /ChromHMM/ChromHMM.jar MakeSegmentation -b ${binsize} -i ChromHMM ${output_folder}/chromhmm/chromhmm_output/model_${states}_ChromHMM.txt ${output_folder}/chromhmm/chromhmm_binaries ${output_folder}/chromhmm/chromhmm_output/

# Normal ChromHMM run
#java -mx6000M  -Djava.awt.headless=true -jar /ChromHMM/ChromHMM.jar LearnModel -b ${binsize} -i ChromHMM_NoFilter -noautoopen  ${output_folder}/chromhmm/chromhmm_bin/ ${output_folder}/chromhmm/chromhmm_output_ov/ ${states} ${genome_version_gap} 
	for files in $(ls ${output_folder}/chromhmm/bed/*reference*.bed)
	do
		a=$(basename $files .bed|rev|cut -d '_' -f 2|rev)
		paste  <(cat $files |sort -k1,1 -k2,2n) <(awk -vOFS='\t' -v chr="$a" '$1==chr{print}' ${output_folder}/chromhmm/chromhmm_output/${chromatin_file_name}_${states}_ChromHMM_segments.bed|bedtools makewindows -b - -w ${binsize} -i src|sort -k1,1 -k2,2n -k3,3n |cut -f 4) \
						|cut -f 1,2,3,7 |sort -k1,1 -k2,2n -k3,3n |awk -v OFS="\t" '{print}' > ${output_folder}/chromhmm/chromhmm_output/${chromatin_file_name}_${a}_temp.bed 
	done
	cat ${output_folder}/chromhmm/chromhmm_output/*temp.bed  |sort -k1,1 -k2,2n -k3,3n |awk -v OFS="\t" '{print}' > ${output_folder}/chromhmm/chromhmm_output/${chromatin_file_name}_segmentation.bed #'NR==1{split($0,current,"\t")} NR>1{split($0,b,"\t"); if(current[1]==b[1] && current[3]-b[2]==0 && current[4]==b[4]){current[3]=b[3]} else {print  current[1],current[2],current[3],current[4]; current[1]=b[1];current[2]=b[2];current[3]=b[3]; current[4]=b[4]}} END{print current[1],current[2],current[3],current[4]}' > ${output_folder}/chromhmm/chromhmm_output/${chromatin_file_name}_segmentation.bed
	
	java -mx6000M  -jar /ChromHMM/ChromHMM.jar MakeBrowserFiles -n ${states}  ${output_folder}/chromhmm/chromhmm_output/${chromatin_file_name}_segmentation.bed ${chromatin_file_name}_ChromHMM_UMR_LMR_filt ${output_folder}/chromhmm/chromhmm_output/${chromatin_file_name}_ChromHMM_UMR_LMR_filt

	awk -v OFS="\t" '{print $1,$2,$3,$4,0,".",$2,$3,"0,0,0"}' ${output_folder}/${chromatin_file_name}_filtered_regions.bed|cat - ${output_folder}/chromhmm/chromhmm_output/${chromatin_file_name}_ChromHMM_UMR_LMR_filt_dense.bed |sort -k1,1 -k2,2n |tee ${output_folder}/chromhmm/chromhmm_output/${chromatin_file_name}_ChromHMM_repeat.bed |bedtools groupby -i - -g 1,4 -c 2,3,5,6,7,8,9 -o first,last,first,first,first,last,first |awk -v OFS="\t" '{print $1,$3,$4,$2,$5,$6,$7,$8,$9}' > ${output_folder}/chromhmm/chromhmm_output/${chromatin_file_name}_ChromHMM_segmentation.bed
	bgzip -f ${output_folder}/chromhmm/chromhmm_output/${chromatin_file_name}_ChromHMM_segmentation.bed && tabix -p bed -S 1 ${output_folder}/chromhmm/chromhmm_output/${chromatin_file_name}_ChromHMM_segmentation.bed.gz
	rm -r ${output_folder}/chromhmm/bed/
	rm -r ${output_folder}/chromhmm/chromhmm_binaries/
	rm  ${output_folder}/chromhmm/chromhmm_output/*temp.bed
fi