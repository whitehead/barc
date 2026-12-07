#!/bin/bash

source ./Set_species_environment.sh

#########################################  END OF USER PARAMETERS  #########################################

basedir=`pwd`
# The two shell variables below have been set in "Set_species_environment.sh".
# ensflag=$1
# orgcode=$2
wd=${basedir}/04_Map_guide_genome
scoredir=${basedir}/03_Pick_score_oligos
codedir=$CODE_DIR
target=${wd}/temporary

# Create working/output directories, if needed.
if [ ! -d ${wd} ] 
then
    mkdir ${wd}
fi

if [ ! -d ${target} ] 
then
    mkdir ${target}
fi

# Confirm working directory.
cd ${wd}

# Link tsv files to wd and get listing.
ln -s ${scoredir}/bed_chunks/$GENOME_COMMON_NAME.???.tsv .
rm -f *.offs*
/bin/ls $GENOME_COMMON_NAME.???.tsv | perl -pe 's/@//' >| guideFiles.txt

# Convert CRISPOR outputs to genome coordinates.
cat ${scoredir}/bed_chunks/*.bed >| exons_sel_genes.bed

if [ ${ensflag} -eq 0 ] # Add dummy organism tag.
then   
sed -i "s/XM_/${orgcode}XM_/g" exons_sel_genes.bed
sed -i "s/NM_/${orgcode}NM_/g" exons_sel_genes.bed
sed -i "s/id-LOC/${orgcode}IDLOC_/g" exons_sel_genes.bed
sed -i "s/ACI67_gp/${orgcode}ACIGP_/g" exons_sel_genes.bed
fi

printf "\nIterating through files in guideFiles.txt ...\n"
${codedir}/crisporOutputsToGenomicCoordsV11.py guideFiles.txt exons_sel_genes.bed ${ensflag} ${orgcode}

if [ ${ensflag} -eq 0 ] # Remove dummy organism tag.
then   
sed -i "s/${orgcode}//g" *-mapped.tsv
fi

/bin/ls *-mapped.tsv >| guideMappedFiles.txt
printf "\nIterating through files in guideMappedFiles.txt ...\n"
${codedir}/makeGuideBedFilesV3.py guideMappedFiles.txt 1

# Sort output.
bedtools sort -i gRNAranges.bed >| gRNAranges.sorted.bed
bedtools sort -i gRNAcutsites4bpWindow.bed >| gRNAcutsites4bpWindow.sorted.bed

# Clean up leading or trailing underscores in transcript IDs (not always needed).
sed -i 's/IDLOC_/id-LOC/g' *-mapped.tsv
sed -i 's/ACIGP_/ACI67_gp/g' *-mapped.tsv 
sed -i 's/\<_//g; s/_\>//g' *-mapped.tsv
mv -f *-mapped.tsv ${target}

# Clean up links.
rm -f *.tsv
mv -f ${target}/*.tsv ${wd}
rm -rf ${target}

exit
