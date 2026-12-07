#!/bin/bash

source ./Set_species_environment.sh

#########################################  END OF USER PARAMETERS  #########################################

basedir=`pwd`
# The two shell variables below have been set in "Set_species_environment.sh".
# ensflag=$1
# orgcode=$2
wd=${basedir}/08_Map_guide_genome_intergenic
scoredir=${basedir}/07_Design_negative_controls
codedir=${basedir}/code
target=${wd}/temporary


# Create working and output directories, if needed.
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
ln -s ${scoredir}/intergenic_bed_chunks/*tsv .
rm -f *.offs*
/bin/ls *.tsv | perl -pe 's/@//' >| tmp
grep -v "all_pieces" tmp | grep -v "header" >| guideFiles.txt

# Convert CRISPOR outputs to genome coordinates.
cat ${scoredir}/intergenic_bed_chunks/*.bed >| tmp2
awk '{OFS="\t"}{print $1,$2,$3,$4,"0","+"}' tmp2 >| intergenic.bed
# Create "-mapped.tsv" files
${codedir}/crisporOutputsToGenomicCoordsV11.py guideFiles.txt intergenic.bed ${ensflag} ${orgcode}

/bin/ls *-mapped.tsv >| guideMappedFiles.txt
${codedir}/makeGuideBedFilesV3.py guideMappedFiles.txt 1

# Sort output.
bedtools sort -i gRNAranges.bed >| gRNAranges.sorted.bed
bedtools sort -i gRNAcutsites4bpWindow.bed >| gRNAcutsites4bpWindow.sorted.bed

# Clean up leading or trailing underscores in transcript IDs (not always needed).
sed -i 's/\<_//g; s/_\>//g' *-mapped.tsv 
mv -f *-mapped.tsv ${target}

# Clean up links.
rm -f *.tsv
mv -f ${target}/*.tsv ${wd}
rm -rf ${target}
rm -f tmp*
