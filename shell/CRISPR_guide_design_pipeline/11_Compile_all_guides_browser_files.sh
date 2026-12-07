#!/bin/bash

source ./Set_species_environment.sh

#########################################  END OF USER PARAMETERS  #########################################


cd $WORKING_DIR

# Prepare for this step
if [ ! -d 11_Compile_all_guides_browser_files ]
then
    echo Creating new directory: 11_Compile_all_guides_browser_files
    mkdir 11_Compile_all_guides_browser_files
fi
cd 11_Compile_all_guides_browser_files

# Link to gene guides, random guides, and intergenic guides

# Get genome
# cp $GENOME_SEQUENCE_SOURCE $UCSC_GENOME.fa

# Get gene guides
cp -f ../06_CollateGuides/allRankedGuides.tsv .

# Get gene guides summary
cp -f ../06_CollateGuides/genesRankedByGuideQuality.tsv .

# Get random guides
cp -f ../07_Design_negative_controls/random_23mers.NGG.goodGC.n3.l20.unmapped.txt randomUnmappedGuides.txt

# Get intergenic guides
cp -f ../10_Collate_guides_intergenic/allRankedGuides.tsv allRankedGuides.intergenic.tsv

# Get intergenic regions
cp -f ../07_Design_negative_controls/*.intergenic.for_CRISPOR.bed Intergenic_regions.bed

# Get exons BED files
cp -f ../02_Get_highly_expressed_exons/*for_CRISPOR.bed Most_expressed_exons.bed

# Get CDS gtf file
cp -f ../01_Get_selected_genes/*.CDS_only.gtf All_CDS_regions.gtf
rn -f All_CDS_regions.gtf
sort -k1,1 -k4,4n -k5,5n All_CDS_regions.gtf >| All_CDS_regions.sorted.gtf
igvtools index All_CDS_regions.sorted.gtf

# Make guide BED file
$CODE_DIR/allRankedGuides_to_bed.pl allRankedGuides.tsv >| allRankedGuides.bed
# Make intergenic BED file
$CODE_DIR/allRankedGuides_to_bed.pl allRankedGuides.intergenic.tsv >| allRankedGuides.intergenic.bed

# Make BED file of expected cut sites
$CODE_DIR/allRankedGuides_to_cut_site_bed.pl allRankedGuides.tsv >| allRankedGuides_cutsites.bed
# Make BED file of expected cut sites in intergenic guides
$CODE_DIR/allRankedGuides_to_cut_site_bed.pl allRankedGuides.intergenic.tsv >| allRankedGuides.intergenic_cutsites.bed
