#! /bin/bash

#A wrapper to run Step 5, formally Step 9, of selecting guides for each gene.

geneToTx=$1

if [ "$#" -ne 1 ]
then
 echo "Usage: ./05_SelectGuides.sh <geneToTx File (full path)>"
 echo "geneToTx file can be downloaded from Ensembl/BioMart for most species and then parsed using gtf_to_5UTR_CDS_3UTR_lengths.pl"
 echo "geneToTx file is a two column tab-delimited file <geneName>\t<transcriptName>"
 exit;
fi

# Generate annotation file
# $CODE_DIR/code/gtf_to_annotations.pl <organism.gtf>  > <geneToTx.txt>
$CODE_DIR/gtf_to_annotations.pl 01_Get_selected_genes/$GTF_FILE_UNZIPPED >| $UCSC_GENOME.annotations.txt
awk -F"\t" '{print $8 "\t" $1}' $UCSC_GENOME.annotations.txt >| $geneToTx
# Run the actual step after generating annotation file
 
#check if gene/Tx annotation file exists
if [ ! -e $geneToTx ]
then
 echo "$geneToTx file does not exist";
 exit;
fi

#check if dir exists, or create one
if [ ! -d 05_SelectGuides ]
then
    mkdir 05_SelectGuides
fi

cd 05_SelectGuides

#run Perl script to get into the format needed for ranking guides
for file in `ls ../04_Map_guide_genome/*mapped.tsv`
do 
$CODE_DIR/parse_constExtCDS_Files.pl $geneToTx $file
done

/bin/ls *-guidesUnranked.tsv >| guidesUnrankedFiles.txt

# Need to update to change LSF to slurm [May 2024]
$CODE_DIR/makeGuideRankJobSubScript.py guidesUnrankedFiles.txt rankGuides.sh

printf "\nSending lots of rankGuides-v3.py jobs to the LSF cluster ...\n"
bash rankGuides.sh

cd ..

