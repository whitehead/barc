#! /bin/bash

#A wrapper to run selecting intergenic guides; similar to step 5

geneToTx=$1

if [ "$#" -ne 0 ]
then
 echo "Usage: ./09_Select_guides_intergenic"
 exit;
fi


#check if dir exists, or create one
if [ ! -d 09_Select_guides_intergenic ]
then
    mkdir 09_Select_guides_intergenic
fi

if [ ! -d 08_Map_guide_genome_intergenic ]
then
    echo "08_Map_guide_genome_intergenic directory does not exist"
    exit
fi

cd 09_Select_guides_intergenic


#create intergenic annotation
cat ../08_Map_guide_genome_intergenic/*tsv | awk -F '\t' '{print $2"\t"$2}' | uniq | grep -v Transcript >| intergenic_id.txt

#get tsv files into correct format
>&2 echo "Running parse_constExtCDS_Files.pl for each CRISPOR tsv output file ..."
for file in `ls ../08_Map_guide_genome_intergenic/*tsv`; 
do 
$CODE_DIR/parse_constExtCDS_Files.pl intergenic_id.txt $file
done

/bin/ls *guidesUnranked.tsv >| guidesUnrankedFiles.txt

#remove "intergenic" from 'gene' names
perl -p -i -e 's/intergenic_//g' *guidesUnranked.tsv


#run actual script
>&2 echo "Sending python2 jobs (one per CRISPOR tsv output file) to slurm cluster ..."
$CODE_DIR/makeGuideRankJobSubScript.py guidesUnrankedFiles.txt rankGuides.sh

bash rankGuides.sh

cd ..
