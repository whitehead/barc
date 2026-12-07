#! /bin/bash

# A wrapper to run Step 10, collate intergenic guides 

if [ "$#" -ne 0 ]
then
 echo "Usage: ./10_Collate_guides_intergenic.sh"
 exit
fi

#prepare for next step
if [ ! -d 10_Collate_guides_intergenic ]
then
    mkdir 10_Collate_guides_intergenic
fi

if [ ! -d 09_Select_guides_intergenic ]
then
    echo "09_Select_guides_intergenic directory does not exist."
    exit
fi

cd 10_Collate_guides_intergenic


#move output to folder of next step
mv -f ../09_Select_guides_intergenic/*guidesRanked.tsv .


/bin/ls *guidesRanked.tsv >| geneGuideFiles.txt

#check if geneGuideFiles is empty
if [ ! -s geneGuideFiles.txt ]
then
 echo "geneGuideFiles file is empty";
 exit;
fi


$CODE_DIR/rankGenesByGuideQuality.py geneGuideFiles.txt

cd ..
