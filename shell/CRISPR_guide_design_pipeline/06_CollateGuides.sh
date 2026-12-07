#! /bin/bash

#A wrapper to run Step 6, formally Step 10, of selecting guides for each gene.

if [ "$#" -ne 0 ]
then
 echo "Usage: ./06_CollateGuides.sh"
 exit
fi

#prepare for next step
if [ ! -d 06_CollateGuides ]
then
    mkdir 06_CollateGuides
fi

if [ ! -d 05_SelectGuides ]
then
    echo "05_SelectGuides directory does not exist."
    exit
fi

cd 06_CollateGuides


#move output to folder of next step
ln -s ../05_SelectGuides/*guidesRanked.tsv .

/bin/ls *guidesRanked.tsv > geneGuideFiles.txt
 
#check if geneGuideFiles is empty
if [ ! -s geneGuideFiles.txt ]
then
 echo "geneGuideFiles file is empty";
 exit;
fi


$CODE_DIR/rankGenesByGuideQuality.py geneGuideFiles.txt

cd ..
