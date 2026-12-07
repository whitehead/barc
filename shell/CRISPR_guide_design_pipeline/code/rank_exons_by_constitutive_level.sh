#!/bin/bash

#################################################################################
#
# Count the fraction of transcripts that include each exon
#   using bedtools and Linux tools
#
# Author: George W Bell
#         Bioinformatics and Research Computing
#         barc@wi.mit.edu
#
# Version 1.0 -- 3 May 2021
# Version 1.1 -- 17 Nov 2021 -- Change method to get gene ID, transcript ID, and exon number as separate fields
#
# Note: In shell scripts, no spaces allowed before or after "="
#
#################################################################################

# If 1, delete the six temporary files
export DELETE_TEMP_FILES=1

if [[ $# -eq 0 ]]
	then
		thisScript=$0	# Get the name and path of this script
		printf "\nCount the fraction of transcripts that include each exon.\n" >&2 
		printf "USAGE: $thisScript gtfFile > out\n\n" >&2 
		exit
	fi

gtf=$1

# Get just exons
echo Extracting exons from GTF ... >&2 
# awk -F"\t" '$3 == "exon" {print $0}' $gtf > $gtf.1.temp.txt
awk -F"\t" '$3 == "CDS" {print $0}' $gtf > $gtf.1.temp.txt

# Get gene ID, transcript ID, and exon number as separate fields
echo Creating separate fields with gene ID, transcript ID, and exon ID ... >&2 
# Problem: If transcript comes before gene, this doesn't work
# perl -pe 's/ /\t/g' $gtf.1.temp.txt | cut -f1-8,$GENE_ID_FIELD,$TRANSCRIPT_ID_FIELD,$EXON_NUM_FIELD | perl -pe 's/\"//g; s/;//g' >| $gtf.2a.temp.txt
# perl -pe 's/ /\t/g' $gtf.1.temp.txt | cut -f1-8,$GENE_ID_FIELD,$TRANSCRIPT_ID_FIELD,$EXON_NUM_FIELD | perl -pe 's/\"//g; s/;//g' | perl -pe 's/\t(\d+)$/_exon_$1/' >| $gtf.2b.temp.txt
cut -f1-8 $gtf.1.temp.txt | perl -pe 's/\"//g; s/;//g' >| $gtf.2a.temp.txt
cut -f9 $gtf.1.temp.txt | perl -pe 's/.*gene_id (\S+) .+/$1/' | perl -pe 's/\"//g; s/;//g' >| $gtf.2b.temp.txt
cut -f9 $gtf.1.temp.txt | perl -pe 's/.*transcript_id (\S+).*/$1/' | perl -pe 's/\"//g; s/;//g' >| $gtf.2c.temp.txt
cut -f9 $gtf.1.temp.txt | perl -pe 's/.*exon_number (\S+).*/$1/' | perl -pe 's/\"//g; s/;//g' >| $gtf.2d.temp.txt
paste $gtf.2?.temp.txt | perl -pe 's/\t(\d+)$/_exon_$1/' >| $gtf.2.temp.txt

# Get number of transcripts per gene
echo Getting the number of transcripts per gene ... >&2 
cut -f9,10 $gtf.2.temp.txt | perl -pe 's/_exon_.+//' | sort -u | sort -k1,1 | groupBy -g 1 -c 2 -o count >| $gtf.3.temp.txt

# Get counts for identical exons
echo Getting the number of transcripts that contain each exon ... >&2 
sort -t$'\t' -k1,1 -k4,4 -k5,5 -k7,7 -k9,9 $gtf.2.temp.txt | groupBy -g 1,4,5,7 -c 9,10,9 -o distinct,collapse,count >| $gtf.4.temp.txt

# Merge exon counts with transcripts per gene
echo Merging exon counts with transcripts per gene ... >&2 
sort -t$'\t' -k1,1 $gtf.3.temp.txt >| $gtf.3.temp.sorted.txt
mv -f $gtf.3.temp.sorted.txt $gtf.3.temp.txt
sort -t$'\t' -k5,5 -k6,6 -k7,7 -k8,8 $gtf.4.temp.txt >| $gtf.4.temp.sorted.txt
mv -f $gtf.4.temp.sorted.txt $gtf.4.temp.txt

join -t $'\t' -1 5 -2 1 $gtf.4.temp.txt $gtf.3.temp.txt | awk -F"\t" 'BEGIN {OFS="\t"}{print $0, $7/$8}' >| $gtf.5.temp.txt

# Sort genes by most prevalent exons
echo Sorting genes by the most prevalent exons ... >&2 
sort -t$'\t' -k5,5 -k7,7nr -k1,1 -k2,2n -k3,3n $gtf.5.temp.txt >| $gtf.6.temp.txt

# Printing to STDOUT, adding header
# Use _0_gene.ID so it ends up alphabetically as the first field
echo -e '_0_gene.ID\tchr\texon.start\texon.end\tstrand\ttranscript.list\tnum.transcripts.this.exon\tnum.transcripts.this.gene\tfraction.transcripts.this.exon'
cat $gtf.6.temp.txt

if [ $DELETE_TEMP_FILES == 1 ] 
	then
		echo Deleting temporary files ... >&2
		rm -f *temp.txt
	fi

echo All done! >&2 
