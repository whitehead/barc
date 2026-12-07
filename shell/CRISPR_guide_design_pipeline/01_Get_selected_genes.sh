#! /bin/bash

source ./Set_species_environment.sh

#########################################  END OF USER PARAMETERS  #########################################

echo Setting up project environment ....
cd $WORKING_DIR

mkdir 01_Get_selected_genes
mkdir 02_Get_highly_expressed_exons
mkdir 03_Pick_score_oligos

# Get GTF for all genes
echo Entering 1_Get_selected_genes ....
cd 01_Get_selected_genes
echo Getting GTF file ....
wget $GTF_SOURCE
echo Getting GFF3 file ....
wget $GFF3_SOURCE
gunzip $GFF3_FILE

# Get only CDS regions of complete GTF file
zmore $GTF_FILE | awk -F"\t" '$3 == "CDS" {print $0}' >| $GTF_NAME.CDS_only.gtf
gunzip $GTF_FILE

# Sort and index GTF so it's ready to view in IGV
SORTED_GTF=`echo $GTF_NAME_GTF | perl -pe 's/\.gtf/.sorted.gtf/'`
igvtools sort $GTF_NAME_GTF $SORTED_GTF
igvtools index $SORTED_GTF

# Add exon numbers if not present in GTF file
# Ensembl GTF files should contain them
# echo Adding exon numbers to each exon \(if original GFF/GTF files are missing them\) ....
# grep exon $GTF_NAME.CDS_only.gtf
# add_exon_number_to_GTF.pl $GTF_FILE.CDS_only.gtf | sort -k1,1 -k4,4n -k5,5n >| $GTF_FILE.CDS_only.wExon_nums.gtf
# mv -f $GTF_FILE.CDS_only.wExon_nums.gtf $GTF_FILE.CDS_only.gtf

# Get chr/contig sizes
# echo Getting chr size info from UCSC ....
# mysql --user=genome --host=genome-mysql.cse.ucsc.edu -A -e "select chrom, size from $UCSC_GENOME.chromInfo"  >| $UCSC_GENOME.genome
wget $GENOME_SEQUENCE_SOURCE
GENOME_SEQUENCE_FILE_GZ=`basename $GENOME_SEQUENCE_SOURCE`
gunzip $GENOME_SEQUENCE_FILE_GZ
GENOME_SEQUENCE_FILE=`echo $GENOME_SEQUENCE_FILE_GZ | perl -pe 's/\.gz//'`
# or get chr size info from genome fasta
echo Getting chr size info from genome fasta ....
infoseq -name -length -only -columns N -delimiter "\t" $GENOME_SEQUENCE_FILE >| $UCSC_GENOME.genome
# Index genome for IGV
samtools faidx $GENOME_SEQUENCE_FILE

# Widen each CDS exon 20nt on each side
slopBed -b 20 -i $GTF_NAME.CDS_only.gtf -g $UCSC_GENOME.genome >| $GTF_NAME.CDS_only.plus_20nt.gtf

# Add gene ID field to GTF file so we can filter on that to get desired genes
echo Getting gene IDs from GTF file .... 
cut -f9 $GTF_NAME.CDS_only.plus_20nt.gtf | perl -pe 's/ /\t/g' | awk -F"\t" '{print $2}' | perl -pe 's/\"//g; s/;//g' >| $GTF_NAME.CDS_only.plus_20nt.gene_IDs.txt
paste $GTF_NAME.CDS_only.plus_20nt.gtf $GTF_NAME.CDS_only.plus_20nt.gene_IDs.txt | sort -k10,10 >| $GTF_NAME.CDS_only.plus_20nt.etc.gtf

# Execute this command if you want to design guides for all genes 
# sort -u $GTF_NAME.CDS_only.plus_20nt.gene_IDs.txt >| $SELECTED_GENES_FILE

# Get only the genes that we want (or get all protein-coding genes) ==> $SELECTED_GENES_FILE
echo Getting number of selected genes ....
wc -l $SELECTED_GENES_FILE
# Make a note of this number [ex: 569]
echo Getting GTF rows for selected genes ....
join -t $'\t' -1 10 -2 1 $GTF_NAME.CDS_only.plus_20nt.etc.gtf $SELECTED_GENES_FILE | cut -f2-10 >| $GTF_NAME.CDS_only.plus_20nt.selected_genes.gtf

# Convert exon GTF to bed (which can be used as input, instead of a fasta file)
echo Converting exon GTF to bed ....
$CODE_DIR/gtf2bed.pl $GTF_NAME.CDS_only.plus_20nt.selected_genes.gtf CDS >| $GTF_NAME.CDS_only.plus_20nt.selected_genes.bed

# But these exons are redundant: collapse to unique exon coordinates
echo Collapsing exons to unique set ....
groupBy -i $GTF_NAME.CDS_only.plus_20nt.selected_genes.bed -g 1,2,3 -c 4,5,6 -o distinct,distinct,distinct >| $GTF_NAME.CDS_only.plus_20nt.selected_genes.unique.bed

# How many selected genes do we have?
echo Checking number of genes at the end ....
cut -f9 $GTF_NAME.CDS_only.plus_20nt.selected_genes.gtf | perl -pe 's/ /\t/g' | awk -F"\t" '{print $2}' | perl -pe 's/\"//g; s/;//g' | sort -u >| $GTF_NAME.CDS_only.plus_20nt.selected_genes_in_GTF.txt
wc -l $GTF_NAME.CDS_only.plus_20nt.selected_genes_in_GTF.txt
# Note this number [ex: 569]
# If genes have been dropped it can be because of exon overlap between two genes.
# One may need to determine how to proceed and whether some genes should manually be added back.

echo Step 1 is all done!
