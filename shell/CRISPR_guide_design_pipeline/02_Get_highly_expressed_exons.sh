#! /bin/bash

# Get most highly expressed exons (as defined by exons included in the greatest number of transcript models)
#   from the user-selected set of genes, as we'll want to design guides to target these exons.

source ./Set_species_environment.sh

#########################################  END OF USER PARAMETERS  #########################################


echo Entering 02_Get_highly_expressed_exons ....
cd $WORKING_DIR/02_Get_highly_expressed_exons

# Create these fields: gene.ID chr     exon.start      exon.end        strand  transcript.list num.transcripts.this.exon       num.transcripts.this.gene       fraction.transcripts.this.exon
echo Ranking genes by constitutive level ....
$RANK_GENES_CMD ../01_Get_selected_genes/$GTF_NAME.CDS_only.plus_20nt.selected_genes.gtf >| $GTF_NAME.CDS_only.plus_20nt.selected_genes.rank_exons_by_constitutive_level.txt

# Make BED file of *constitutive* exons
# echo Making bed file of exons with most constitutive level ....
awk -F "\t" '$9 == 1 {print $2"\t"$3-1"\t"$4"\t"$6"\t" $4-$3-39 "\t" $5 "\t" $1}' $GTF_NAME.CDS_only.plus_20nt.selected_genes.rank_exons_by_constitutive_level.txt | sort -k1,1 -k2,2n -k3,3n >| $GTF_NAME.CDS_only.plus_20nt.selected_genes.constitutive_exons.bed

# Make BED file of *most constitutive* exons (or 5 exons, whichever is greater)
$CODE_DIR/get_most_constitutive_exons.pl $GTF_NAME.CDS_only.plus_20nt.selected_genes.rank_exons_by_constitutive_level.txt 5 | grep -v transcript.list | awk -F "\t" '{print $2"\t"$3-1"\t"$4"\t"$6"\t" $4-$3-39 "\t" $5 "\t" $1}' | sort -k1,1 -k2,2n -k3,3n >| $GTF_NAME.CDS_only.plus_20nt.selected_genes.selected_exons.bed

# echo Counting most constitutive exons ....
wc -l $GTF_NAME.CDS_only.plus_20nt.selected_genes.selected_exons.bed
# How many exons do we have? (in case we care)
echo Counting genes with most constitutive exons \(that should match original number of genes\) ....
cut -f7 $GTF_NAME.CDS_only.plus_20nt.selected_genes.selected_exons.bed | sort -u | wc -l
# How many genes do we have?  Does this match with the expected number???

# Drop gene IDs from BED file (to produce correct format for CRISPOR)
echo Dropping gene IDs from BED file to produce correct format for CRISPOR ....
# Convert all strands to "+" so things work OK with Genya's code
cut -f1-5 $GTF_NAME.CDS_only.plus_20nt.selected_genes.selected_exons.bed | awk -F"\t" '{print $0 "\t+"}' >| $GTF_NAME.CDS_only.plus_20nt.selected_genes.selected_exons.for_CRISPOR.bed

echo Step 2 is all done!

