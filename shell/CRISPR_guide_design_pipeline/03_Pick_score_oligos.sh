#! /bin/bash

source ./Set_species_environment.sh

#########################################  END OF USER PARAMETERS  #########################################

# Make new genome directory
echo Going to CRISPOR genomes directory ....
cd $CRISPOR_GENOMES
mkdir $UCSC_GENOME
cd $UCSC_GENOME

###
###
### !!! Creating a new genome only needs to be done once!  If the genome is already present, skip down to split big BED file into smaller pieces
###
###

# Get genome from Ensembl 103
echo Downloading genome sequence ....
wget $GENOME_SEQUENCE_SOURCE
gunzip $GENOME_FILE
mv $GENOME_FILE_UNZIPPED $UCSC_GENOME.fa

# Index genome for bwa -- !!! NOT NEEDED: This is executed by the 'crisporAddGenome' command below
# echo Indexing genome sequence with BWA .... 
# sbatch --partition=20 --job-name=bwa --mem=32G --wrap "bwa index -a bwtsw $UCSC_GENOME.fa"
# Can continue going while above job is running
# Get chr sizes
echo Making 2bit and sizes files for genome ....
faToTwoBit $UCSC_GENOME.fa $UCSC_GENOME.2bit
twoBitInfo $UCSC_GENOME.2bit $UCSC_GENOME.sizes

# Make genePred-format file of genes
echo Converting GTF format to genePred
gtfToGenePred $WORKING_DIR/01_Get_selected_genes/$GTF_NAME.CDS_only.gtf $CRISPOR_GENOMES/$UCSC_GENOME/$UCSC_GENOME.genePred

###########  Create genome for CRISPOR.  Needs to be done just once !!!!  ###########

# Or bypass all of these steps and download the CRISPOR genome files from http://crispor.gi.ucsc.edu/genomes/

echo Make segments file for CRISPOR genome, which is hard to get right the first time ...
# Why does this not work (with genome description as a variable)?
# /nfs/BaRC_Public/CRISPOR/crisporWebsite/tools/crisporAddGenome fasta $CRISPOR_GENOMES/$UCSC_GENOME/$UCSC_GENOME.fa --desc='$GENOME_DESCRIPTION' --gff=$WORKING_DIR/01_Get_selected_genes/$GFF3_NAME_GFF3
# Instead we need to add 4 fields of the genome description by hand
# Note that crisporAddGenome is python3, whereas the old crisprAddGenome (note the missing 'o') was python2
PATH="$PATH:$CODE_DIR"
/nfs/BaRC_Public/CRISPOR/crisporWebsite/tools/crisporAddGenome fasta $CRISPOR_GENOMES/$UCSC_GENOME/$UCSC_GENOME.fa --desc="Loxafr3.0|Loxodonta africana|elephant|Mar 2010" --gff=$WORKING_DIR/01_Get_selected_genes/$GFF3_NAME_GFF3
# Note that this takes a while

# Run these commands (interactively) on an Ubuntu 18 mode (with python2)
# Log on to an Ubuntu 18 mode (with python2) and go to working directory
srun -p 18 --pty bash -i
source ./Set_species_environment.sh
cp $UCSC_GENOME.genePred /tmp/$UCSC_GENOME/$UCSC_GENOME.gp
cp $UCSC_GENOME.sizes /tmp/$UCSC_GENOME/$UCSC_GENOME.sizes
cat /tmp/$UCSC_GENOME/$UCSC_GENOME.gp | awk 'BEGIN {FS=OFS="\t";} // { gsub(" " , "_", $1); gsub(" ", "_", $12); print }' | genePredToBed stdin stdout | bedToExons stdin stdout | sort -u | bedSort stdin stdout | $CODE_DIR/bedOverlapMerge /dev/stdin /dev/stdout | $CODE_DIR/bedBetween stdin /dev/stdout -a -s /tmp/$UCSC_GENOME/$UCSC_GENOME.sizes | bedSort stdin /tmp/$UCSC_GENOME/$UCSC_GENOME.segments.bed
mv /tmp/$UCSC_GENOME/$UCSC_GENOME.segments.bed $CRISPOR_GENOMES/$UCSC_GENOME/.

# These below two commands are only needed if GFF file features start with "rna-" or "gene-"
# perl -pe 's/rna-//g; s/gene-//g' ROS_Cfam_1.0.segments.bed > ROS_Cfam_1.0.segments..bed
# mv ROS_Cfam_1.0.segments..bed ROS_Cfam_1.0.segments.bed

# Exit from Ubuntu 18 mode
exit


# Go to the working directory for CRISPR guide design from a specific genome
cd /PATH/TO/THIS/DIRECTORY/GENERIC_GENOME	# Needs to be modified by user
source ./Set_species_environment.sh
echo Going into 03_Pick_score_oligos directory ....
cd $WORKING_DIR/03_Pick_score_oligos

# To be able to parallelize, split big BED file into smaller pieces
echo Splitting big BED file into pieces of 1000 lines each .... 
mkdir bed_chunks
cd bed_chunks
split -l 1000 -a 3 -d $WORKING_DIR/02_Get_highly_expressed_exons/$GTF_NAME.CDS_only.plus_20nt.selected_genes.selected_exons.for_CRISPOR.bed $GTF_NAME.exons_bed_
rename 's/$/\.bed/' *

# CRISPOR guide design command: run all exon BED files
echo Sending lots of CRISPOR jobs to the slurm cluster ....

# Set up virtual environment to run CRISPOR
. /nfs/BaRC_Public/conda/start_barc_conda
conda activate CRISPOR52
mkdir offs
for bed in *.bed
do
	sample=`basename $bed | perl -pe 's/.+exons_bed_//; s/\.bed//'`
	echo "Processing $sample (into $GENOME_COMMON_NAME.$sample.tsv -o $GENOME_COMMON_NAME.$sample.offs.tsv)..."
	sbatch --partition=20 --job-name=cr_${sample} --mem=16G --wrap "/nfs/BaRC_Public/CRISPOR/crisporWebsite/crispor.py $UCSC_GENOME $bed $GENOME_COMMON_NAME.$sample.tsv -o offs/$GENOME_COMMON_NAME.$sample.offs.tsv"
done
# Exit from virtual environment
conda deactivate

# Remove "transcript:" from CRISPOR output files (but is this necessary?)
echo Removing \"transcript\" from CRISPOR output files ....
cd $WORKING_DIR/03_Pick_score_oligos/bed_chunks
for i in `/bin/ls $GENOME_COMMON_NAME.???.tsv`
do
	filenum=`basename $i | perl -pe 's/$GENOME_COMMON_NAME\.(\d\d\d)\.tsv/$1/'`
	echo $i $filenum
	perl -pe 's/transcript://g' $i > $GENOME_COMMON_NAME.$filenum.final.tsv
done

# Merge these pieces
echo Merging all CRISPOR output files to create one big file ....
head -1 $GENOME_COMMON_NAME.000.tsv > $GENOME_COMMON_NAME.header.tsv
cat $GENOME_COMMON_NAME.???.tsv | grep -v seqId >| $GENOME_COMMON_NAME.all_guides.no-header.tsv
cat $GENOME_COMMON_NAME.header.tsv $GENOME_COMMON_NAME.all_guides.no-header.tsv >| $GENOME_COMMON_NAME.all_guides.tsv
cp $GENOME_COMMON_NAME.all_guides.tsv ../$GENOME_COMMON_NAME.all_guides.tsv

echo Step 3 is all done!
