#! /bin/bash

source ./Set_species_environment.sh

#########################################  END OF USER PARAMETERS  #########################################

cd $WORKING_DIR

# Prepare for this step
if [ ! -d 07_Design_negative_controls ]
then
    echo Creating new directory: 07_Design_negative_controls
    mkdir 07_Design_negative_controls
fi
cd 07_Design_negative_controls


#########################################  DESIGN RANDOM CONTROLS  #########################################

# Get percent GC across whole genome
infoseq -name -length -pgc -only -columns N -delimiter "\t" ../01_Get_selected_genes/$GENOME_FILE_UNZIPPED > $UCSC_GENOME.infoseq.txt
GENOME_FRACTION_GC=`$CODE_DIR/get_percent_GC.R $UCSC_GENOME.infoseq.txt / 100`

# Make random oligos (21 nt) with %GC
echo Creating $STARTING_NUMBER_RANDOM_GUIDES random guides of length $GUIDE_LENGTH ....
${CODE_DIR}/generate_random_DNA.R $GUIDE_LENGTH $STARTING_NUMBER_RANDOM_GUIDES >| random_21mers.pcGC.txt

# Get those random oligos with %GC range close to that of genome (+/- 5%)
export MIN_GC=`echo $GENOME_FRACTION_GC - 0.05 | bc`
export MAX_GC=`echo $GENOME_FRACTION_GC + 0.05 | bc`
echo Get random oligos with %GC between $MIN_GC and $MAX_GC .... 
awk -v  MIN_GC="$MIN_GC" -v MAX_GC="$MAX_GC" '{ if($2>=MIN_GC && $2 <=MAX_GC) print ">" $1 "GG\n" $1 "GG" }' random_21mers.pcGC.txt | grep -v TTTT >| random_23mers.NGG.goodGC.fa

# Map to genome, allowing up to 3 mismatches
# Prepare bowtie genome
ln -s $CRISPOR_GENOMES/$UCSC_GENOME/$UCSC_GENOME.fa
mkdir bowtie
sbatch --partition=20 --job-name=bowtie-b --mem=16G --wrap "bowtie-build $UCSC_GENOME.fa bowtie/$UCSC_GENOME"

# Do actual mapping
echo Mapping 23mer random oligos of correct GC range to $UCSC_GENOME genome ...
sbatch --partition=20 --job-name=bowtie --mem=16G --wrap "bowtie -f -n 3 -l 20 -y --sam bowtie/$UCSC_GENOME random_23mers.NGG.goodGC.fa random_23mers.NGG.goodGC.n3.l20.sam"

# Convert to BAM
samtools view -bS random_23mers.NGG.goodGC.n3.l20.sam >| random_23mers.NGG.goodGC.n3.l20.bam
# Extract unmapped reads and filter out unmapped sequences with TTTT
# Might as well remove those with AAAA too
samtools view -f 4 random_23mers.NGG.goodGC.n3.l20.bam | cut -f1 | grep -v TTTT | grep -v AAAA >| random_23mers.NGG.goodGC.n3.l20.unmapped.txt
# How many do we have?
wc -l random_23mers.NGG.goodGC.n3.l20.unmapped.txt


#########################################  DESIGN INTERGENIC CONTROLS  #########################################

# Overall method
#   Merge gene bodies
#   Get intergenic regions
[The following to perform in Excel ==> Canis_lupus_familiaris.CanFam3.1.103.intergenic.canonical.xlsx]
#   Remove intergenic regions shorter than 10kb
#   Rank each intergenic region by closeness to the center of their chr
#   Get 10 intergenic regions spaced by rank for each chr
#   For each intergenic region, select the middle +/- 5 kb

# Get all intergenic regions
# Get gene coordinates
ln -s ../01_Get_selected_genes/$GTF_NAME_GTF

awk -F"\t" '$3 == "gene" {print $0}' $GTF_NAME_GTF >| $GTF_FILEBASE.genes.gtf
bedtools sort -i $GTF_FILEBASE.genes.gtf | mergeBed -i - | sort -k1,1 -k2,2n >| $GTF_FILEBASE.genes.merged.bed

# Make genome file for bedtools
grep -v Length ../01_Get_selected_genes/$UCSC_GENOME.genome | sort -k1,1 >| $UCSC_GENOME.genome

complementBed -i $GTF_FILEBASE.genes.merged.bed -g $UCSC_GENOME.genome >| $GTF_FILEBASE.intergenic.bed
# Get just canonical chrs and not X
awk -F"\t" '$1 > 0 && $1 <= 38 {print $0}' $GTF_FILEBASE.intergenic.bed >| $GTF_FILEBASE.intergenic.canonical.bed
# Check that we have the right chrs
cut -f1 $GTF_FILEBASE.intergenic.canonical.bed | sort -u
wc -l $GTF_FILEBASE.intergenic.canonical.bed

# Get intergenic regions longer than SHORTEST_INTERGENIC
awk -F"\t" '{print $1 "\t" $2 "\t" $3 "\t" $3-$2}' $GTF_FILEBASE.intergenic.canonical.bed | awk -v SHORTEST_INTERGENIC=$SHORTEST_INTERGENIC -F"\t" '$4 >= SHORTEST_INTERGENIC {print $0}' | cut -f1-3 >| $GTF_FILEBASE.intergenic.canonical.long.bed
wc -l $GTF_FILEBASE.intergenic.canonical.long.bed 

# Get shortest distance from each intergenic region to chr end (left or right end)
# Get 10 regions that are the longest from their chr end
$CODE_DIR/shortest_distance_to_chr_end.pl $GTF_FILEBASE.intergenic.canonical.long.bed $UCSC_GENOME.genome | sort -k4,4nr >| $GTF_FILEBASE.intergenic.canonical.distToEnd.bed

# Get 10 intergenic regions (ranked by space to end) for each chr
# ex: chr1  25982922        26335396        25982922        1
$CODE_DIR/rank_BED_by_chr.pl $GTF_FILEBASE.intergenic.canonical.distToEnd.bed | awk '$5 <= 10 {print $0}' | awk -v UCSC_GENOME="$UCSC_GENOME" '$5 <= 10 {print $1"\t"$2"\t"$3"\t"UCSC_GENOME"_intergenic_"FNR}' >| $UCSC_GENOME.intergenic.top_10.bed

# Get middle INTERGENIC_MIDDLE_HALF * 2 nt of each intergenic region
awk -v IMH="$INTERGENIC_MIDDLE_HALF" -F"\t" '{print $1"\t"int(($2+$3)/2) - IMH"\t"int(($2+$3)/2) + IMH"\t"$4  }' $UCSC_GENOME.intergenic.top_10.bed >| $UCSC_GENOME.intergenic.for_CRISPOR.bed

# How many intergenic regions do we have?
NUM_INTERGENIC=`wc -l $UCSC_GENOME.intergenic.for_CRISPOR.bed`
echo We have $NUM_INTERGENIC intergenic regions to analyze by CRISPOR


#########################################  RUN CRISPOR ON INTERGENIC CONTROLS  #########################################

cd $WORKING_DIR/07_Design_negative_controls

# If big file is too slow
if [ ! -d intergenic_bed_chunks ]
then
    echo Creating new directory: intergenic_bed_chunks
    mkdir intergenic_bed_chunks
fi
cd intergenic_bed_chunks

split -l 20 -a 3 -d ../$UCSC_GENOME.intergenic.for_CRISPOR.bed $UCSC_GENOME.intergenic_
rename 's/$/\.bed/' *

. /nfs/BaRC_Public/conda/start_barc_conda
conda activate CRISPOR52
mkdir offs
for bed in *.bed
do
	sample=`basename $bed | perl -pe 's/$ENV{UCSC_GENOME}.intergenic_//; s/\.bed//'`
	echo "Processing $sample (into ${GENOME_COMMON_NAME}_intergenic.$sample.tsv -o ${GENOME_COMMON_NAME}_intergenic.$sample.offs.tsv)..."
	sbatch --partition=20 --job-name=cr_${sample} --mem=16G --wrap "/nfs/BaRC_Public/CRISPOR/crisporWebsite/crispor.py $UCSC_GENOME $bed ${GENOME_COMMON_NAME}_intergenic.$sample.tsv -o offs/${GENOME_COMMON_NAME}_intergenic.$sample.offs.tsv"
done
# Exit from virtual environment
conda deactivate


# Merge these pieces
cd $WORKING_DIR/07_Design_negative_controls/intergenic_bed_chunks
head -1 ${GENOME_COMMON_NAME}_intergenic.000.tsv > ../${GENOME_COMMON_NAME}_intergenic.header.tsv
cat ${GENOME_COMMON_NAME}_intergenic.???.tsv | grep -v seqId >| ../${GENOME_COMMON_NAME}_intergenic.no-header.tsv
cat ../${GENOME_COMMON_NAME}_intergenic.header.tsv ../${GENOME_COMMON_NAME}_intergenic.no-header.tsv >| ../${GENOME_COMMON_NAME}_intergenic.tsv


# !!! Drop "intergenic" guides that overlap exons.  This shouldn't happen!
grep -v exon ../${GENOME_COMMON_NAME}_intergenic.tsv >| ../${GENOME_COMMON_NAME}_truly_intergenic.tsv
mkdir OLD
mv ${GENOME_COMMON_NAME}_intergenic.???.tsv OLD/.
grep -v exon OLD/${GENOME_COMMON_NAME}_intergenic.???.tsv > ${GENOME_COMMON_NAME}_intergenic.000.tsv


# END
