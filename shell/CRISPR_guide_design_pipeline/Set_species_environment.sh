# 01
export WORKING_DIR="/path/to/working/directory/for/my/guide/design/ELEPHANT"
export GTF_SOURCE="https://ftp.ensembl.org/pub/release-112/gtf/loxodonta_africana/Loxodonta_africana.loxAfr3.112.gtf.gz"
export GFF3_SOURCE="https://ftp.ensembl.org/pub/release-112/gff3/loxodonta_africana/Loxodonta_africana.loxAfr3.112.gff3.gz"
export GFF3_FILE=`basename $GFF3_SOURCE`
export UCSC_GENOME="Loxafr3.0"
# This file should be in $WORKING_DIR
export SELECTED_GENES_FILE="$WORKING_DIR/Elephant_selected_genes.txt"
export GTF_FILE=`basename $GTF_SOURCE`
export GTF_NAME=`echo $GTF_FILE | perl -pe 's/\.gtf\.gz//'`
export GTF_NAME_GTF=`echo $GTF_FILE | perl -pe 's/\.gz//'`
export GFF3_NAME_GFF3=`echo $GFF3_FILE | perl -pe 's/\.gz//'`

# 02
export RANK_GENES_CMD="/path/to/my/code/directory/rank_exons_by_constitutive_level.sh"
export CODE_DIR="/path/to/my/code/directory"

# 03
export CRISPOR_GENOMES="/path/to/CRISPOR/crisporWebsite/genomes"
export GENOME_SEQUENCE_SOURCE="https://ftp.ensembl.org/pub/release-112/fasta/loxodonta_africana/dna/Loxodonta_africana.loxAfr3.dna.toplevel.fa.gz"
export GENOME_COMMON_NAME="Elephant"
export GTF_FILE=`basename $GTF_SOURCE`
export GTF_FILE_UNZIPPED=`echo $GTF_FILE | perl -pe 's/\.gz//'`
export GENOME_FILE=`basename $GENOME_SEQUENCE_SOURCE`
export GENOME_FILE_UNZIPPED=`echo $GENOME_FILE | perl -pe 's/\.gz//'`
export GENOME_DESCRIPTION="Loxafr3.0|Loxodonta africana|elephant|Mar 2010"

# 04
export ensflag=1
export organism=$GENOME_COMMON_NAME
# Prefix of all gene IDs
export orgcode="ENSLAFG"

# 09
export geneToTx="$UCSC_GENOME.geneToTx.txt"

# 07
# This guide length is before adding "GG" at the end
export GUIDE_LENGTH=21
export STARTING_NUMBER_RANDOM_GUIDES=10000
export SHORTEST_INTERGENIC=5000
export INTERGENIC_MIDDLE_HALF=1000
export GTF_FILEBASE=`echo $GTF_FILE | perl -pe 's/\.gtf//'`
