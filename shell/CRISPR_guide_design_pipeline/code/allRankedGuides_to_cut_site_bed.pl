#!/usr/bin/env perl

use warnings;

if (! $ARGV[0])
{
	print STDERR "\nCreate a genome browser file of expected cut sites of guides in allRankedGuides.tsv\n";
	print STDERR "USAGE: $0 allRankedGuides.tsv > allRankedGuides_cutsites.bed\n\n";
	exit;
}

$guides = $ARGV[0];

open(GOOD_GUIDES, "$guides") || die "Cannot open $guides for reading: $!";
while (<GOOD_GUIDES>)
{
	# Ensembl ID	Gene Symbol	Transcript_exon	Exon CDS range	Exon strand	gRNA genomic range	gRNA strand	Expected cutsite	Protospacer+PAM	RankedPicks	Fraction of protein upstream of cutsite	IntrinsicQualityScore	ConditionalQualityScore	Problem Flags	MIT specificity score	Moreno-Mateos-Score SVM score	Doench16/Fusi Score	Lindel-Score	Cutsite Conservation (phyloP)	Protein Feature Points (max 3)	Protein Features	Variants	Variant-penalty	VariableSitesLowercase	In other libraries?
	# A1bg	A1bg	XM_040730596.1.0_2	NW_024429204.1:23109026-23109331	+	NW_024429204.1:23109101-23109123	-	NW_024429204.1:23109106/23109107	CTACCGCTGCCGATACGGCGTGG	1	0.0976	0.3344	0.3344		99	48	59	79							

	chomp;
	
	if ($. > 1)
	{
		# To get all fields
		# @f = split /\t/, $_;
		
		# To get important fields
		my ($Ensembl_ID, $Gene_Symbol, $Transcript_exon, $Exon_CDS_range, $Exon_strand, $gRNA_genomic_range, $gRNA_strand, $Expected_cutsite, $Protospacer_PAM, $RankedPicks) = split /\t/, $_;

		# chr13:108218551/108218552
		if ($Expected_cutsite =~ /(\S+):(\d+)\/(\d+)/)
		{
			$chr = $1;
			$start = $2 - 1;
			$end = $3;
		}
		else
		{
			print STDERR "Cannot parse guide genome position: $Expected_cutsite\n";
			next;
		}
		print "$chr\t$start\t$end\t${Gene_Symbol}:${Transcript_exon}:$RankedPicks\t$RankedPicks\t$gRNA_strand\n";
	}
}