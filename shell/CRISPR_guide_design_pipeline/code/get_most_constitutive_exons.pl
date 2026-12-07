#!/usr/bin/env perl

##################################################################
#
# Copyright(c) 2024 Whitehead Institute for Biomedical Research.
#              All Rights Reserved
#
# Author: George Bell
#
# Given output from rank_exons_by_constitutive_level.sh
#   with these fields:
#     gene.ID	
#     chr	
#     exon.start	
#     exon.end	
#     strand	
#     transcript.list	
#     num.transcripts.this.exon	
#     num.transcripts.this.gene	
#     fraction.transcripts.this.exon
#   print exons with highest constitutive level (fraction.transcripts.this.exon)
#     or print 5 exons, whichever is larger
#
# Version 1.0: 6 May 2024
# Version 1.2: 23 August 2024 -- Skip first line of input file
#
##################################################################


use warnings;
$exon_levels = $ARGV[0];
# What's the minimum number of exons to keep?
$MIN_NUMBER_OF_EXONS = $ARGV[1];

if (! $ARGV[0])
{
	print STDERR "\nPrint exons with highest constitutive level (9) or min_num_exons (ex: 5) exons, whichever is larger\n";
	print STDERR "USAGE: $0 rank_exons_by_constitutive_level.out.txt min_num_exons > Selected_exons.txt\n\n";
	exit;
}

# Get the highest constitutive level for each gene
# Input file is sorted by constitutive level
open (EXON_LEVELS, "$exon_levels") || die "Cannot open $exon_levels for reading: $!";
while (<EXON_LEVELS>)
{
	chomp;
	@f = split /\t/, $_;
	$geneID = $f[0];
	$fraction_transcripts_this_exon = $f[8];
	
	if (! $geneToMostConstLevel{$geneID})
	{
		$geneToMostConstLevel{$geneID} = $fraction_transcripts_this_exon;
	}
}
close(EXON_LEVELS);

# For each gene, get the exons with the highest constitutive level or the min number of exons, whichever is higher
open (EXON_LEVELS, "$exon_levels") || die "Cannot open $exon_levels for reading: $!";
while (<EXON_LEVELS>)
{
	if ($. > 1)	# Skip the first line [GB -- 23 Aug 2024]
	{
		chomp;
		@f = split /\t/, $_;
		$geneID = $f[0];
		$fraction_transcripts_this_exon = $f[8];
		if ($fraction_transcripts_this_exon == $geneToMostConstLevel{$geneID})
		{
			print "$_\n";
			$numPrinted{$geneID}++;
		} elsif ($numPrinted{$geneID} < $MIN_NUMBER_OF_EXONS)
		{
			print "$_\n";
			$numPrinted{$geneID}++;	
		}
	}
}