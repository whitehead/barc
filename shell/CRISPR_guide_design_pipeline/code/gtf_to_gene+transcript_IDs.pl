#! /usr/bin/env perl
use warnings;

#######################################################################
#
# Copyright(c) 2018-2021 Whitehead Institute for Biomedical Research.
#              All Rights Reserved
#
# Get matching gene IDs and transcript IDs from a GTF file
# Adapted from gtf_to_5UTR_CDS_3UTR_lengths.pl (Get CDS and UTR lengths from a GTF file.)
# 14 December 2021
#
# George Bell, BaRC
#
#######################################################################

if (! $ARGV[0])
{
	print STDERR "\nGet matching gene IDs and transcript IDs from a GTF file.\n";
	print STDERR "USAGE: $0 genes.gtf > Gene_and_transcript_IDs.txt\n\n";
	exit;
}

open (GTF, $ARGV[0]);
while (<GTF>)
{
	chomp;
	
	@f = split /\t/, $_;
	
	$featureDescription = $f[8];
	
	if ($featureDescription =~ /gene_id (\S+)/)
	{
		$geneID = $1;
		$geneID =~ s/\"//g;
		$geneID =~ s/;$//g; 
	}

	if ($featureDescription =~ /transcript_id (\S+)/)
	{
		$transcriptID = $1;
		$transcriptID =~ s/\"//g;
		$transcriptID =~ s/;$//g; 
	}

	if ($f[2] eq "five_prime_utr")
	{
		$transcript2gene{$transcriptID} = $geneID;
	}
	elsif ($f[2] eq "CDS")
	{
		$transcript2gene{$transcriptID} = $geneID;
	}
	elsif ($f[2] eq "three_prime_utr")
	{
		$transcript2gene{$transcriptID} = $geneID;
	}
}

print "Gene ID\tTranscript ID\n";
foreach $transcriptID (keys %transcript2gene)
{
	print "$transcript2gene{$transcriptID}\t$transcriptID\n";
}
