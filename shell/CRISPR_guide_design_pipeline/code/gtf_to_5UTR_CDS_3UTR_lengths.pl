#! /usr/bin/env perl
use warnings;

#######################################################################
#
# Copyright(c) 2018-2019 Whitehead Institute for Biomedical Research.
#              All Rights Reserved
#
# Get CDS and UTR lengths from a GTF file.
#
# George Bell, BaRC
#
#######################################################################

if (! $ARGV[0])
{
	print STDERR "\nGet 5' UTR, CDS, and 3' UTR lengths from a GTF file.\n";
	print STDERR "USAGE: $0 genes.gtf > CDS_UTR_lengths.txt\n\n";
	print STDERR "Note: GTF must have these field 3 tags: five_prime_utr, CDS, three_prime_utr.\n\n";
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
	
	$featureWidth = $f[4] - $f[3] + 1;

	if ($f[2] eq "five_prime_utr")
	{
		$transcript2_5UTR{$transcriptID} += $featureWidth;
		$transcript2gene{$transcriptID} = $geneID;
	}
	elsif ($f[2] eq "CDS")
	{
		$transcript2_CDS{$transcriptID} += $featureWidth;
		$transcript2gene{$transcriptID} = $geneID;
	}
	elsif ($f[2] eq "three_prime_utr")
	{
		$transcript2_3UTR{$transcriptID} += $featureWidth;
		$transcript2gene{$transcriptID} = $geneID;
	}
}

print "Gene ID\tTranscript ID\t5' UTR length\tCDS length\t3' UTR length\n";
foreach $transcriptID (keys %transcript2gene)
{
	if (! $transcript2_5UTR{$transcriptID}) { $transcript2_5UTR{$transcriptID} = 0; }
	if (! $transcript2_3UTR{$transcriptID}) { $transcript2_3UTR{$transcriptID} = 0; }

	print "$transcript2gene{$transcriptID}\t$transcriptID";
	print "\t$transcript2_5UTR{$transcriptID}\t$transcript2_CDS{$transcriptID}\t$transcript2_3UTR{$transcriptID}\n";
}
