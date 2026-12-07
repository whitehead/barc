#! /usr/bin/env perl
use warnings;

#######################################################################
#
# Copyright(c) 2018-2023 Whitehead Institute for Biomedical Research.
#              All Rights Reserved
#
# George Bell, BaRC
# Version 1.0: 25 March 2019
# Version 2.0: 15 March 2023: Rewritten from from gtf2bed.simple.pl [by adding more feature type options]
#
#######################################################################


use List::Util qw(max min);

if (! $ARGV[1])
{
	print STDERR "\nMake a transcript or gene BED file from a GTF file.\n";
	print STDERR "USAGE: $0 genes.gtf transcript|gene|exon|CDS > genes.gtf\n\n";
	exit;
}

$gtfFile = $ARGV[0];
# Needs to be "transcript" or "gene"
$featureType = $ARGV[1];

if ($gtfFile =~ /\.gz/i)
{
	open (GTF, "zmore $gtfFile |") || die "Cannot open $gtfFile for reading: $!";
}
else
{
	open (GTF, "$gtfFile") || die "Cannot open $gtfFile for reading: $!";
} 
while (<GTF>)
{
	chomp;

	# Skip header lines
	if (! /^#/)
	{
		@f = split /\t/, $_;

		$chr = $f[0];
		$start = $f[3] - 1;
		$end = $f[4];
		$strand = $f[6];
		$featureDescription = $f[8];
		$score = $end-$start;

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

		if ($featureType eq "gene")
		{
			$featureID = $geneID;
		}
		else
		{
			$featureID = $transcriptID;
		}

		if ($f[2] eq $featureType)
		{
			print "$chr\t$start\t$end\t$featureID\t$score\t$strand\n";
		}
	}
}
