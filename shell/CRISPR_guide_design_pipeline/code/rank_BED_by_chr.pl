#! /usr/bin/env perl
use warnings;

#######################################################################
#
# Copyright(c) 2021 Whitehead Institute for Biomedical Research.
#              All Rights Reserved
#
# Given a sorted genome features BED file, rank each feature in that chr
# (so when we see a new chr, start again with a rank of 1).
# 16 December 2021
#
# George Bell, BaRC
#
#######################################################################

if (! $ARGV[0])
{
	print STDERR "\nGiven a sorted genome features BED file, rank each feature in that chr\n";
	print STDERR "USAGE: $0 features.bed > features.ranks.bed\n\n";
	exit;
}

$featureBed = $ARGV[0];

open (FEATURES, "$featureBed") || die "Cannot open $featureBed for reading: $!";
while (<FEATURES>)
{
	chomp;
	@f = split /\t/, $_;
	$chr = $f[0];
	
	if (! defined($rankThisChr{$chr}))
	{
		$rankThisChr{$chr} = 1;
	}
	else
	{
		$rankThisChr{$chr}++;
	}
	print "$_\t$rankThisChr{$chr}\n";
}

