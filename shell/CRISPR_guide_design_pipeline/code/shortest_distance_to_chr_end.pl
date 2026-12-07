#! /usr/bin/env perl
use warnings;

#######################################################################
#
# Copyright(c) 2021 Whitehead Institute for Biomedical Research.
#              All Rights Reserved
#
# Given a genome features BED file and a file of chromosome lengths,
# calculate the shortest distance of the feature to the end (beginning or end) of the chr 
# 16 December 2021
#
# George Bell, BaRC
#
#######################################################################

use List::Util qw(min);

if (! $ARGV[1])
{
	print STDERR "\nCalculate the shortest distance of a feature to the end of the chr.\n";
	print STDERR "USAGE: $0 features.bed chr_lengths.txt > features.distances.bed\n\n";
	exit;
}

$featureBed = $ARGV[0];
$chrLengths = $ARGV[1];

open (CHRS_LENGTHS, "$chrLengths") || die "Cannot open $chrLengths for reading: $!";
while (<CHRS_LENGTHS>)
{
	chomp;
	@f = split /\t/, $_;
	$chr = $f[0];
	$length = $f[1];
	
	$chr2length{$chr} = $length;
}

open (FEATURES, "$featureBed") || die "Cannot open $featureBed for reading: $!";
while (<FEATURES>)
{
	chomp;
	($chr, $start, $end) = split /\t/, $_;
	
	$shortestDistanceToEnd = min($start, $chr2length{$chr} - $end);
	
	print "$_\t$shortestDistanceToEnd\n";
	
}
