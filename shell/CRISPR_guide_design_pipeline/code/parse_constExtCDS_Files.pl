#!/usr/bin/env perl

use strict;

if ($#ARGV+1 != 2){
    print "Usage: parse_constExtCDS_Files.pl <Gene2Transcript_File.txt> <consExtCDS_Files.tsv>\n";
    exit;
}
   

#Get file name.
my $file = $ARGV[0];
my $file2 = $ARGV[1];


my %Tx2Gene;

open(IN, $file) || die "Couldn't open $file\n";

while(<IN>){
	chomp $_;
	if ($_ =~ /Gene/){next;}  #header
	
	my @line = split("\t", $_);
	$Tx2Gene{$line[1]} = $line[0];
}

open(IN2, $file2) || die "Couldn't open $file2\n";
open (OUT2, ">$file2.NotEnoughFlankSeq.txt");

my $prevEnsID="";
my $printHeader=1;

while(<IN2>){

	chomp $_;
	my @line = split("\t",$_);
	
	#header
	if ($_ =~ /^Ensembl/){
		#print OUT "Ensembl ID\tGene Symbol\tTranscript_exon\tExon CDS range\tExon strand\tgRNA genomic range\tgRNA strand\tExpected cutsite\tProtospacer+PAM\tMoreno-Mateos-Score\tSVM score\tDoench16/Fusi Score\tLindel-Score\tBad Motifs (Graf et al 2019)\tCutsite Conservation (phyloP)\tProtein Feature Points (max 3)\tProtein Features\tVariants\tVariant-penalty\tVariableSitesLowercase\tIn other libraries?\n";
		#$printHeader=0;
		next;
	}
	
	#line matches "NotEnoughFlankSeq" due to short contigs, skip these lines
	if ($_ =~ /NotEnoughFlankSeq/){
		print OUT2 $_;
		next;
	}
	
	
	#transcript
	my @exons;
	$line[1] =~ s/_exon/.0/g;
	@exons = split(",",$line[1]);
	
	my $gene;
	if ($line[0] !~ /\//){
		$gene = $Tx2Gene{$line[0]};
	}else{
		my @transcripts = split ("/", $line[0]);
		$gene = $Tx2Gene{$transcripts[0]};
	}
	
	if (! $gene){
		print STDERR "Couldn't find $_ in hash\n";
		exit;
	}
	
	if($prevEnsID eq $gene){
		print OUT "$gene\t$gene\t$exons[0]\t$line[2]\t$line[3]\t$line[4]\t$line[5]\t$line[6]\t$line[7]\t$line[8]\t$line[9]\t$line[10]\t$line[11]\t$line[12]\t\t\t\t\t\t\t\n";
	}else{
		# close OUT or warn "Closing file handle";
		close OUT;
		if (! -e "$gene-$gene-guidesUnranked.tsv") {
			#new file
			open (OUT, ">$gene-$gene-guidesUnranked.tsv") || die "Couldn't open FH";
			print OUT "Ensembl ID\tGene Symbol\tTranscript_exon\tExon CDS range\tExon strand\tgRNA genomic range\tgRNA strand\tExpected cutsite\tProtospacer+PAM\tMIT specificity score\tMoreno-Mateos-Score SVM score\tDoench16/Fusi Score\tLindel-Score\tBad Motifs (Graf et al 2019)\tCutsite Conservation (phyloP)\tProtein Feature Points (max 3)\tProtein Features\tVariants\tVariant-penalty\tVariableSitesLowercase\tIn other libraries?\n";
		}else{
			open (OUT, ">>$gene-$gene-guidesUnranked.tsv") || die "Couldn't append to FH";
		}
		#print header
		
		print OUT "$gene\t$gene\t$exons[0]\t$line[2]\t$line[3]\t$line[4]\t$line[5]\t$line[6]\t$line[7]\t$line[8]\t$line[9]\t$line[10]\t$line[11]\t$line[12]\t\t\t\t\t\t\t\n";
		$prevEnsID = $gene;
	}
}

	
close OUT2;
