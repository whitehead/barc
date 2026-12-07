#! /usr/bin/env Rscript

# First argument is infoseq output, with 3 columnns: name, length, percent GC
# infoseq -name -length -pgc -only -columns N -delimiter "\t" Schizosaccharomyces_japonicus_all_chromosomes.fa > Schizosaccharomyces_japonicus_all_chromosomes.infoseq.txt
offset = 0
genome.filename = commandArgs()[6 - offset]

genome = read.delim(genome.filename, header=TRUE, row.names=1)

length.x.GC = genome$Length * genome$X.GC
length.total = sum(genome$Length)

overall.GC = sum(length.x.GC) / length.total

# message("Percent GC of genome is ", round(overall.GC, 2))

# message("Fraction GC of genome is ", round(overall.GC/100, 2))
# Print fraction GC (instead of percent)
write(round(overall.GC/100, 2), stdout())
