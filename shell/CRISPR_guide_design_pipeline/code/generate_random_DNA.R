#! /usr/bin/env Rscript

dna.length = as.numeric(commandArgs()[6])
num.seqs = as.numeric(commandArgs()[7])

# Get the full path to this script
this.script = commandArgs()[4]
this.script = sub("^--file=", "", this.script)
if (is.na(this.script)) { this.script = "./generate_random_DNA.R" }

if (is.na(num.seqs) ) {
	message("\nGenerate random DNA subsequences")
	message(paste("USAGE:   ", this.script, "DNA.sequence.length Number.of.sequences"))
	message(paste("Example: ", this.script, "21 10000\n"))
	q()
}

percentGC = function(dna)
{
	total = nchar(as.character(dna)) 
	numGC = total - nchar( gsub("[GCgc]", "", dna))
	numGC / total
}

# Function by GWB, based on https://stackoverflow.com/questions/42734547/generating-random-strings
makeRandomDNA = function(len=20, n=10)
{
	dna.mat = matrix(data=NA, nrow=n, ncol=2)
	for (i in 1:n)
	{
		dna.mat[i,1] = paste(sample(c("A","C","G","T"), len, TRUE), collapse="")
		dna.mat[i,2] = percentGC(dna.mat[i,1])
	}
	dna.mat
}

dna = makeRandomDNA(dna.length, num.seqs)

write.table(dna, "", sep="\t", quote=F, row.names=F, col.names=F)

