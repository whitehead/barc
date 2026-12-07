#!/usr/bin/env python3

import sys
import re

#v5 modified to work with bed file

#v6 modified to handle fact that occasionally genes have shared guides/exons, such as read-through genes, by using
# job batch as well genomic range to identify each guide. This breaks if within a batch exons are shared. A warning is
# printed in this situation. Because CRISPOR with bedfile input does not preserve any other gRNA ID except genomic range,
# there's no way to fix that except by keeping genes with shared exons in separate batches.
# test case:
# exonBatch_6.bed
# chr7	30923430	30923649	ENSG00000250424
#
# exonBatch_61.bed
# chr7	30923430	30923649	ENSG00000240583

#v7 to account for padding in exon/CDS range column (change does not affect guide properties)


#v8 IB: remove the batch info. Make all the batches number 1. 
#   You will get this error if the exons are repeated:
#   print('warning: batch ' + str(thisBatch) + ' contains multiple genes with exon \n' + line)
#   Replace with Moreno-Mateos-Score with Wang-Score
#   Do not oupt gene symbol

#v9 IB: change code to take input bed instead of fasta files. It only uses the fasta files to read the headers.

#v10 reorder the transcript names and exons names
#v10.2 input format is now "*.numbers.tsv"

#v11 removes spurrious text, adds organism keyword as input.
#v11.1 -- change regex so any type of gene ID is matched, so ensKey and orgKey no longer needed [GB -- 3/24/2022]
#v11.2 -- Use regex depending on whether we're processing gene/exon guides or intergenic guides [GB -- 3/29/2022]

guideFiles = sys.argv[1] #list of guide files generated from bed input ranges
                        #guide file names assumed to have batch index, in format exonBatch_[index].guides.tsv
bedFile = sys.argv[2] #has the coordinates of the exons that were run it replaces exonHeaderFile
#jobIndFile = sys.argv[3] #crisporJobInds.tsv

#assumes input files are .tsv
#output files will be filename-mapped.tsv

# Add keyword for ENSEMBL gene naming format.
ensKey = sys.argv[3]

# Add organism keyword for extracting gene names.
orgKey = sys.argv[4]

exonPadding = 20 #gRNA cutsite will be required to be 2bp within exon
guideLength = 20 ## assumes all guides same length

# Check if we have exon guides or intergenic guides.  This will determine how we find the "gene name" from each guide ID. [GB -- 29 Mar 2022]
if (bedFile.find("intergenic") == -1):
    guide_type = "exon"
    print("Processing input as exon guides ...")
else:
    guide_type = "intergenic"
    print("Processing input as intergenic guides ...")
    
#load gene list for each batch
gene2ind = {}
# with open(jobIndFile,'r') as f:
    # colsOfinterest = ['Job batch','Ensembl ID']
    # header = [x.strip() for x in f.readline().split('\t')]

    # colInds = {x:header.index(x) for x in colsOfinterest}

    # for line in f:
        # line = [x.strip() for x in line.split('\t')]
        # gene2ind[line[colInds['Ensembl ID']]] = line[colInds['Job batch']]

#load list of guide input files
inputFiles = []
fileInds = []
with open(guideFiles,'r') as f:
    for line in f:
        if len(line.strip()) > 0:
            fname = line.strip()
            inputFiles.append(fname)
            #fileInds.append(re.search('_([0-9]*)\.',line.strip()).group(1))
            fileInds.append(re.search('\.([0-9]*)\.',line.strip()).group(1))
outputFiles = [ x[:x.index('.tsv')]+'-mapped.tsv' for x in inputFiles ]

#load exon headers
exonHeaderBatch = {} #exonHeaderBatch[job batch] = {'chr[index]:start-stop' : ['header']} #may be multiple header lines if exon shared between genes
thisBatch = 1
with open(bedFile,'r') as f:
    for line in f:
        fields = [x.strip() for x in line.split('\t')]
        #get gene name
        #thisGene = re.search('(ENSOCUT[0-9]*)',line).group(1)
        thisGene = fields[3]

        #thisBatch = gene2ind[thisGene]
        #get genomic range and header
        thisGenRange = fields[0] + ':' + fields[1] + '-' + fields[2]
        thisHeader = '\t'.join(fields)
        #sys.stderr.write(thisGene + "\n")
        #sys.stderr.write(thisGenRange + "\n")
        #sys.stderr.write(thisHeader + "\n")
        #save exon header
        if thisBatch not in exonHeaderBatch:
            exonHeaderBatch[thisBatch] = {}

        #check that within a batch exon unique among genes
        if thisGenRange in exonHeaderBatch[thisBatch]:
            # print('warning: batch ' + str(thisBatch) + ' contains multiple genes with exon \n' + line)
            exonHeaderBatch[thisBatch][thisGenRange].append(thisHeader)
        else:
            exonHeaderBatch[thisBatch][thisGenRange] = [thisHeader]

# assumes 20bp guide length
def gRNAgenomeLoc(targetRange, guideInExon):
    m = re.search('([0-9XY]*):([0-9]*)-([0-9]*)', targetRange)
    if not m:
        raise Exception('Could not parse genomic location of this exon from file ' + guideFile + ' exon range: ' + exonRange)
    else:
        exonChr, rangeStart, rangeStop = m.group(1), int(m.group(2)), int(m.group(3))

    if 'rev' in guideInExon:
        strand = '-'
    else: strand = '+'

    PAMind = rangeStart + int(re.search('([0-9]*)',guideInExon).group(1)) #locates first base of the PAM relative to + genomic strand

    #determine cutsite and gRNA genomic range (including PAM)
    if strand == '+':
        cutsite1 = PAMind - 4
        cutsite2 = PAMind - 3
        guideStart = PAMind - guideLength
        guideStop = PAMind + 2
    else:
        cutsite1 = PAMind + 5
        cutsite2 = PAMind + 6
        guideStart = PAMind
        guideStop = PAMind + 2 + guideLength

    gRNAgenRange = str(guideStart) + '-' + str(guideStop)
    cdsStart = rangeStart + exonPadding
    cdsStop = rangeStop - exonPadding

    return [exonChr, cdsStart, cdsStop, cutsite1, cutsite2, gRNAgenRange, strand]


for guideFile,outfile in zip(inputFiles,outputFiles):

    print('processing ' + guideFile)

    #thisBatch = re.search('_([0-9]*)\.',guideFile).group(1)
    thisBatch = 1

    with open(guideFile,'r') as fIn, open(outfile,'w') as fOut:

        colsOfInterest = ['seqId',
                          'targetSeq', #targetSeq includes the PAM
                          'guideId',
                          'mitSpecScore',
                          'Moreno-Mateos-Score',
                          'Doench \'16-Score',
                          'Lindel-Score',
                          'offtargetCount'
                          ]

        headerIn = [x.strip() for x in fIn.readline().split('\t')]

        colInds = {}
        for x in colsOfInterest:
            colInds[x] = [i for i,y in enumerate(headerIn) if x.lower() in y.lower()][0]
        #output file header
        header= ['Ensembl ID',
                 #'Gene Symbol',
                 'Transcript_exon',
                 'Exon CDS range',
                 'Exon strand',
                 'gRNA genomic range',
                 'gRNA strand',
                 'Expected cutsite',
                 'Protospacer+PAM',
                 'MIT specificity score',
                 # 'CFD specifcity score',
                 'Moreno-Mateos-Score SVM score',
                 'Doench16/Fusi Score',
                 'Lindel-Score',
                 'Bad Motifs (Graf et al 2019)'
                 ]
        fOut.write('\t'.join(header))
        for line in fIn:
            line = [x.strip() for x in line.split('\t')]
            rangeKey = line[colInds['seqId']][:-2] #strip off the :+ or :- appended to the ouput   #re.search('(chr[0-9XY]*:[0-9]*-[0-9]*)',line[colInds['seqId']]).group(1)
            exonChr, cdsStart, cdsStop, cutsite1, cutsite2, gRNAgenRange, guide2genomeStrand = gRNAgenomeLoc(rangeKey,
                                                           line[colInds['guideId']])
            grafFlag = line[-1]
            #sys.stderr.write(grafFlag + "\n")
            #only print guide if cutsite is inside exon
            if cutsite1 >= cdsStart + 2 and cutsite2 <= cdsStop - 2:
                for thisHeader in exonHeaderBatch[thisBatch][rangeKey]:
                    exonChr = rangeKey.split(':')[0]
                    #IB this was already calculated in the subroutine above, plus there is a typo so it is not used
                    #csdStart,csdStop = [int(x) for x in rangeKey.split(':')[1].split('-')]
                    #csdStart += 20
                    #csdStop -= 20
                    #sys.stderr.write(exonChr + "\n")
                    #sys.stderr.write(thisHeader + "\n")
                    fieldsBed = thisHeader.split('\t')
                    #thisHeader = '\t'.join(line)   the header has the fields from the bed file but joined by :
                    #sys.stderr.write(rangeKey + "\n")
                    #Gene = '/'.join(re.findall('(ENSOCUT[0-9]*)', fieldsBed[3]))

#                   Make this match more generic [GB -- 3/24/2022]
#                     if ensKey == 1:
#                         searchKey = '(' + orgKey + '[0-9]*)'
#                     else:    
#                         searchKey = '(' + orgKey + '[A-Z_0-9.0-9]*)'

                    if (guide_type == "exon"):
                        # For main guides: search for "_exon_"
                        searchKey = '([^,;]+)_exon_[0-9]'
                    else:
                        # For intergenic guides: search for "_intergenic_"
                        searchKey = '([^,;]+_intergenic_[0-9]+)'
                    
                    Gene = '/'.join(sorted(re.findall(searchKey, fieldsBed[3])))
                    
                    exons = fieldsBed[3].split(',')
                    joinedExons =  ','.join(sorted(exons))
                    #test = re.findall('(ENSOCUT[0-9]*)', fieldsBed[3])
                    #sys.stderr.write(Gene + "\n")
                    fOut.write('\n'
                               + Gene  #ID
                               + '\t' + joinedExons  # transcript_exon
                               + '\t' + str(exonChr) + ':' + str(cdsStart) + '-' + str(cdsStop)  # CDS genomic range
                               + '\t' + fieldsBed[5]  # CDS strand
                               + '\t' + exonChr + ':' + gRNAgenRange  #gRNA genomic range
                               + '\t' + guide2genomeStrand  # gRNA genomic strand
                               + '\t' + exonChr + ':' + str(cutsite1) + '/' + str(cutsite2) #expected genomic cutsite
                               + '\t' + line[colInds['targetSeq']] #grna seq
                               + '\t' + line[colInds['mitSpecScore']]
                               + '\t' + line[colInds['Moreno-Mateos-Score']]
                               + '\t' + line[colInds['Doench \'16-Score']]
                               + '\t' + line[colInds['Lindel-Score']]
                               + '\t' + grafFlag
                               #+ '\t' + 'test'
                               )
#            else:
#                print("FALSE: cutsite1 >= cdsStart + 2 and cutsite2 <= cdsStop - 2")