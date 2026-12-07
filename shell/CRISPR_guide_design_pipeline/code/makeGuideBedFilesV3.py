#!/usr/bin/env python3

import re
import sys

inputFileListFile = sys.argv[1]

#v3 modified to be compatible with formatting of crisporOutputsToGenomicCoordsV4.py output

cutWindow = int(sys.argv[2]) #extra bases around cutsite to consider

outFile1 = 'gRNAranges.bed'
outFile2 = 'gRNAcutsites' + str((cutWindow+1)*2) + 'bpWindow' + '.bed'

colsOfInterest = ['gRNA genomic range',
                  'Ensembl ID',
                  'gRNA strand',
                  'Protospacer+PAM',
                  'Expected cutsite']

guideFiles = []
with open(inputFileListFile,'r') as f:
    for line in f:
        guideFiles.append(line.strip())

with open(outFile1,'w') as fOut1, open(outFile2,'w') as fOut2:

    for thisFile in guideFiles:
        print('processing ' + thisFile)

        with open(thisFile,'r') as f:
            header = f.readline().split('\t')
            colDic = {x:header.index(x) for x in colsOfInterest}

            for line in f:

                line = line.split('\t')

                #get gRNA location
                chr,start2stop = line[colDic['gRNA genomic range']].split(':')
                start,stop = start2stop.split('-')
                stop = str(int(stop)+1) #gRNA sequence in input match those returned by Blast, the +1 converts this to Bed file convention

                #cutsite
                cutsites = [int(x) for x in line[colDic['Expected cutsite']].split(':')[1].split('/')]
                cutstart = str(min(cutsites)-cutWindow)
                cutstop = str(max(cutsites)+cutWindow+1) # +1 because bed file end coordinates 1-based (whereas start coordinates are zero-based)

                #exon header specs
                gene = line[colDic['Ensembl ID']]

                #orientation
                orientation = line[colDic['gRNA strand']]

                #gRNA seq
                gRNA = line[colDic['Protospacer+PAM']]

                #write output
                fOut1.write('\t'.join([chr, start, stop]) + '\t' + ' '.join([gRNA,'strand='+orientation,gene]) + '\n')
                fOut2.write('\t'.join([chr, cutstart, cutstop]) + '\t' + ' '.join([gRNA,'strand='+orientation,gene]) + '\n')
