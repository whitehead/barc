#!/usr/bin/env python

import sys
import re

# Keep up to 100000 guides per gene [GB -- July 2024]

fileListFile = sys.argv[1] #ls *guidesRanked.tsv > guidesFiles.txt

outfile1 = 'allRankedGuides.tsv'
outfile2 = 'genesRankedByGuideQuality.tsv'

fileList = []
with open(fileListFile,'r') as f:
    for line in f:
        fileList.append(line.strip())

colsOfInterest = ['RankedPicks','IntrinsicQualityScore','MIT specificity score','Doench16/Fusi Score']

headerProcessed  = False
# rankedGuideLines = []
geneAvgGuideQualities = [] #

with open(outfile1,'w') as fOut1, open(outfile2,'w') as fOut2:
    for fname in fileList:
        with open(fname,'r') as f:

            header = f.readline()

            if not headerProcessed:
                colInds = {x:header.split('\t').index(x) for x in colsOfInterest}
                fOut1.write(header)
                fOut2.write('Ensembl\tSymbol\t' + '\t'.join(colsOfInterest[1:]) + '\tNumber guides')
                headerProcessed = True

            fname = fname.split('-')
            thisSymbol = '-'.join(fname[:-2])
            thisEnsem = fname[-2]

            guideQualities = [[] for x in colsOfInterest[1:]]
            for line in f:
                line = line.split('\t')
                if line[colInds['RankedPicks']] != 'nan' \
                        and int(line[colInds['RankedPicks']]) <= 100000 \
                        and float(line[colInds['IntrinsicQualityScore']])>float('-inf'):
                        # and int(line[colInds['MIT specificity score']])>25:
                    fOut1.write('\t'.join(line))
                    for i,x in enumerate(colsOfInterest[1:]):
                        guideQualities[i].append(float(line[colInds[x]]))
                else:
                    break
            if len(guideQualities[0])>0:
                guideQualAvg = [sum(x)/len(x) for x in guideQualities]
                numGuides = len(guideQualities[0])
            else:
                guideQualAvg = [float('nan') for x in colsOfInterest[1:]]
                numGuides = 0
            # guideQualities = sorted(guideQualities, key = lambda x: x[2])
            # for x in guideQualities: rankedGuideLines.append(x)

            geneAvgGuideQualities.append([thisEnsem,thisSymbol,guideQualAvg,numGuides])


geneAvgGuideQualities = sorted(geneAvgGuideQualities,key = lambda x: (x[3],x[2][0]))
with open(outfile2,'a') as f:
    for x in geneAvgGuideQualities:
        f.write('\n' + '\t'.join(x[0:2])  + '\t' + '\t'.join([str(round(y,3)) for y in x[2]]) + '\t' + str(x[3]))
