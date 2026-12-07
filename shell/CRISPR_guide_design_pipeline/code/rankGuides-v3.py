#!/usr/bin/env python2

import sys
import re

# guideFile = sys.argv[1] #input file must be formatted such that
        # guides listed in ascending order with distance from START OF GENE as done by splitAnnotBatchesByGene.py

#v2 adds consideration of lindel score and all Graf et al 2019 motifs, not just tt motif
#the PAM is included in assessment of homopolymeric runs

#v3 introduces max number of guides to rank (otherwise very large genes like TTN take forever!)
#corrects mistake in V2 whereby PAM sequence is included when looking for homopolymeric runs (PAM sequence is not cloned as part of the sgRNA)

#modified the original code regex that includes "chr" in guide cut position

maxGuides = 100 #float('inf') #only ten needed to compile library

# bsmbi = ['CGTCTC']
# def revcomp(seq):
#     revCompDict = {'A':'T', 'T':'A','G':'C','C':'G','N':'N'}
#     newSeq = ''.join([revCompDict[x] for x in seq.upper()])
#     return newSeq[::-1]
# bsmbi += [revcomp(x) for x in bsmbi]

guideFileFile = sys.argv[1] #unrankedGuideFiles.txt from >ls *-guidesUnranked.tsv > unrankedGuideFiles.txt
guideFileList = []
with open(guideFileFile,'r') as f:
    for line in f: guideFileList.append(line.strip())

##parameters

#for sum based conditional penalty calculation
sameExonPenalty = 0.1 # % penalty against adding a guide to an exon already containing a guide (assessed per guide already in exon)
cdsDistPenalty = 1.0 #penalty for adding a guide proximal to another guide = cdsDistPenalty/(CDS distance)
                    #encourages guides to be spaced apart within an exon and in protein space

#multiplicative conditional penalty parameters [DOESN'T WORK WHEN QUALITY SCORE <0]
# sameExonPenalty = 0.8 # percent penalty against adding a guide to an exon already containing a guide (assessed per guide already in exon)
# cdsDistPenalty = 2.0 #penalty for adding a guide proximal to another guide *= (1 - cdsDistPenalty/(CDS distance) )
#                     #encourages guides to be spaced apart within an exon and in protein space,
#                     penalty of 5% for guides spaced 20bp apart, set=0 if CDS distance <=2

lastExonPenalty = 0.5 # percent penalty for any guide in last exon

colsOfInterest = ['Transcript_exon',
                  'Exon CDS range',
                  'Exon strand',
                  'Expected cutsite',
                  'Protospacer+PAM',
                  'MIT specificity score',
                  'Doench16/Fusi Score',
                  'Lindel-Score',
                  'Bad Motifs (Graf et al 2019)',
                  'Cutsite Conservation (phyloP)',
                  'Protein Feature Points (max 3)',
                  'Variant-penalty']

###functions
def intrinsicscore(sgseq):
    #overall formula
    #score = (efficiency - motifpenalty - variantPenalty*2)*(1 + siteImportance + fractionFrameshift)/3 - specPenalty

    problemflags, motifpenalty = flagbadguides(sgseq)
    if 'TTTT' in problemflags or 'six base repeat' in problemflags:
        return float('-inf')

    sgspecs = guideSpecs[sgseq]

    try:
        efficiency = float(sgspecs['Doench16/Fusi Score'])/100
    except ValueError:
        efficiency = 0.0
        print('Warning: non numerical efficiency score for ' + sgseq + ' = ' + sgspecs['Doench16/Fusi Score'])
        print('guideSpecs = ' + str(guideSpecs[sgseq]))

    try:
        conservation = max(0,float(sgspecs['Cutsite Conservation (phyloP)'])) #less than zero indicates possible selection, disregarded here
    except ValueError:
        conservation = 0 #this is not an error, some regions have no assigned phyloP score, presumably due to lack of alignments
        # print('Warning: non numerical conservation score = ' + str(sgspecs['Cutsite Conservation (phyloP)']) + ' for ' + gseq)
        # print('guideSpecs = ' + str(guideSpecs[sgseq]))

    try:
        proteinFeatureImportance =float(sgspecs['Protein Feature Points (max 3)'])/3
    except ValueError:
        proteinFeatureImportance = 0
        # GB -- two lines not needed [28 Aug 2024]
        # print('Warning: non numerical protein feature score = ' + str(sgspecs['Protein Feature Points (max 3)']) + ' for ' + gseq)
        # print('guideSpecs = ' + str(guideSpecs[sgseq]))

    siteImportance = (proteinFeatureImportance + conservation)/2

    try:
        variantPenalty = min(1,float(sgspecs['Variant-penalty']))
    except ValueError:
        variantPenalty = 0
        print('Warning: non numerical variant penalty = ' + str(sgspecs['Variant-penalty']) + ' for ' + gseq)
        print('guideSpecs = ' + str(guideSpecs[sgseq]))

    #frameshift
    try:
        fractionFrameshift = (float(sgspecs['Lindel-Score'])/100)*(1-float(sgspecs['dist2start'])/geneLength )
    except ValueError:
        fractionFrameshift = 0

    if len(exonInds) == 1: #stronger bias toward N-term for single exon genes
        fractionFrameshift *= 3

    specPenalty = float(specificitypenalty(sgspecs['MIT specificity score']))

    score = (efficiency - motifpenalty - variantPenalty*2)*(1 + siteImportance + fractionFrameshift)/3 - specPenalty

    if guideSpecs[sgseq]['exon'] == max(exonInds) and len(exonInds)>1:
        score -= lastExonPenalty

    #print to check calculation
    # termVals = [score,efficiency,motifpenalty,variantPenalty,siteImportance,fractionFrameshift,specPenalty]
    # termNames = ['score','efficiency','motifpenalty','variantPenalty','siteImportance','fractionFrameshift','specPenalty']
    # print('\nfor guide ' + sgseq)
    # for x,y in zip(termNames,termVals):
    #     print(x + ' = ' + str(y))
    # print('\n')


    #just a check that CRISPOR's determination of Graf motifs and your own are consistent
    #Graf et al. Cell Reports 2019 show that certain motifs in four bp 3' end lower efficiency >2-fold, partly predicted
    #by Doench score but penalizing this motif with 20% reduction of efficiency score
    if 'Graf motif' in problemflags and (guideSpecs[sgseq]['Bad Motifs (Graf et al 2019)'] == 'GrafOK'):
        print('Warning: discrepancy between Graf motif detection in ' + sys.argv[0] +  ' of ' + problemflags
              + '  vs CRISPOR of ' + guideSpecs[sgseq]['Bad Motifs (Graf et al 2019)'] + ' for ' + sgseq)

    # score = round((efficiency + siteImportance) * max(1 - variantPenalty * 2, 0)
    #       - specificitypenalty(sgspecs['MIT specificity score']) - positionPenalty)

    return score

# def specificitypenalty(x): #x is MIT specificity score
#     penalty = float('nan')
#     if x >= 80:
#         penalty = (100 - x) / 4  # max 5 pt
#     elif 60 <= x < 80:
#         penalty = 5 + (80 - x) / 2  # max 10 pts
#     elif 50 < x < 60:
#         penalty = 10 + (60 - x)  # max 20pts
#     elif 30<x <= 50:
#         penalty = 20 + (50 - x) / 0.25  # 100 pts reached at x=30 (threshhold for guide being essentially worthless)
#     elif x<=30:
#         penalty = 100 + (30 - x) / 0.1
#     return penalty/100

def specificitypenalty(x): #x is MIT specificity score
    penalty = float('nan')
    if x >= 80:
        penalty = (100 - x) / 4  # max 5 pt
    elif 60 <= x < 80:
        penalty = 5 + (80 - x) / 2  # max 10 pts
    elif 50 < x < 60:
        penalty = 10 + (60 - x)  # max 20pts
    elif x <= 50:
        penalty = 20 + (50 - x) / 0.5  # max 100 pts reached at x=10
    return penalty/100

def conditionalpenalty(pickedguides):  #list of guideseqs in order of selection first to last
    #return conditional penalty for last guide in list given that preceding already added
    #adds penalty for guide proximity to already-selected guides and sharing of same exon

    if len(pickedguides) <= 1:
        return 0 # =1 if multiplicative factor penalty
    else:
        guidepositions = [guideSpecs[x]['dist2start'] for x in pickedguides]
        guidexons = [guideSpecs[x]['exon'] for x in pickedguides]

        #additive penalty
        condPenalty  = sum([sameExonPenalty for j in range(len(pickedguides)-1) if guidexons[-1] == guidexons[j]])
        condPenalty += sum([cdsDistPenalty/(1 + abs(guidepositions[-1] - x)) for x in guidepositions[:-1]])

        #multiplicative penalty
        # condPenalty  = sameExonPenalty**len([1 for j in range(len(pickedguides)-1) if guidexons[-1] == guidexons[j]])
        # for y in [cdsDistPenalty/(1 + abs(guidepositions[-1] - x)) for x in guidepositions[:-1]]:
        #     condPenalty *= max(0,(1-y))

        return condPenalty

def flagbadguides(gseq):
    flags = []
    gseq = gseq.upper()[0:20] #exclude PAM
    motifpenalty = 0

    if 'TTTT' in gseq:
        flags.append('U6stopTTTT')
        motifpenalty += 1

    homo6 = ['GGGGGG','CCCCCC','AAAAAA']
    for h in homo6:
        if h in 'G' + gseq + 'G': #flanking G from backbone
            flags.append('six base repeat')
            motifpenalty += 1
            break

    GC = round(float(sum([x=='G' or x=='C' for x in gseq[:-3]]))/len(gseq[:-3]),3)
    if GC > .75:
        flags.append('highGC')
        motifpenalty += .5
    elif GC < .3:
        flags.append('lowGC')
        motifpenalty += .5

    #Graf motifs
    #a TT-dinucleotide and at least one pyrimidine (TT + Y) or of four pyrimidines with at least two Ts (2T + 2Y)
    keyfourbp = gseq[-4:]
    numPyrimidine = sum( [(x=='T' or x=='C') for x in keyfourbp] )
    numThymidine = sum( [x=='T' for x in keyfourbp] )
    if ('GCCT' in keyfourbp) or ('GGCC' in keyfourbp) or ('TGCC' in keyfourbp):
        flags.append('GCC Graf motif')
        motifpenalty += .25
    elif 'TT' in keyfourbp and numPyrimidine >= 3:
        flags.append('(TT+Y) Graf motif')
        motifpenalty += .25
    elif numPyrimidine == 4 and numThymidine>= 2:
        flags.append('(2T+2Y) Graf motif')
        motifpenalty += .25

    return ';'.join(flags), min(1,motifpenalty)


fileCnt = 0
for guideFile in guideFileList:
    outputFile = guideFile.replace('Unranked','Ranked')

    guideSpecs = {}  # guideSpecs[grna seq] = {} dictionary of all the values in the cols of interest plus:
    # 'dist2start', 'exon'
    guidePosition = {}  # guidePosition[grna seq] = [bp distance relative to N term, exon index]
    guideIscore = {}  # guideScores[grna_seq] = intrinsic score
    # conditional score is affected by proximity to other guides
    guide2lines = {}  # guide2lines[guide seq] = corresponding input line, to be printed in different order to output
    exonRanges = {}  # geneExonRange[i] = [start,stop, abs(stop-start)] for exon i
    exonInds = []  # indices of exons in ascending order
    geneLength = 0  # sum of exon lengths
    exonStrand = ''

    # if fileCnt%10==0:
    print(sys.argv[0] + ' processing ' + guideFile + ', file ' + str(fileCnt) + ' of ' + str(len(guideFileList)))
    fileCnt += 1

    #determine properties of each guide and its position within the gene
    with open(guideFile,'r') as f:

        header = f.readline().split('\t')
        colInds = {x:header.index(x) for x in colsOfInterest}

        for line in f:
            line = line.split('\t')
            if len(line) != len(header):
                print('Error: File ' + guideFile + ' missing newline char around \n' + '\t'.join(line))
                break

            if len(exonStrand)>0 and line[colInds['Exon strand']] != exonStrand:
                sys.exit('inconsistent exon strands listed in ' + guideFile + '\n' + '\t'.join(line) + '\nPrior exon strands: ' + str(exonStrand))
            else: exonStrand = line[colInds['Exon strand']]

            #initialize spec variables for this guide
            guideseq = line[colInds['Protospacer+PAM']]
            if guideseq in guideSpecs:
                print('Warning: ' + guideseq + ' appears multiple times in ' + guideFile)
                #prepend dummy character to distinguish guide sequence from its duplicate, need to remove it if this used as anything about dictionary key...
                guideseq = 'x' + guideseq
            guideSpecs[guideseq] = {x:line[colInds[x]] for x in colsOfInterest} #some of these values overwritten below

            #grab whole line for printing later
            guide2lines[guideseq] = line

            #variant penalty
            if len(guideSpecs[guideseq]['Variant-penalty']) == 0:
                guideSpecs[guideseq]['Variant-penalty'] = 0

            #Specificity
            try:
                guideSpecs[guideseq]['MIT specificity score'] = float(guideSpecs[guideseq]['MIT specificity score'])
            except ValueError:
                if guideSpecs[guideseq]['MIT specificity score'] == 'None':
                    guideSpecs[guideseq]['MIT specificity score'] = 0
                else:
                    print(guideFile + ' has uninterpretable line:\n' + '\t'.join(line))

            #guide cut position
            guideSpecs[guideseq]['Expected cutsite'] \
                = sum([int(x) for x in re.search('[0-9XY]*:([0-9]*)/([0-9]*)',line[colInds['Expected cutsite']]).groups()])/2

            #exon range, add to list if not included
            #exonInd = int(line[colInds['Transcript_exon']][line[colInds['Transcript_exon']].index('_')+1:])
	    exonInd = int(line[colInds['Transcript_exon']][line[colInds['Transcript_exon']].rindex('_')+1:])
            guidePosition[guideseq] = ['', exonInd]
            if exonInd not in exonInds:
                exonInds.append(exonInd)
                CDSrange = [int(x) for x in re.search('[0-9XY]*:([0-9]*)\-([0-9]*)', line[colInds['Exon CDS range']]).groups()]
                exonRanges[exonInd] = [CDSrange[0],CDSrange[1],abs(CDSrange[0]-CDSrange[1])+1]
                geneLength += abs(CDSrange[0]-CDSrange[1]) + 1
            guideSpecs[guideseq]['exon'] = exonInd


    #compute guide positions and position score
    exonInds.sort()
    for gseq in guideSpecs:
        thisExon = guidePosition[gseq][1]
        guideSpecs[gseq]['dist2start'] = sum([exonRanges[x][2] for x in exonInds[:exonInds.index(thisExon)]])

        if exonStrand == '+':
            guideSpecs[gseq]['dist2start'] += abs(exonRanges[thisExon][0] - guideSpecs[gseq]['Expected cutsite'])
        else:
            guideSpecs[gseq]['dist2start'] += abs(guideSpecs[gseq]['Expected cutsite'] - exonRanges[thisExon][1])

    #iterate over guides to select top picks
    guidelist = [x for x in guideSpecs]
    guideIscore = {g:intrinsicscore(g) for g in guidelist}

    notpickedGuides = range(len(guidelist))
    pickedGuides, condscores = [], []
    while len(notpickedGuides) > 0 and len(pickedGuides) < maxGuides: #i = index of the pick in the guidelist, j = index of the pick in the list of remaining guides

        # sum based
        candidatescores = [guideIscore[guidelist[i]] - conditionalpenalty(pickedGuides + [guidelist[i]]) for i in notpickedGuides]

        #product based
        # candidatescores = [guideIscore[guidelist[i]]*conditionalpenalty(pickedGuides + [guidelist[i]]) for i in notpickedGuides]

        j = candidatescores.index(max(candidatescores))
        i = notpickedGuides[j]
        pickedGuides.append(guidelist[i])
        condscores.append(candidatescores[j])
        notpickedGuides.pop(j)

        # print('Ranked ' + str(len(pickedGuides)) + ' guides out of ' + str(maxGuides))

    #print output, inserting column(s) for guide scores before the specificity score
    with open(outputFile,'w') as fOut:

        insertColsHere = header.index('MIT specificity score')
        newheader = header[:insertColsHere] + ['RankedPicks','Fraction of protein upstream of cutsite','IntrinsicQualityScore','ConditionalQualityScore','Problem Flags'] \
                    + header[insertColsHere:]

        deleteThisCol = newheader.index('Bad Motifs (Graf et al 2019)')
        newheader = newheader[:deleteThisCol] + newheader[deleteThisCol+1:]

        headerLine = '\t'.join(newheader)

        fOut.write(headerLine.replace('\n',''))

        for i,g in enumerate(pickedGuides):
            oldline = guide2lines[g]
            newvals = [str(x) for x in [i+1,round(float(guideSpecs[g]['dist2start'])/geneLength,4),round(guideIscore[g],4),round(condscores[i],4),flagbadguides(g)[0]]]
            printLine = oldline[:insertColsHere] + newvals + oldline[insertColsHere:]
            printLine = '\t'.join(printLine[:deleteThisCol] + printLine[deleteThisCol+1:])
            fOut.write('\n'+printLine.replace('\n',''))

        if len(notpickedGuides) > 0:
            for i,x in enumerate(notpickedGuides):
                g = guidelist[x]
                oldline = guide2lines[g]
                newvals = [str(x) for x in [float('nan'),round(float(guideSpecs[g]['dist2start'])/geneLength,4),round(guideIscore[g],4),float('nan'),flagbadguides(g)[0]]]
                printLine = oldline[:insertColsHere] + newvals + oldline[insertColsHere:]
                printLine = '\t'.join(printLine[:deleteThisCol] + printLine[deleteThisCol+1:])
                fOut.write('\n'+printLine.replace('\n',''))
