#!/usr/bin/env python

import sys

#first agument is output of ls *guidesUnranked.tsv
#second argument rankGuides.sh

#modified from original code to include full path to rankGuides-v3.py in calling bsub - PT
# Modified for slurm-directed cluster [July 2024]

with open(sys.argv[1],'r') as f:

    cnter = 0
    batch = 0
    numPerBatch = 100
    fileLists = [[]]
    for line in f:
        fileLists[batch].append(line.strip())
        cnter += 1

        if cnter%numPerBatch == 0:
            fileLists.append([])
            batch += 1

with open(sys.argv[2],'w') as fshell:

    fshell.write('#!/bin/bash\n')


    for i,x in enumerate(fileLists):
        with open('guidesUnrankedFiles_'+str(i)+'.txt','w') as f:
                for y in x:
                    f.write(y.strip()+'\n')

        # fshell.write('\nbsub -o ' + str(i) + '.out -e ' + str(i) + '.err python2 /nfs/BaRC_Public/BaRC_code/shell/CRISPR_guide_design_pipeline/code/rankGuides-v3.py	guidesUnrankedFiles_' + str(i) + '.txt')
        fshell.write('\nsbatch --partition=18 --job-name=score_g --mem=32G --wrap "python2 /nfs/BaRC_Public/BaRC_code/shell/CRISPR_guide_design_pipeline/code/rankGuides-v3.py guidesUnrankedFiles_' + str(i) + '.txt"')

#
# #guidesUnrankedFiles.txt rankGuides.sh
# guideFiles = sys.argv[1]
# outfile = sys.argv[2]
#
# numGenesPerBatch = 100
# guideFileBaseName = guideFiles[:guideFiles.index('.')]
#
# guideFileList = []
# with open(guideFiles,'r') as f:
#     for line in f:
#         guideFileList.append(line.strip())
#
# with open(outfile,'w') as f:
#
#     f.write('#!/bin/bash\n')
#
#     batchCnter = 0
#     genecnter = 0
#     for thisfile in guideFileList:
#
#         if genecnter % numGenesPerBatch == 0:
#             with open(guideFileBaseName + '_' + str(batchCnter) + '.txt','w') as f1:
#
#
#         genecnter += 1
#
#
#
#
#
#
# #python2 rankGuides-v2.py guidesUnrankedFiles.txt
