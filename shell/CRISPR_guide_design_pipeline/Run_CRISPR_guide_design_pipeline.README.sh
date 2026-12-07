###
###  This file lists all of the high-level commands and usage
###    required to run the CRISPR design pipeline.
###
###  Authors: George Bell, Prat Thiru, Troy Whitfield, Bingbing Yuan, Xinlei Gao (Whitehead Bioinformatics and Research Computing)
###    building on the contributions of Maximilian Haeussler (CRISPOR) and
###                                     Genya Frenkel (main code behind steps 4 - 10)
###
###  Ideally, after configuration, each of these steps (1 - 11) can be executed with one command.
###  More realistically, the commands in each of these *.sh files may need to be debugged. 
###  As a result, we recommend, pasting shell commands into your terminal and checking for errors.
###  Configuration includes setting variables at the top of several steps (in the EXPORT commands).
###
###  BaRC can run this code for any Whitehead scientists interested in designing custom CRISPR guides.
###  Scientists can use it too, and BaRC is happy to help with any problems and questions.
###
###  Some of the pipeline needs to be run on a server with access to a slurm cluster.
###  Part of the CRISPOR genome creation (step 3) requires a computer with python2.
###
###  Version 1.0: December 22, 2021
###  Version 1.1: August 26, 2024
###

# Go to the working directory for CRISPR guide design from a specific genome
cd /PATH/TO/THIS/DIRECTORY/YOUR_GENOME

# Copy all of the scripts to your working directory (in case they need to be modified for your specific genome/genes)
cp /PATH/TO/CRISPR_guide_design_pipeline/*.sh .

# !!! Edit Set_species_environment.sh for your specific genome and genes.

# Extract ORFs from selected genes from a GTF file and extend 20 nt in both directions
./01_Get_selected_genes.sh

# Get most highly expressed exons (as defined by exons included in the greatest number of transcript models)
./02_Get_highly_expressed_exons.sh

# Set up indexed genome for CRISPOR, and run all exons through CRISPOR to identify and score all potential guides
# These commands may require permission modification by BaRC
# Running CRISPOR (crispor.py) is the most time-consuming step of the whole pipeline
./03_Pick_score_oligos.sh

# Convert CRISPOR outputs to genome coordinates.
./04_Map_guide_genome.sh

# Select guides for each gene; an annotation file (from a gtf) is needed
# Note: this step submits jobs to cluster that needs to complete before the next step
./05_SelectGuides.sh

# Select genes, collate guides (no input file) using output files from previous step
./06_CollateGuides.sh

# Design negative controls (including CRISPOR scoring) of two types: random (not present in genome) and intergenic
./07_Design_negative_controls.sh

# Convert intergenic CRISPOR outputs to genome coordinates. 
./08_Map_guide_genome_intergenic.sh

# Select guides for each intergenic region
./09_Select_guides_intergenic.sh

# Select the best 10 guides (if present) for each gene
./10_Collate_guides_intergenic.sh

# Assemble main output files required for ordering guides and analyzing experiments
./11_Compile_all_guides_browser_files.sh
