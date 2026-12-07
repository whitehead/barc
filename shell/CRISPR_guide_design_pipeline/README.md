### **This set of commands lets one design a genome-wide or other large-scale set of CRISPR-Cas guides for screening.**

Below are all of the high-level commands and usage required to run the CRISPR design pipeline.

Authors: George Bell, Prat Thiru, Troy Whitfield, Bingbing Yuan, Xinlei Gao (Whitehead Bioinformatics and Research Computing)
         building on the contributions of Maximilian Haeussler (CRISPOR) and Genya Frenkel (main code behind steps 4 - 10)

Ideally, after configuration, each of these steps (1 - 11) can be executed with one command.
More realistically, the commands in each of these *.sh files may need to be debugged. 
As a result, we recommend, pasting shell commands into your terminal and checking for errors.
Configuration includes setting variables at the top of several steps (in the EXPORT commands).

BaRC can run this code for any Whitehead scientists interested in designing custom CRISPR guides.
Scientists can use it too, and BaRC is happy to help with any problems and questions.

Some of the pipeline needs to be run on a server with access to a slurm cluster.
Part of the CRISPOR genome creation (step 3) requires a computer with python2.

This pipeline was run using CRISPOR version 5.2 from https://github.com/maximilianh/crisporWebsite

Version 1.0: December 22, 2021
Version 1.1: August 26, 2024


### Go to the working directory for CRISPR guide design from a specific genome
cd /PATH/TO/THIS/DIRECTORY/YOUR_GENOME

### Copy all of the scripts to your working directory (in case they need to be modified for your specific genome/genes)
cp /PATH/TO/CRISPR_guide_design_pipeline/*.sh .

### !!! Edit Set_species_environment.sh for your specific genome and genes.

### Step 1 - Extract ORFs from selected genes from a GTF file and extend 20 nt in both directions
./01_Get_selected_genes.sh

### Step 2 - Get most highly expressed exons (as defined by exons included in the greatest number of transcript models)
./02_Get_highly_expressed_exons.sh

### Step 3 - Set up indexed genome for CRISPOR, and run all exons through CRISPOR to identify and score all potential guides
### Running CRISPOR (crispor.py) is the most time-consuming step of the whole pipeline
./03_Pick_score_oligos.sh

### Step 4 - Convert CRISPOR outputs to genome coordinates.
./04_Map_guide_genome.sh

### Step 5 - Select guides for each gene; an annotation file (from a gtf) is needed
### Note: this step submits jobs to cluster that needs to complete before the next step
./05_SelectGuides.sh

### Step 6 - Select genes, collate guides (no input file) using output files from previous step
./06_CollateGuides.sh

### Step 7 - Design negative controls (including CRISPOR scoring) of two types: random (not present in genome) and intergenic
./07_Design_negative_controls.sh

### Step 8 - Convert intergenic CRISPOR outputs to genome coordinates. 
./08_Map_guide_genome_intergenic.sh

### Step 9 - Select guides for each intergenic region
./09_Select_guides_intergenic.sh

### Step 10 - Select the best 10 guides (if present) for each gene
./10_Collate_guides_intergenic.sh

### Step 11 - Assemble main output files required for ordering guides and analyzing experiments
./11_Compile_all_guides_browser_files.sh
