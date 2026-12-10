# Accessory Tools for MAVISp-Related Research  

This repository provides accessory tools associated with papers and activities of our research group that are not part of the core **MAVISp** framework.  

## Current Tools  

- **pfam_scrape**: A tool for defining non-redundant datasets, developed for a study currently under review at *Journal of Molecular Biology (JMB)*:  
  *“Deciphering Long-Range Effects of Mutations: An Integrated Approach Using Elastic Network Models and Protein Structure Networks.”*  
- **splice_lookup.py**: is a python script designed to query the SpliceAI_lookup API (https://spliceailookup.broadinstitute.org) on a local server retriving the predictions about splicing alterations upon mutations from SpliceAI and Pangolin tools. developed for a study currently under review at "XXX":
  *"From Structure to Function: Interpreting the Effects of DNA Polymerase Variants in Cancer"*
- **get_second_sphere_residues.py** Python script designed to identify the second coordination sphere residues of catalytic residues provided as input.
  *"From Structure to Function: Interpreting the Effects of DNA Polymerase Variants in Cancer"*
- **ArpeggioInteractionPipeline.py**  Python script for analyzing atomic interactions in protein and molecular structures using Arpeggio. It supports conversion of PDB files to CIF format, validation of residues from input files, computation of intra- and inter-molecular contacts, filtering of low-quality or clashing contacts, and generation of single-point or saturation mutation lists for residues involved in interactions. 
- **alphafill_cofactor_survey** Python script querying AlphaFill for a Uniprot AC or a list of Uniprot AC's to find and list potential cofactors.
- **stability_benchmark_sim_length** uses a Python script that visualizes the performance of different simulation times against a gold standard using confusion matrices, calculating key metrics such as sensitivity, specificity, accuracy, precision, F1 score, and structure length for one or multiple genes.
- **consensus_benchmark_sim_length** is a Python script that generates confusion matrix plots and calculates performance metrics for MAVISP stability classification across ensemble datasets from different simulation times, comparing them to a gold-standard time and producing both gene-specific and aggregated results with supporting CSV files. 
- **globcheck**: A tool for collecting 3 metrics of globularity (ashpericity, normalised radius of gyration, packing density) of a protein structure. Developed for a study currently under review at *Journal of Molecular Biology (JMB)*:  
  *“Deciphering Long-Range Effects of Mutations: An Integrated Approach Using Elastic Network Models and Protein Structure Networks.”*  
- **coco_sum**: A tool for collecting and parsing coiled-coil predictions using external predictor CoCoNat (https://github.com/BolognaBiocomp/coconat). Developed for a study currently under review at *Journal of Molecular Biology (JMB)*:  
  *“Deciphering Long-Range Effects of Mutations: An Integrated Approach Using Elastic Network Models and Protein Structure Networks.”*  
- **af\_tools**: A directory containing utilities to generate or process AlphaFold model structures for downstream local interaction analysis. More specifically:
	1. mavisp\_af3: a toolkit for processing the .zip package obtained from the AlphaFold3 server. It converts the predicted structures from .cif to .pdb, computes pdockq2 scores for multi-chain models, and outputs a summary table collecting all available confidence metrics for each generated structure.
	2. mavisp\_afmultimer: a toolkit that generates protein complex structures with AlphaFold-Multimer from provided FASTA sequences, computes pdockq2 scores, and outputs a summary table of confidence metrics in the same format as mavisp\_af3.
- **uniprot2refseq**: a script to retrieve the correct refseq ID given a uniprot ID - to use before the mavisp_automatization step to ensure the proper match between identifiers
- **MAVISpBenchmark** MAVISpBenchmark.py provides a comprehensive framework for analyzing and comparing MAVISp classifications and variant effect predictors (currently GEMME and DeMaSK) against experimental data. The script can operate either by using MAVISp classification columns directly or by combining multiple columns to generate ensemble classifications. The combination logic is fully configurable through a YAML file, which supports three alternative approaches—voting, priority, and weighted schemes—allowing for a flexible and detailed classification system tailored to specific analytical needs.
  
- **FoldX-Arpeggio_analysis**: The Snakefile implements a fully automated pipeline that takes as input the FoldX results organized into folders named according to the wild-type (WT) residue, chain, and position (e.g., AA25, FA102). For each residue, the workflow extracts the energetic contributions computed by FoldX and visualizes them through bar plots for improved interpretability. It then generates all mutations listed in the FoldX mutation file, selects the corresponding structural models, and runs Arpeggio on both WT and mutant structures. Based on these results, the pipeline produces comparative WT–mutant interaction files that highlight which interactions are unique, lost, or altered in the mutant. Finally, it generates “collapsed” summary files that aggregate the energetic and structural contributions across all models or replicates for each mutation, providing a concise overview of the mutation’s predicted impact.
- **RaSP_ensemble_mode**: Contains a script for cleanup and RaSP analysis for multiple frames from ensemble mode, as well as preparatory scripts for inputs such as multiple separate PDBs from clustering or one PDB with concatenated 25 frames. To use for stability analysis in ensemble mode.  
- **ss_bonds**: This module assesses how cysteine-altering variants may disrupt native disulfide bonds or enable new ones by analyzing structural geometry, rotamer accessibility, and ensembles of FoldX-generated models. Developed for a study currently in progress:  
  *“Decoding ATG9A Variation: A Comprehensive Structural Investigation of All Missense Variants”*  
- **ThermoMPNN_trainingdata_overlap**: Contains a python script to find matching proteins in a MAVISp dataset and the training datasets of ThermoMPNN (see paper: https://doi.org/10.1073/pnas.2314853121) with the purpose of defining a benchmarking dataset for the ThermoMPNN tool integrated into MAVISp. The directory also includes scripts for data cleanup steps that do **not** have to be rerun before using the comparison script.
- **enzymes_annotation**: This Python script retrieves enzyme annotations starting from a UniProt accession (UniProt AC) by querying the M-CSA (https://www.ebi.ac.uk/thornton-srv/m-csa/) database and, when needed, the UniProt REST API. Its main purpose is to obtain enzyme classification (EC number), catalytic site residues, and information about whether the annotation is manually curated or predicted by homology. Depending on database availability and selected flags, the script can return manually curated catalytic residues from M-CSA, predicted catalytic residues based on homologous alignments, or, if no catalytic site information is available, only the EC classification retrieved from UniProt. The script uses REST API requests to collect data, processes results into structured tables using pandas, and outputs the results as CSV files.
- **mavisp_isoform_support**: A collection of tools and utilities that provide the necessary support to run **MAVISp** on **non-canonical isoforms**. The module helps extend standard MAVISp analyses beyond canonical UniProt entries by enabling identifier mapping, isoform-aware annotation, and preparation of the required input data and workflows for isoform-specific variant interpretation.
- **reactome_to_mavisp.py**: This pipeline runs an automated Reactome analysis for one or more UniProt accessions. For each target protein, the workflow retrieves human Reactome pathways, identifies reactions that contain the target, parses BioPAX-level reaction/protein/complex annotations, and writes cleaned CSV outputs in MAVISp supported format for downstream analysis.


## Citations  

If you use this repository, please cite the following works:  

- Arnaudi, Matteo, et al. *"MAVISp: A Modular Structure-Based Framework for Protein Variant Effects."* bioRxiv (2024).  
- Krzesińska, Karolina, et al. *"Deciphering Long-Range Effects of Mutations: An Integrated Approach Using Elastic Network Models and Protein Structure Networks."* Manuscript under review.
- Arnaudi, Matteo et al. *"From Structure to Function: Interpreting the Effects of DNA Polymerase Variants in Cancer"*.Manuscript under review  
- Kishore, Jaganathan et al. *"Predicting Splicing from Primary Sequence with Deep Learning"*
- Zeng, Tony et al. *"Predicting RNA splicing from DNA sequence using Pangolin"*
- Utichi, Mattia et al. *“Decoding ATG9A Variation: A Comprehensive Structural Investigation of All Missense Variants”*  
