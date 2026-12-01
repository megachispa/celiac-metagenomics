# Celiac Disease: Impact of a Gluten-Free Diet on the Gut Microbiome

## Project overview

This project investigates the composition of the gut microbiome in patients with celiac disease and changes associated with one year of adherence to a gluten-free diet (GFD), using publicly available shotgun metagenomic sequencing data.

## Data source

The sequencing data originate from the study by Costigan et al. (2025), *One Year of Gluten-Free Diet Impacts Gut Function and Microbiome in Celiac Disease*.

- NCBI BioProject: PRJNA1023737
- DOI: 10.1016/j.cgh.2024.11.006

## Study design

The selected dataset comprises 30 metagenomic samples from 20 individuals:

- 10 patients with celiac disease before starting a gluten-free diet.
- The same 10 patients after approximately one year of following a gluten-free diet.
- 10 healthy controls.

The analysis focuses on differences between patients and healthy controls at baseline and paired longitudinal changes in patients following a gluten-free diet.

## Bioinformatics pipeline

1. Select samples → 2. Download sequencing data → 3. QC the reads → 4. Preprocess the reads and remove human DNA → 5. Perform taxonomic profiling → 6. Compare microbial composition and diversity between groups

## Computational strategy

Due to limited storage capacity on the shared computational server, the 30 samples are divided into six batches of five samples. All samples will be processed using the same bioinformatics tools, reference databases and parameters.

## Repository structure

- `scripts/` — bioinformatics scripts
- `metadata/` — sample selection and batch information
- `environment.yml` — Conda environment
- `README.md` — project description and progress

## Project status

Work in progress.
