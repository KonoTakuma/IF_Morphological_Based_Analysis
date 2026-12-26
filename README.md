# Immunofluorescence-based Morphological Analysis
This repository provides a Python-based analysis pipeline for high-content immunofluorescence microscopy data.
It enables the automated cell segmentation, single-cell feature extraction, and quantitative analysis.
Although this pipeline is applicable to single channel dataset such as DAPI alone, it is recommmended to prepare multiple channel dataset, including *DAPI (nuclei)* and *α-tubulin (cytoskeleton)*, allowing comprehensive and more advanced morphological analysis.


### Key Features:
#### 1. Automated Image Organization ####
  * Images are grouped and processed based on file and folder naming conventions
  * Compatible with large-scale, multi-condition datasets

#### 2. Cell Segmentation ####
  * Utilizes the *cyto 3* / *nuclei* default pretrained models from [Cellpose](https://cellpose.readthedocs.io/en/latest/index.html)
  * Enables robust segmentation of nuclei and whole-cell regions

#### 3. Feature Extraction ####
  * Nuclear morphology (area, shape descriptors, etc.)
  * Nuclear intensity
  * Whole-cell morphology (area, shape descriptors, etc.)
  * Target protein intensity per cell(nucleus, cytoplasm)

#### 4. Data Visualization ####
  * Bar plots
  * Line plots
  * Violin plots

#### 5. Multivariate Analysis ####
  * Single-cell level
  * Population (bulk) level

#### 6. Statistical Testing ####
  * Two-sample t-tests for condition comparison
