# Immunofluorescence-based Morphological Analysis
This repository provides a Python-based analysis pipeline for high-content immunofluorescence microscopy data.
It supports automated cell segmentation, single-cell feature extraction, and quantitative analysis.
Although the pipeline can be applied to single-channel datasets, such as DAPI-only images, the use of multiple imaging channels is recommended. In particular, combining **DAPI (nuclei)** and **α-tubulin (cytoskeleton)** enables more comprehensive morphological analysis at both the nuclear and whole-cell levels.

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
