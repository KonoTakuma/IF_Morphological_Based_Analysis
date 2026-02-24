# Immunofluorescence-based Morphological Analysis
![Outline_of_IFexperiments](/Users/kono/Downloads/Morphological_based_analysis_Python_set/260218_MCF7_Cyclic_2nd/New Folder With Items/Image1.png)
This code constitutes a toolset for processing and analysing high-throughput fluorescence microscopy images comprising multiple channels, including nuclei (DAPI) and the α-tubulin cytoskeleton.

### The pipeline comprises the following features:
* Images are grouped by referencing the file/folder names of each image.
* Cell segmentation is performed using the default *cyto3* model / *nuclei* model within CellPose [Cellpose Link](https://cellpose.readthedocs.io/en/latest/index.html).
* The following can be extracted for each cell: nuclear morphology, nuclear intensity, cell morphology, and the intensity of target molecules per segment.
* Bar/ line/ violin plot can be easily generated.
* Principal component analysis can be performed at single-cell level/ bulk level.
* Statistical testing using t-tests is also possible.
