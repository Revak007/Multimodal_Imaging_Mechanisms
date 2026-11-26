This directory is our modularized framework applied on HER2+ BRCA data to identify patient-group specific patterns and underlying molecular mechanisms, from our npj paper: https://www.nature.com/articles/s44387-025-00050-6
Using the figure as guide, there are 4 main modules to this pipeline. 
1) Preprocessing and style transfer 
2) Identifying group-associated morphology patterns
3) Mapping patterns from the "training" dataset to spatial dataset and assigning spot-level patterns + deconvolving spatial data to include cell type distributions
4) All analysis needed to identify molecular mechanisms in group-associated spatial regions
Note: If available matched staining & imaging (such as mIF) to inform a prior for deconvolution, can use GIST tool.

For most python scripts up to molecular analysis, used conda environment with slideflow installed. For downloading HEST ST data, used environment with huggingface API.
For any molecular analysis done in python like CCI (spatialDM), use a separate conda environment (from slideflow) that has tools like liana.

If you use our framework for your own analysis, kindly cite the paper: 
Kulkarni, R., Maddox, A., Bailey, S. et al. A multimodal framework to identify molecular mechanisms driving patient group-associated morphology through the integration of spatial transcriptomics and whole slide imaging. npj Artif. Intell. 2, 9 (2026). https://doi.org/10.1038/s44387-025-00050-6



