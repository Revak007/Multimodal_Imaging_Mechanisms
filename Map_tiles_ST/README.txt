Module 3:

1) Format_sc_spatial.py to get final form spatial spots and sc in adata objects with gene expression
2) Deconvolve_bayesprism.R to deconvolve spatial spot data; saving results as adata object as well

In parallel:
3) Save_both_dataset_tiles.py to read in both training set tiles (yale cohort) and spatial tiles into 1 adata object of tiles x features
(we calculated tile features in preprocessing module 1)
4) Check_combat_norm.py to check UMAP representation of 2 dataset features 

IF ComBat batch correction needed (go into batch_correction folder for first step):
5) Combat_normalize.R to correct for batch effects between the 2 sets. This saves all batch corrected features to another adata obj 
6) Back to Check_combat_norm.py to confirm UMAP representation of 2 batch corrected dataset features

7) Check_combat_norm.py to perform KNN to map clusters from training to the spatial data. Saves (just spatial data)..
..as adata object called all_spatial_labeled.h5ad in output/molecular_analysis/{res}/ where res = 'hest_fake_ffpe_res' 
8) Label_and_map.py to map patterns to spots, integrate with instaprism results, and save as an adata obj..
..of spatial spots with pattern, cell type props, and cell type specific gene exp vector per spot -> 
all_spot_patts_deconv.h5ad in output/molecular_analysis/{res}/{reference}/ where reference = 'broad_subref'