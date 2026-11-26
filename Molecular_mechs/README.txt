Module 4:

1) Cell_type_neighborhoods -> Create_celltype_neighborhoods, Fishers_neighborhood, then Create_neighborhood_figs in that order.
Create_celltype_neighborhoods takes the all_spots_deconv_patts.h5ad as input

2) Individual cell type composition enrichment (avery)

3) Differential expression -> Cside_aggregate. If we have a continuous covariate and want cell-type specific info, try first a mixed effects model..
on the BayesPrism output (stored in the all_spots_deconv... as obsm) with cell type specific expression vectors per spot (need to be library-depth normalized still; these vectors..
..just add up to the final expression vector at that spot). This should capture most variation (random effect = sample) and is less computationally..
..inefficient than Cside becomes for non-discrete problems

4) CCI -> CellChat_script to use on sc reference data, spatialdm_union.py can be submitted as a job in parallel
 -> Can easily incorporate alternative CCI like CytoSignal

5) Additional molecular analysis: Matched proteomics such as mIF (do cell type neighborhoods match findings from ST enrichment?), 
epigenomics (do transcriptionally active spatial regions match ST findings?) and more