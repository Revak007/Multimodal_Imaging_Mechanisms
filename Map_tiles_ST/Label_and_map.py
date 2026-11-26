import numpy as np
import matplotlib.pyplot as plt
import pandas as pd
import scanpy as sc
import anndata as ad
import os
import utils as ul

#In this script, we 1) Load adata obj with all spatial tile data -> tiles x features labeled with cluster(s) from training
#For each sample at a time:
#2) Modify utils func so now we assign cluster to spot underlying a tile. Check there are spots underlying tiles and how many..
#..before assigning.

#NOTE: We prioritize reducing false positives with this method, so we aren't including spots that..
#..may not be involved in a patterns' molecular mech. Ex, if a spot is underlying 2 tiles of pattern 2 and one tile..
#..of pattern 4, it probably contributes more to patt 4 so would include it with that.
#But alt is assigning a spot to a cluster if even 1 tile of that cluster underlies the spot - prioritizing reduction of false negatives

#3) Function should return spatial adata obj w spots labeled with majority overlaying clusters. Put all samples' into 1 big adata obj
#4) Add in the bayesprism results (load adata obj from R script)
#5) Save new adata obj with all spatial samples' pattern assignment, deconv props, and cell type spec gene exp vectors per spot for downstream molecular 


if __name__ == "__main__":

    #Set all paths
    start = "/nfs/turbo/umms-ukarvind/"
    res = "hest_fake_ffpe_res"
    reference = "broad_subref"
    tiles = f'{start}shared_data/bulk_to_spatial_ai/output/molecular_analysis/{res}/all_spatial_labeled.h5ad'
    spots = f'{start}shared_data/bulk_to_spatial_ai/data/spatial/HEST_HER2+/st/'
    #props = f'{start}shared_data/bulk_to_spatial_ai/output/molecular_analysis/{res}/instaprism_res_bhupinder.h5ad'
    props = f'{start}shared_data/bulk_to_spatial_ai/output/molecular_analysis/{res}/{reference}/instaprism_res.h5ad'
    

    #cell_types = ['B cells', 'T cells', 'Endothelial cells','Myeloid', 'Stromal','malignant'] #for subset of broad/wu et al (recall, they are the same but this subset is from the processed seurat obj..
    #..from other sc integrative analysis.. nature paper)
    cell_types = ['B-cells', 'T-cells', 'Cancer Epithelial', 'CAFs', 'Normal Epithelial',
       'Endothelial', 'Myeloid', 'PVL', 'Plasmablasts'] #COULD read it in from single cell labels as well for modularization... - for full broad/wu et al (from raw matrix)
    #cell_types = ['B cells','Endothelial cells','Epithelial cells','malignant','Myeloid', 'plasmablasts','Stromal','T cells'] #For bhupinder

    #Load in full adata obj of spatial data tiles (labeled with training clusters)
    print('reading in tiles')
    adata_tiles = ad.read_h5ad(tiles)

    #LOAD in full adata obj of spatial spots
    print('reading in spots')
    adata_spots = ad.read_h5ad(spots + 'all_s.h5ad')
    print(adata_spots)
    print(adata_spots.obs['sample'].unique())

    #Additional processing if needed to match sample names and var names to bayesprism output!!
    #adata_spots.var['ENSEMBL'] = adata_spots.var_names #Since I used the read_qc function (the one I'd written prev) that sets var names to IDs 
    #adata_spots.var_names = adata_spots.var['SYMBOL'] #To match bayesprism output

    #Add the col,row coordinates to obs to match the utils function requirements
    #adata_spots.obs['pxl_col_in_fullres'] = np.array(adata_spots.obsm['spatial'])[:,0]
    #adata_spots.obs['pxl_row_in_fullres'] = np.array(adata_spots.obsm['spatial'])[:,1]
    #*FIX sample name - if needed - THIS works here bc there is only 1 sample but for >1 spatial dataset, make sure to name correctly in format_sc_spatial!!
    #adata_spots.obs['sample'] = ['CytAssist_FFPE_full-fixed'] * len(adata_spots.obs['sample']) 

    #LOAD in bayesprism result saved as adata obj
    print('reading in bayesprism res')
    insta_spots = ad.read_h5ad(props)
    print(insta_spots.obs['sample'].unique())

    #TRY to save obsm in this full adata obj if had to save separately during instaprism
    
    for c in cell_types:
        p = f'{start}shared_data/bulk_to_spatial_ai/output/molecular_analysis/{res}/{reference}/iprism_{c}_exp.csv'
        df = pd.read_csv(p)
        df.index = df['Unnamed: 0']
        df.index.name = None
        insta_spots.obsm[c] = df
        print(insta_spots.obsm[c])
    

    #*FIX sample name here too, since deconv result uses the original all spots objs! - if needed
    #insta_spots.obs['sample'] = ['CytAssist_FFPE_full-fixed'] * len(insta_spots.obs['sample']) 

    #NOTE: bayesprism results may have less genes and will be in different order as adata_spots (all spots) genes since we had to do intersect with sc reference
    #Go through each sample and assign pattern to spots based on majority vote
    spot_cluster = {}
    pxl_size = 224
    interest = '13' #IF we want to do downstream for specific patt + want to include 'edges' when mapping tile to spot patts 
    all_mapped = [] #Keep list of mapped samples' adata objects so we can concatenate and save 1 in the end

    for i,s in enumerate(adata_spots.obs['sample'].unique()):

        #*Get tiles and spots for sample and assign clusters 
        spot_cluster[s] = {}
        adata = adata_tiles[adata_tiles.obs['sample'] == s]
        spatial_adata = adata_spots[adata_spots.obs['sample'] == s]
        spatial_adata.obs['patt'] = ['NA'] * len(spatial_adata.obs_names) #Create patt variable to fill in
        #print(f'Number of tiles in {s} is {len(adata.obs_names)}')
        spatial_adata, spot_cluster = ul.check_and_assign_clust(s, adata, spatial_adata, spot_cluster, pxl_size, interest = interest)
        print(spot_cluster)

        #*Get instaprism sample-specific results and combine it with the pattern assignments above
        spots_props = insta_spots[insta_spots.obs['sample'] == s]
        both = list(set(spots_props.obs_names) & set(spatial_adata.obs_names)) 

        #SINCE we are only including spots with overlaying tile in the spatial_adata object, and only spots w/enough counts from deconv
        if(both == []):
            continue
        else:
            spots_props = spots_props[both]
            spatial_adata = spatial_adata[both]

            #NOW create a dataframe with the cell types obs variables
            new_df = spots_props.obs[cell_types]
            all_obs = pd.concat([spatial_adata.obs, new_df], axis=1)
            spatial_adata.obs = all_obs
            #Copy obsm IF it exists!
            for c in cell_types:
                spatial_adata.obsm[c] = spots_props.obsm[c]
            #print(spatial_adata) #Confirm obsm worked
            all_mapped.append(spatial_adata)
        
        #print(spatial_adata)
        print((spatial_adata.obs['patt'] == '13').sum())
        print((spatial_adata.obs['alt_patt'] == '13').sum()) #ALSO check 


    ############
    #Create and save one large adata obj with spots mapped to 
    if(len(all_mapped) > 1):
        all_s = all_mapped[0].concatenate(
                all_mapped[1:],
                batch_key = 'sample_batch',
                join = 'inner',
                uns_merge = 'unique', #We should have spatial info in uns
                index_unique = None
            )
    else:
        all_s = all_mapped[0]

    #ADD IN the uns spatial info if needed -> ie, the RGB values so we can use sc pl spatial for these imgs/spots in the future
    #IF our spatial data was read in using sc read visium func (with spatial folder available), we shouldn't need this
    
    full_uns = {}
    for i,s in enumerate(all_s.obs['sample'].unique()):
        print(s)
        p = start + f'shared_data/bulk_to_spatial_ai/data/spatial/HEST_HER2+/st/{s}.h5ad'
        samp = ad.read_h5ad(p)
        full_uns[s] = samp.uns['spatial']['ST']
    all_s.uns['spatial'] = full_uns 
    
    print(all_s)
    print(all_s.obs['patt'].unique())

    #SAVE result
    all_s.write_h5ad(f'{start}shared_data/bulk_to_spatial_ai/output/molecular_analysis/{res}/{reference}/all_spot_patts_deconv.h5ad')
