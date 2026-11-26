import numpy as np
import torch
import pandas as pd
import anndata as ad
import scanpy as sc
import os
import math


#Import both train and test datasets and combine into 1 adata obj

def concat_tensors(samples, bags):
    '''
    Given a list of samples, read in the saved pytorch tensors (features) for each of these samples from the home/bags directory, concatenate these tensors,..
    #..and return as adata object
    Parameters:
    samples: List of sample names (same as file names of tensors/indices)
    home: Location of slideflow project
    bags: Location of bag features
    '''
    
    x = [] #This will have the center x coordinates of patches over all WSI's 
    y = [] #This will have center y coords of patches over all WSI's
    corr_s = [] #This will be array representing which sample each patch belongs to
    #unique_names = [] #This will be array representing the patch name -> {sample_name}_{patchnum} starting from 0 index

    for i,s in enumerate(samples):
        index = np.load(bags + f'{s}.index.npz')['arr_0'] #Load (x,y) -> I think the actual bags index.npz file has downsampled x,y coordinates
        current = torch.load(bags + f'{s}.pt') #Load tensor of features (tile x feature)
        x.extend(map(lambda both: both[0], index)) #Assuming the order is [x,y]
        y.extend(map(lambda both: both[1], index))
        if(i == 0):
            all_data = current
        else:

            all_data = torch.cat((all_data, current), 0)

        corr_s.extend(np.repeat(s,current.shape[0]))
        #unique_names.extend(list(map(lambda x: s + "_" + str(x), np.arange(current.shape[0]))))

    all_ad = ad.AnnData(np.array(all_data))
    all_ad.obs['x'] = x
    all_ad.obs['y'] = y
    all_ad.obs['sample'] = corr_s
    #all_ad.obs['patch_num'] = unique_names #Don't really need this but included anyway...
    return(all_ad)


if __name__ == "__main__":

    #Define paths first
    home = "/nfs/turbo/umms-ukarvind/" #"/nfs/turbo/umms-ukarvind/"
    p = home + "shared_data/bulk_to_spatial_ai/output/Yale_trastuzumab_response_cohort/"
    spatial = home + "shared_data/bulk_to_spatial_ai/output/molecular_analysis/spatial_tiles_hest/"
    spatial_tfr_path = "tfrecords_fake_ffpe/224px_154um/"
    spatial_bag_path = "bags_fake_ffpe/"
    save = home + "shared_data/bulk_to_spatial_ai/output/molecular_analysis/hest_fake_ffpe_res/"

    ######################################
    #Get training data (yale cohort) features by loading in high/low attn objects separately and concatenating (already clustered)
    print('Loading train data...')
    high_path = f"{home}shared_data/bulk_to_spatial_ai/output/Yale_trastuzumab_response_cohort/Clustering_res/top_attn_0.2_nbs=1200_selfattn.h5ad"
    low_path = f"{home}shared_data/bulk_to_spatial_ai/output/Yale_trastuzumab_response_cohort/Clustering_res/low_attn_0.8_nbs=1200_selfattn.h5ad"
    train_high = ad.read_h5ad(high_path)
    train_low = ad.read_h5ad(low_path)

    train_high.obs['leiden'] = train_high.obs['leiden'].astype('str')
    train_low.obs['leiden'] = train_low.obs['leiden'].astype('str')
    train_low.obs['leiden'] = [val + '-low_attn' for val in train_low.obs['leiden']]
    all_train_labeled = train_low.concatenate(train_high) #THIS will store 'batch' key to represent high vs low attn

    all_train_labeled.obs['leiden'] = all_train_labeled.obs['leiden'].astype('category')
    all_train_labeled.obs['dataset'] = ['training'] * len(all_train_labeled.obs_names)
    del(all_train_labeled.obsm['X_umap']) #SINCE this will just be the 2 umaps concatenated (we will recalculate umap from batch norm dataset later anyway)
    print(all_train_labeled)
    print(all_train_labeled.obs['leiden'].unique()) #Check cluster labels
    print(all_train_labeled.obs['sample'].unique()) #Make sure samples are set (should be, since the high/low adata objs came from concat_tensor)

    #################################
    #Get spatial data features
    names2 = os.listdir(spatial + spatial_tfr_path)
    samples2 = []
    print('Starting test data reading')
    for n in names2:
        if(n.endswith('.npz') or n.endswith('.tfrecords')):
            samples2.append(n.split(".")[0])
    samples2 = list(set(samples2))
    adata2 = concat_tensors(samples2, spatial + spatial_bag_path)
    adata2.obs['dataset'] = ['spatial'] * len(adata2.obs_names)
    print(adata2)
    print(adata2.obs['sample'].unique()) #Check to make sure samples are set

    #For batch correction later if we want - cluster these just for purpose of batch correction and maintaining train clusters as well
    '''
    spatial_tiles = len(adata2.obs_names)
    n_neighbors = math.ceil(math.sqrt(spatial_tiles)) #We have ~61k tiles in spatial data so this will be around 250
    sc.pp.neighbors(adata2, n_neighbors=n_neighbors, use_rep = 'X') #Just use full feature vecs since we're running on cluster and not creating umap
    print('starting leiden clustering on spatial tiles', flush=True)
    sc.tl.leiden(adata2, flavor = "igraph", n_iterations=2)
    adata2.obs['leiden'] = [val + '-spatial' for val in adata2.obs['leiden']] #SO we can differentiate from high and low attn training clusters
    adata2.obs['leiden'] = adata2.obs['leiden'].astype('category')
    print(adata2.obs['leiden'].unique())
    '''

    ##################################
    #Combined the 2 adata objects
    print('Combining train and spatial data')
    all_features = all_train_labeled.concatenate(
            adata2,
            batch_key="dataset_batch", #Creates column in obs (just another version of the dataset col)
            uns_merge="unique",
            #batch_categories=samples, #THIS messed up how it saved the samples since I indicated 'sample' as batch key!!
            index_unique=None
    )

    print(all_features)

    #SAVE the combined adata obj
    all_features.write_h5ad(save + "both_train_spatial_feats.h5ad")
