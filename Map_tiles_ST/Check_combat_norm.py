import numpy as np
import torch
import pandas as pd
import anndata as ad
import scanpy as sc
from sklearn.neighbors import KNeighborsClassifier
import math
import argparse

def concat_tensors(samples, bags):
    '''Given a list of samples, read in the saved pytorch tensors (features) for each of these samples from the home/bags directory, concatenate these tensors,..
    #..and return as adata object
    Parameters:
    samples: List of sample names (same as file names of tensors/indices)
    bags: Location of bag features
    '''

    x = [] #This will have the center x coordinates of patches over all WSI's 
    y = [] #This will have center y coords of patches over all WSI's
    corr_s = [] #This will be array representing which sample each patch belongs to
    #unique_names = [] #This will be array representing the patch name -> {sample_name}_{patchnum} starting from 0 index

    for i,s in enumerate(samples):
        index = np.load(bags + f'{s}.index.npz')['arr_0'] #Load (x,y)
        current = torch.load(bags + f'{s}.pt') #Load tensor data values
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
    #all_ad.obs['patch_num'] = unique_names #Don't necessarily need this; add back in if needed
    return(all_ad)
        

def tile_annots(adata, ad_spots, annots, pxl_size, interest):
    '''This function find all spots in a tile, and if at least 1 spot belongs to region of interest, will assign tile using the 'interest' label in argument

    Arguments:
    adata: adata object of tile features so X is tile x feature across all samples BOTH train and test
    ad_spots: adata object of ST spots so X is spot x gene over all samples + has x,y info
    annots: pd dataframe of ST spots with 'Barcode' and should already have been filtered with only spots in region of interest
    pxl_size: size of tiles in pixels
    interest: name of region to append to existing spatial data label

    '''

    #CREATE new label to later make umap
    adata.obs['dataset_sub'] = ['training'] * len(adata.obs_names)

    #Get x,y coordinates of spots
    spot_coords = pd.DataFrame({'x': np.array(ad_spots.obsm['spatial'])[:,0], 'y': np.array(ad_spots.obsm['spatial'])[:,1]})
    print(np.array(ad_spots.obsm['spatial'])[:,0])
    print(spot_coords)
    spot_coords.index = ad_spots.obs_names
    range_tiles = np.arange(len(adata.obs_names)) #Just spatial data tiles to check!
    
    for i in range_tiles: #For each tile...
        if(adata.obs['dataset'].iloc[i] == 'training'): #Skip the training set 
            continue
        x = adata.obs['x'].iloc[i] #X center coord of tile (from spatial set)
        y = adata.obs['y'].iloc[i] #Y center coord of tile
        x_range = (x - (pxl_size)/2, x + (pxl_size)/2)
        y_range = (y - (pxl_size)/2, y + (pxl_size)/2)
        within_x = spot_coords.loc[(spot_coords['x'] >= x_range[0]) & (spot_coords['x'] <= x_range[1])] #Find spots in x range of tile
        within_y = spot_coords.loc[(spot_coords['y'] >= y_range[0]) & (spot_coords['y'] <= y_range[1])]
        both =  list(set(within_x.index) & set(within_y.index)) #Get barcodes of spots that are definitely within the tile 

        total = sum(annots['Barcode'].isin(both)) #Check how many are within the annots dataframe (that has been filtered already)
        if(total >= 1): #If at least even 1 underlying spot is in annotated region of interest, label tile
            adata.obs['dataset_sub'].iloc[i] = f'spatial-{interest}'
        else:
            adata.obs['dataset_sub'].iloc[i] = f'spatial-other'
    
    return(adata)

#In this script we 1) Load in pre or post batch normalized adata obj and create umap with dataset labeled, 1.5) Optionally use ingest to do this step faster but not accurate..
#..if we don't know if batch corrected
#2) Import the high/low attn objs and perform KNN on the test set to label the spatial data from train data clusters

if __name__ == "__main__":
    
    #############
    #ADD arguments and variables for whole script
    parser = argparse.ArgumentParser(description = 'Tells us whether to subset the top attention tiles for clustering, or across all tiles')
    parser.add_argument("--annotations", action = "store_true", 
                        help= "Stores if we have annotations for ST data & thus want to label corresponding tiles in post-batch corrected umap")
    args = parser.parse_args()

    home = "/nfs/turbo/umms-ukarvind/"
    res_folder = "hest_fake_ffpe_res"
    #Original p pointed to: both_train_spatial_feats.h5ad, but we can change here to get umap representation of whichever adata obj we want
    p = f"{home}shared_data/bulk_to_spatial_ai/output/molecular_analysis/{res_folder}/all_spatial_labeled.h5ad"  
    pxl_size = 224
    #color = 'dataset' #What I want to color umap by -> this will change if I have an input argument
    color = 'patt'

    ################################
    #Load the tile features from training + spatial data - either pre or post batch correction via combat as specified via path
    adata = ad.read_h5ad(p)
    print(adata)

    #IF we have ST annotations of spatial dataset that we want to label on umap (to compare invasive vs other region features with training features),
    #..assign those labels here
    if(args.annotations):
        print('Assigning tile level annot labels from spot level...')
        #Get annotations over ST spot barcodes
        annots = pd.read_csv(f"{home}shared_data/bulk_to_spatial_ai/data/spatial/visium_paper_samp/visium_annotations.csv") #We just had annotations of visium dataset (1 sample) not hest
        cinfo = annots[annots['Annotation'].isin(['invasive','mixed/invasive'])] #Get the spot barcodes that are only in invasive regions

        #Get ST spot info (x,y coordinates)
        adata_spots = ad.read_h5ad(f"{home}shared_data/bulk_to_spatial_ai/data/spatial/visium_paper_samp/visium_samp.h5ad")
        adata_spots.var['ENSEMBL'] = adata_spots.var_names #Since I used the read_qc function (the one I'd written prev) that sets var names to IDs 
        adata_spots.var_names = adata_spots.var['SYMBOL'] #To match bayesprism output

        #Get tiles from adata obj that have at least 1 underlying invasive spot
        interest = 'invasive'
        adata = tile_annots(adata, adata_spots, annots, pxl_size, interest) #We get an adata obj with new obs column labeling spatial tiles with annots
        print(len(adata[adata.obs['dataset_sub'] == f'spatial-{interest}'].obs_names)) #CONFIRM HOW MANY tiles are over the invasive spots -> 968 invasive spots
        color = 'dataset_sub'


    #Now create umap representation from all data at once
    n_nbs = math.ceil(math.sqrt(len(adata.obs_names)))
    print('starting umap rep')
    #sc.tl.pca(adata, n_comps=200) #Use pca to make plotting more efficient!
    #print('Done w pca')
    sc.pp.neighbors(adata, n_neighbors = n_nbs, use_rep = 'X')
    sc.tl.umap(adata)
    print('plotting first umap')
    sc.pl.umap(adata, color = color, 
               title = 'Spatial dataset tile features',
               save = 'spatial_tile_patts.png')
    
    #adata.write_h5ad(f"{home}shared_data/bulk_to_spatial_ai/output/molecular_analysis/{res_folder}/both_train_spatial_feats_pca.h5ad") #Save again with umap coordinates
    
    #Then for clusters
    #print('plotting train umap')
    #train = adata[adata.obs['dataset'] == 'training']
    #sc.pl.umap(train, color = 'leiden', title = 'Original clusters on training features', save = 'train_all-clusters_visium_paper.png') #Post correction, but since train data hasn't changed this doesn't matter
    
    ########################
    #OR Separate objects to calculate umap coordinates, then combine to visualize and confirm batch norm
    #IF we are sure batch correction is done and works with *complete overlap*, its ok to either use ingest (or do it all at once) since data is in same distrib but before that, *don't use*

    '''
    #Get just train, calc pca and umap
    print('Starting pca/umap on train')
    train = adata[adata.obs['dataset'] == 'training']
    n_nbs = math.ceil(math.sqrt(len(train.obs_names))) #Sqrt of total number of tiles = n_neighbors
    sc.tl.pca(train, n_comps=200) #If computing locally; otherwise we don't know if relationship btwn features is linear so directly using X is probably better
    sc.pp.neighbors(train, n_neighbors=n_nbs, use_rep = 'X_pca')
    sc.tl.umap(train)

    #Get just test
    print('Pca/umap on spatial')
    test = adata[adata.obs['dataset'] == 'spatial']
    n_nbs2 = math.ceil(math.sqrt(len(test.obs_names)))
    sc.tl.pca(test, n_comps=200)
    sc.pp.neighbors(test, n_neighbors=n_nbs2, use_rep = 'X_pca')
    sc.tl.ingest(test, train) #By default maps onto train umap coords. Optionally can specify cluster labels to perform KNN 

    #Combine the two and plot umap to confirm
    print('Both')
    adata_combined = train.concatenate(test)
    sc.pl.umap(adata_combined, color = 'dataset', 
               title = 'Training and spatial data after batch correction',
               save = 'both_combat_norm_nonstand_ref.png')
    
    #CREATE umap for just the train set with clusters as colors to make sure they didn't shift when batch normalizing
    sc.pl.umap(train, color = 'leiden', title = 'Original clusters on training features', save = 'train_batchnorm_nonstand_ref.png')

    '''
    #########################
    #Now use KNN to label tiles from spatial data - load the post batch-correction dataset if not above
    '''
    #start = "/nfs/turbo/umms-ukarvind/"
    #home = f"{start}shared_data/bulk_to_spatial_ai/output/molecular_analysis/visium_results/both_sets_batchnorm_ref.h5ad" #both_sets_batchnorm2 was earlier and both_tiles_train_labeled was with cluster labels as well
    #adata = ad.read_h5ad(home)
    train = adata[adata.obs['dataset'] == 'training']
    test = adata[adata.obs['dataset'] == 'spatial']

    #Use this for KNN
    X_train = train.X
    X_labels = train.obs['leiden']
    # Initialize KNN classifier with k=50 neighbors since we have less spatial data and fuzzier decision boundaries
    knn = KNeighborsClassifier(n_neighbors=50)

    # Train the model
    knn.fit(X_train, X_labels)

    # Make predictions
    y_pred = knn.predict(test.X)

    #Check preds
    unique_patts, counts = np.unique(y_pred, return_counts=True)
    mapping = dict(zip(unique_patts, counts))
    print(mapping)

    #Save test -> which is now still adata obj with tile x batchnorm features, but also has pattern assignments based on KNN using patterns from training dataset.
    #NOTE: This does not have uns spatial saved, ie, the H&E RGB values -> this is saved in the label_and_map_script
    test.obs['patt'] = y_pred
    del(test.obs['leiden']) #Remove the old leiden clustering that was done to try to add as covariate in batch norm
    test.write_h5ad(f'{home}shared_data/bulk_to_spatial_ai/output/molecular_analysis/{res_folder}/all_spatial_labeled_manual.h5ad')
    '''
    