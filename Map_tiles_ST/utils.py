import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import anndata as ad
import warnings
import math
import json
import slideflow as sf

def check_and_assign_clust(s, adata, spatial_adata, spot_cluster, pxl_size, range_tiles = [], interest = '13'):
    '''Helper function to do the actual spot-level cluster labels -> goes through every tile in this sample, determines spot(s) within the tile, tracks how many tiles..
    ..of each cluster encompass it. In the end, assigns majority cluster of tile(s) to spot
    
    Arguments:
    s: Name of sample
    adata: This adata obj should have tile x features for sample of interest, with x and y center coords of tile saved
    spatial_data: This adata obj should have spots x genes for sample of interest
    spot_cluster: This is the dict we want to save all spot-level cluster info to. PER sample, it should have -> {spot_1: {'tile_num': 3, 'patts': ['2','1','8']}, spot_2: etc...}
    pxl_size: How big the tile is (assuming square, height & width)
    range_tiles: This should be list of tile indices to go through; if empty just go through all
    interest: This is pattern of interest for alternative labeling. IF a spot is overlaid by @ least 1 tile with this pattern, we assign spot to that pattern and assign all other spots to..
    ..label of 'other'. SO the final adata object will have both majority vote pattern labels per spot (reducing false positives)..
    ...and the patt of interest labels (reducing false negatives) for later use

    This function returns updated spatial_data object with updated majority pattern assignment per spot and updated spot_cluster dict
    '''

    #Get all spot coordinates
    spot_x = spatial_adata.obs['pxl_col_in_fullres']
    spot_y = spatial_adata.obs['pxl_row_in_fullres']

    #Create new label in adata object for patt of interest if we want
    if(interest != None):
        spatial_adata.obs['alt_patt'] = ['NA'] * len(spatial_adata.obs_names)

    #Create one dataframe with spot (x,y) coords
    spots = pd.DataFrame({'x': list(spot_x), 'y': list(spot_y)})
    spots.index = spatial_adata.obs_names

    if(range_tiles == []):
        range_tiles = np.arange(len(adata.obs_names))
    
    for i in range_tiles: #For each tile...
        x = adata.obs['x'].iloc[i] #X center coord of tile
        y = adata.obs['y'].iloc[i] #Y center coord of tile
        x_range = (x - (pxl_size)/2, x + (pxl_size)/2)
        y_range = (y - (pxl_size)/2, y + (pxl_size)/2)
        within_x = spots.loc[(spots['x'] >= x_range[0]) & (spots['x'] <= x_range[1])] #Find spots in x range of tile
        within_y = spots.loc[(spots['y'] >= y_range[0]) & (spots['y'] <= y_range[1])]
        both =  list(set(within_x.index) & set(within_y.index)) #Get barcodes of spots that are definitely within the tile 
        #print(spots[spots['barcode'].isin(both)])

        #IF tile has no spots (is not in tissue, though we did background vs foreground so most should be), continue
        if both == []:
            continue

        #Get pattern that this tile belongs to
        patt = adata.obs['patt'][i] #Shd be string but just in case use f string below

        #Then go through all these spots and add attention score & tile count to dictionary
        for b in both:
            if b in spot_cluster[s].keys():
                spot_cluster[s][b]['tile_num'] += 1
                spot_cluster[s][b]['patts'].append(patt) #This is list of patterns of tiles overlaying this spot

            else:
                spot_cluster[s][b] = {'tile_num':1, 'patts': [f'{patt}']}

        
    #Now assign majority cluster to each spot using this dict info
    #ALSO create new label for patt of interest to include 'edge cases' of spots where only a fraction may belong to a pattern - edge of region

    for sp in spot_cluster[s].keys():
        unique_patts, counts = np.unique(spot_cluster[s][sp]['patts'], return_counts=True)
        idx = np.argmax(counts) #Will return first index of max counts (if for ex, 2 patts are tied for being majority)
        spot_patt = unique_patts[idx]
        spatial_adata.obs.loc[sp, 'patt'] = spot_patt #Instead of spatial_adata.obs['patt'].loc[sp]

        #Additional alt label(s)
        if(interest != None):
            if (interest in spot_cluster[s][sp]['patts']):
                spatial_adata.obs.loc[sp, 'alt_patt'] = interest
            else:
                spatial_adata.obs.loc[sp, 'alt_patt'] = 'other'

    #Remove spots that still have 'NA' label -> these don't have any overlaying tiles
    spatial_adata = spatial_adata[spatial_adata.obs['patt'] != 'NA']

    return(spatial_adata, spot_cluster)



