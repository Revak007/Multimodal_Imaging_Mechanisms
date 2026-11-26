import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import anndata as ad
import warnings
import math
import json
import slideflow as sf

def high_attention_spots(p2, ct, s, group, att_info, filter = 'median', value = 0):
    '''Create anndata object of just the cell type compositions for high attention spots from full object + attention info
    Arguments: 
    p2: Path to deconv results 
    ct: List of cell types
    s: Sample name, ex 'S1'
    group: Group for this sample
    att_info: Dict of {'S1': {Barcode1: [attention, num tiles], Barcode2: [attention, num tiles]}, 'S2': {etc...}}
    filter: How we want to filter spots. Options are: 'median', 'quart3', 'top%'
    value: If filter is top%, this represents what the percentage is that we want (between 0 and 1)
    
    Returns both the new filtered (with only top% attn spots) adata object of cell type compositions as X, and the...
    ...filtered adata (with spots that have attn score + deconv results) of gene exp as X with..
    ...f'{filter}_{value*100}' column specifying which spots are included in analysis

    '''

    #1) First load in actual counts & deconv result matrix
    adata = ad.read_h5ad(p2 + f"{s}_integrated_results.h5ad")
    new_ad = ad.AnnData(adata.obs[ct]) #Create adata matrix of just the cell type compositions
    new_ad.obs = adata.obs #[list(set(ad.obs.columns) - set(ct))] #Don't include cts if we don't want to
    new_ad.uns = adata.uns
    new_ad.obsm = adata.obsm
    rows = set(np.argwhere(np.isnan(new_ad.X))[:,0]) #spots with NaN compositions -> these NaN's are possible because the integrated results adata object is..
    #..originally read in as all spots and then the GIST results are set to obs columns (in mIF_integration... jupyter notebook) 

    new_ad = new_ad[list(set(range(len(new_ad.obs_names))) - rows), :] #Keep all non-NaN spots only
    #print(np.argwhere(np.isnan(new_ad.X))) #To confirm
    new_ad.obs['group'] = [group] * len(new_ad.obs_names) #Assign to patient group

    #2) Now get the barcodes and filter original adata to only keep spots with attn scores + deconv results
    barcodes = np.array(list(att_info[s].keys()))
    scores = np.array([pair[0] for pair in att_info[s].values()])
    both = np.array(list(set(new_ad.obs_names) & set(barcodes))) #FIND the barcodes that are in new_ad (not NaN's for deconv) & have attention scores!
    both_scores = scores[np.argwhere(np.isin(barcodes, both)).tolist()].flatten()
    adata = adata[both]

    #3) If filtering based on top 5% of spots, calculate this. Number of spots here will be about equal per sample if total num is ~equal over samples..
    #..as opposed to quartile based filtering
    #NOTE: These top 5% should be same after normalization too 
    if(filter == 'top%'): 
        num = math.ceil(len(scores) * value) #How many spots to pick
        print(f"{s} has {num} spots in top {value*100}%")
        indices = np.argsort(scores)[-num:]
        both = np.array(list(set(new_ad.obs_names) & set(barcodes[indices])))
        both_scores = scores[np.argwhere(np.isin(barcodes, both)).tolist()].flatten() #Get only the scores for barcodes in top 5%

    if(filter == 'median'):
        threshold = np.median(scores)
    elif(filter == 'quart3'):
        threshold = np.quantile(scores, 0.75)
    else: #If we are filtering based on top 5%, we don't have a number threshold
        threshold = 0
    both = both[both_scores > threshold] #IF thresholding too (or instead of top 5%), get the thresholded scores
    #Filter new_ad to only keep the ones with top% attention
    new_ad = new_ad[both, :] 

    #4) Add new columns to obs in original adata to record attention scores and the spots that are "top% attention", and return this
    adata.obs[f'{filter}_{value*100}'] = [False] * len(adata.obs_names) #Used to be called 'high_attn'
    adata.obs[f'{filter}_{value*100}'][both] = [True] * len(both)
    adata.obs['attn'] = [0] * len(adata.obs_names)
    all_bs = list(set(new_ad.obs_names) & set(barcodes)) #Get the original intersection of spots in adata + having attention scores (before thresholding/filtering)
    all_s = scores[np.argwhere(np.isin(barcodes, all_bs)).tolist()].flatten()
    adata.obs['attn'][all_bs] = all_s  #Save original attention scores for ALL spots that are in the adata matrix + have attention scores

    #Save min-max scaled attention scores (normalized scores) so we can use them downstream IF needed
    rang = max(all_s) - min(all_s)
    new_scores = (all_s - min(all_s))/rang
    adata.obs['normalized_attn'] = [0] * len(adata.obs_names)
    adata.obs['normalized_attn'][all_bs] = new_scores
    #adata.obs['attn'][both] = [att_info[s][b][0] for b in both]

    return(new_ad, adata)

def check_and_cal_attn(s, range_tiles, full_att, tf, spot_att, pxl_size, spots, spot_x, spot_y, diam):
    '''Helper function to do the actual spot-level attention calculation -> goes through every tile in this sample, determines spots within the tile, and adds up..
    ..attn scores
    Arguments:
    s: Sample name
    range_tiles: This should be list of tile indices to go through
    full_att: This should be list of attention scores over all tiles in sample
    tf: This should be already read in tfrecord file
    spot_att: This is the dict we want to save all spot-level attn info to
    pxl_size: How big the tile is (assuming square, height & width)
    spots: This is pandas dataframe of tile coordinates
    spot_x: This is pandas series of x coords
    spot_y: pandas series of y coords
    diam: Diameter of a spot

    This function returns updated spot_att dictionary
    '''
    
    for i in range_tiles: #For each tile... #8/1: Rewrite this part so we can pass in the tiles in anndata object, not just read from tfr
        attn = full_att[i] #Attention value
        x = tf[i]['loc_x'] #X center coord of tile
        y = tf[i]['loc_y'] #Y center coord of tile
        x_range = (x - (pxl_size)/2, x + (pxl_size)/2)
        y_range = (y - (pxl_size)/2, y + (pxl_size)/2)
        #print(x,y, x_range, y_range)
        within_x = spots.loc[(spot_x >= x_range[0]) & (spot_x <= x_range[1])] 
        within_y = spots.loc[(spot_y >= y_range[0]) & (spot_y <= y_range[1])]
        both =  list(set(within_x['barcode']) & set(within_y['barcode'])) #Get barcodes of spots that are definitely within the tile 
        #print(spots[spots['barcode'].isin(both)])

        #Now get barcodes of spots that are at least *partway* in the tile -> WE CAN comment out this whole part and just include 'both' if we don't want to include spots that are <halfway in the tile! 
        #First, get spots only beyond tile but still within either x or y ranges
        within_x = within_x.drop(within_x[within_x['barcode'].isin(both)].index) 
        within_y = within_y.drop(within_y[within_y['barcode'].isin(both)].index) 

        #Second, check which spots in the x range are partway into the tile (in y direction)
        y_bottom_edge = within_x['pxl_row_in_fullres'] + (diam/2) # get bottom edge y coords of squares that embed a spot
        y_top_edge = within_x['pxl_row_in_fullres'] - (diam/2) #get top edge y coords of squares that embed a spot
        vertical = list(within_x['barcode'][(y_bottom_edge >= y_range[0]) & (y_bottom_edge <=y_range[1])])
        vertical.extend(list(within_x['barcode'][(y_top_edge >= y_range[0]) & (y_top_edge <=y_range[1])]))

        #Third, check which spots in y range are partway into the tile (in x direction)
        x_right_edge = within_y['pxl_col_in_fullres'] + (diam/2) # get right edge y coords of squares that embed a spot
        x_left_edge = within_y['pxl_col_in_fullres'] - (diam/2) #get left edge y coords of squares that embed a spot
        horiz = list(within_y['barcode'][(x_right_edge >= x_range[0]) & (x_right_edge <=x_range[1])])
        horiz.extend(list(within_y['barcode'][(x_left_edge >= x_range[0]) & (x_left_edge <=x_range[1])]))
        #print('In x range')
        #print(vertical)
        #print('In y range')
        #print(spots[spots['barcode'].isin(horiz)])

        #Extend the 'both' list to include spots partway in tile too
        if vertical != []:
            both.extend(vertical)
        if horiz != []:
            both.extend(horiz)

        #IF tile has no spots (is not in tissue, though we did background vs foreground so most should be), continue
        if both == []:
            continue

        #Then go through all these spots and add attention score & tile count to dictionary
        for b in both:
            if b in spot_att[s].keys():
                spot_att[s][b][0] += attn #Add attention of this tile to the attn of this ST spot
                spot_att[s][b][1] += 1 #Add 1 to tile counts 
            else: #If not already a key in the dict, create it 
                spot_att[s][b] = [attn, 1] #Since tuples are immutable, make list
    
    #For each ST spot, divide the total attention score by number of tiles which we considered in calculating that attn score
    for k in spot_att[s].keys():
        spot_att[s][k][0] = spot_att[s][k][0] / spot_att[s][k][1]  
    
    return(spot_att)



def calc_spot_attn(home, samples, pxl_size, 
                   matrix_path = "/nfs/turbo/umms-ukarvind/shared_data/sammy_visium_data/", 
                   save_path = "mil/spot_attention/all_spot_attention.json",
                   indices = {}):
    ''' Calculate attention per ST spot by averaging over attention scores from all tiles encompassing the spot 
    Arguments:
    home: Home directory of slideflow project (where we have mil, tfrecords folder, etc)
    samples: List of names of samples
    pxl_size: How big a tile is (assuming square tiles)
    matrix_path: Path to where the original spaceranger output is stored; in this path directory should be {sample dir}/outs/spatial/etc, 
    save_path = Within home directory, the name of json file to which we want to save the spot attention scores (and number of tiles) over each sample
    indices = Dict where per sample, we have list of indices of the tiles that we are considering in our analysis, if not all tiles (ex, indices of tiles belonging to pattern 12)
    print_st_barcodes = If this variable is True, this function returns a list of all the ST barcodes within the tiles (either ALL tiles or the specified indices tiles)

    Returns: 
    Spot_att dictionary and saves it as json to 'mil' folder (assuming multiple instance learning model)'''

    spot_att = {}

    for s in samples:
        print(s)
        spot_att[s] = {} #To store barcodes and attentions for this samples
        full_att = np.load(home + f"mil/weighted_tile_attention/weighted_attention_{s}.npz")['arr_0'] #1D array giving attention per tile...
        #..in same order as tfrecords since they likely use tfrecords to get tile x feature matrix to pass into attention and then prediction network during evaluation
        tfr = home + f"tfrecords/299px_224um/{s}.tfrecords"
        tf = sf.TFRecord(tfr) #For tile coordinates

        spots = pd.read_csv(f"{matrix_path}{s}/outs/spatial/tissue_positions_list.csv") #For spot coordinates
        spot_x = spots['pxl_col_in_fullres']
        spot_y = spots['pxl_row_in_fullres']

        conv = f"{matrix_path}{s}/outs/spatial/scalefactors_json.json"
        f = open(conv)
        info = json.load(f)
        diam = info['spot_diameter_fullres'] #Spot diameter in pixels
        f.close()

        #IF we specified a list of tile indices, iterate over those indices. Otherwise just over the total number of tiles in sample
        if(indices == {}):
            range_tiles = range(len(tf))
        else:
            range_tiles = indices[s]

        spot_att = check_and_cal_attn(s, range_tiles, full_att, tf, spot_att, pxl_size, spots, spot_x, spot_y, diam)
    
    # Convert and write spot_attn dict (over ALL SAMPLES!!) to JSON file
    #Original: "mil/spot_attention/all_spot_attention.json"
    with open(home + save_path, "w") as outfile: 
        json.dump(spot_att, outfile)

    return(spot_att)

