import numpy as np
import matplotlib.pyplot as plt
import json
import anndata as ad
import scanpy as sc
from sklearn.manifold import MDS
from sklearn.preprocessing import OneHotEncoder
from sklearn.neighbors import KNeighborsClassifier
import torch
import torch.nn.functional as F
import pandas as pd
from torch.utils.data import Dataset, DataLoader, Subset
from torchvision import transforms, utils
import os
import pickle
import torch.nn as nn
import math
import slideflow as sf
from slideflow.slide import qc
from slideflow.model import build_feature_extractor
from slideflow.mil import mil_config
from slideflow.mil import train_mil
import sys
sys.path.append("/nfs/turbo/umms-ukarvind/kulkarnr/slideflow_test/attn_expr_project/") #Add the higher up utils folder to our path so we can use it!!
from collections import Counter
from utils import calc_spot_attn, high_attention_spots

#NOTE: Throughout this project we have 2 sets of spot barcodes: Those spots that have cell type proportions, and those that are within a tile 
#NOTE: In this script and also Cside, the 'qc' is whatever GIST does since we are filtering based on spots with cell type proportions

#IN this script, we prep for cell type enrichment. We create/save one large dataframe from all samples with:
#1) All spots' cell type proportions, 2) Whether they are in tiles of pattern i, 3) Their sample label as columns,
#4) If desired, whether the spot is in top __% attn region or not
#So rows are ST spots, columns are (B.cell, T.cell, etc... , pattern 12, sample, top_20%_attn)
#STEPS below: 1) Get all barcodes + barcodes of spots within pattern i, 2) Fill in dataframe columns

if __name__ == "__main__":
    home = '/nfs/turbo/umms-ukarvind/kulkarnr/slideflow_test/slideflow_sammy/'
    samples = ['S1','S2','S4','S5','S6','S7','S8','S9','S10','S11','S12','S13','S14','S15','S16','S17','S18','S19','S20',
                'S21','S22','S24','S25','S26','S27']
    groups = ['C','C','C','Re','Re','Re','Re','R','R','R','R','R','C','C','Re','C','C','C','C','C','C','R','Re','Re','Re']

    #Import cluster label info -> these anndata matrices contain tiles not spots!!
    train = sc.read_h5ad(home + "/Clustering_res/train_ad.h5ad")
    valid = sc.read_h5ad(home + "/Clustering_res/valid_ad_post_label.h5ad")
    all_s = ad.concat([train,valid]) #Should be concatenating on intersection of variables
    print(all_s)

    #Import spot level attention scores over all samples
    p1 = "mil/spot_attention/all_spot_attention.json"
    f = open(home + p1)
    att_info = json.load(f)
    f.close()

    #Get barcodes of spots that are in tiles of certain pattern
    cluster = 12
    indices = {}

    #Go through each sample to get the tile index info we need (so we can later input into calc_spot_attn function to get spots in only these tiles of a certain pattern)
    index = []
    for i,s in enumerate(all_s.obs['sample'].unique()):
        s_att = att_info[s] #The keys of this = all ST spots in this sample that have a tile over it
        names = [k + f"-{s}" for k in list(s_att.keys())]
        index.extend(names) #Here, we add a f"-{sample_name}" to each of these keys. Then in loop below, add a f"-{sample_name}" to each of the keys before indexing as in the 2nd and 4th lines..
        #..in the loop. So we maintain unique barcodes per samples

        #Get the tile indices of pattern of interest in this sample
        temp = all_s[all_s.obs['sample']==s]
        all_indices = temp[temp.obs['leiden'] == cluster].obs.index #These are (tile) indices wrt the entire all_s
        actual_indices = [temp.obs.index.get_loc(c) for c in all_indices] #These are actual (tile) indices (row numbers) within this sample that correspond to pattern
        indices[s] = list(actual_indices)

    #Create dataframe where indices = all ST spot barcodes w tile over it, and columns are pattern, sample, and whether spot is in top 20% attn (added on 9/16)
    cell_types = ['B.cell','T.cell','Dendritic.cell','Ovarian.cancer.cell','Mast.cell','Myeloid.cell','Endothelial.cell','Fibroblast','Plasma.cell']
    fil = 0.20
    df = pd.DataFrame(index = index, columns= cell_types + [f'pattern_{cluster}','sample', f'top_{fil*100}%_attn'])
    df[f'pattern_{cluster}'] = [0] * len(index)
    #Calculate attention of spots that are in pattern 12 (indices) and save to the given dict
    spot_att = calc_spot_attn(home, samples, pxl_size = 299, save_path = "mil/spot_attention/pattern_{cluster}_spot_attn.json", indices = indices)

    print(len(df.index), flush=True)
    #Go through each sample again to fill in the final dataframe
    for i,s in enumerate(all_s.obs['sample'].unique()):
        print(s)
        names = [k + f"-{s}" for k in list(spot_att[s].keys())] #GET barcode names of spots within tiles of pattern of interest, in this sample
        #1) Set pattern info
        if names != []: #Its possible that no tiles belong to pattern i in this sample so confirm this...
            df.loc[names, f'pattern_{cluster}'] = [1] * len(names) #Set the spots that are within tiles of pattern 12 to 1

        #NOTE: Use df.loc to index any row by itself, or to get/set any (row, column). Don't need loc if just need a column. Use iloc if using indices of rows and columns

        #2) Set sample info
        s_att = att_info[s] #The keys of this = all ST spots in this sample that have a tile over it
        names = [k + f"-{s}" for k in list(s_att.keys())]
        df.loc[names,'sample'] = [f'{s}'] * len(names) 
        
        #3) Set cell type proportions and whether a spot is in top attn region, defined by the filter and value parameters below
        p2 = "/nfs/turbo/umms-ukarvind/kulkarnr/Burks_collab/mIF_prior_deconv_results/"
        #NOTE: the high_attention_spots function finds overlap btwn spots w/attention scores and spots with proportions...
        filter = 'top%'
        val = 0.20
        _, adata = high_attention_spots(p2,cell_types, s, groups[i], att_info, filter = filter, value = val) #CAN change based on which filter I want to label!!
        spots = list(set(adata.obs_names) & set(s_att.keys())) #Since adata will have top attn boolean information per spot, but adata.obs_names => from entire sample so find overlap btwn entire sample and the index here
        unique_spots = [l + f"-{s}" for l in spots] #SINCE df has unique barcodes now!!
        #print(np.array(adata.obs.loc[spots, cell_types]).dtype)
        df.loc[unique_spots, cell_types] = np.array(adata.obs.loc[spots, cell_types])
        df.loc[unique_spots, f'top%_{fil*100}_attn'] = list(adata.obs.loc[spots, f'high_attn']) #DON'T need this if we aren't interested in top attn regions for cell neighborhood analysis...
        
        remaining = set(names) - set(unique_spots)  
        df = df.drop(list(remaining))

        '''
        #OLD method to set cell type proportions, except we have a utils func to calculate top attn spots so we use that above
        #LOAD in spot anndata objects from results of deconvolution 
        p = f"/nfs/turbo/umms-ukarvind/kulkarnr/Burks_collab/mIF_prior_deconv_results/{s}_integrated_results.h5ad"
        adata = ad.read_h5ad(p)
        #DROP spots that have nan proportions -> nan's are possible because integrated results adata object is..
        #..originally read in as all spots and then the GIST results are set to obs columns (in mIF_integration... jupyter notebook) 
        rows = set(np.argwhere(np.isnan(adata.obs[cell_types]))[:,0])
        adata = adata[list(set(range(len(adata.obs_names))) - rows), :]
        #Now get the barcodes that have a tile AND cell type proportions (not filtered out)
        props_and_tiles = set(list(s_att.keys())) & set(list(adata.obs_names))
        unique_spots = [k + f"-{s}" for k in list(props_and_tiles)] #SINCE df has unique barcodes now!!
        df.loc[unique_spots, cell_types] =  np.array(adata.obs.loc[list(props_and_tiles), cell_types]) #Fill in all cell type proportions over all spots in sample s..
        #..that have a corresponding tile in general

        #DROP rest of the spots that have a tile, but not proportions because of qc or vice versa because not all spots are covered by tiles...
        remaining = set(names) - set(unique_spots)  
        df = df.drop(list(remaining))
        '''

    
    #NOTE: We also need this dataframe to identify cell type neighborhoods
    df.to_csv(home + "/Clustering_res/mixed_effect_ct_enrichment/aggregate_pattern12.csv")

    