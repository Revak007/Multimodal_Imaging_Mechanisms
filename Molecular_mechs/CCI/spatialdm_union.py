from asyncio import staggered
import os
import select
from venv import create
import numpy as np
import pandas as pd
import anndata as ad
import spatialdm as sdm
from spatialdm.datasets import dataset
import spatialdm.plottings as pl
import matplotlib.pyplot as plt
print("SpatailDM version: %s" %sdm.__version__)
import scanpy as sc

from spatialdm.diff_utils import *
import seaborn as sns
import json
from itertools import zip_longest
import math
from matplotlib.cm import hsv

#import holoviews as hv
#from holoviews import opts, dim
#from bokeh.io import output_file, show
#from bokeh.plotting import figure
#from bokeh.io import export_svg, export_png
#from bokeh.layouts import gridplot
from scipy.sparse import csc_matrix


#In this file, I identify spatial co-expression in regions belonging to pattern of interest vs rest of tissue for all samples
#For samples that don't have any spots assigned to patt of interest, we just skip them in that patt specific analysis

#Before running, make sure to create same dir structure - with folder per pattern and rest of tissue -> per sample -> w/saved global stats. 
#We are also saving 2 lists of union of pairs - patt of interest, rest of region - within the pattern and rest of tissue folders


def run_lr_one(slide, s, region = [False], l = 1.2, n_neighbors=8, p = "/nfs/turbo/umms-ukarvind/shared_data/bulk_to_spatial_ai/output/molecular_analysis/spatialdm_res/13/"):
    '''This function will run spatialDM on the region of interest as specified in region parameter. Note: can change n_neighbors based on spot resolution 
    ..(8 neighbors is at the 'edge' of 200 um dist btwn spots since signaling is btwn 100-200 um)

    Arguments:
    slide: adata object of 1 full slide
    s: sample name
    region: name of region if only doing that analysis (like 13) - make it list format! So either pattern of interest, or all other patterns (rest of tissue)
    n_neighbors: how many neighbors (for rbf kernel) 
    l: This is the radial basis kernel parameter (in the denominator of negative exponential that is the weight, so smaller = less weight for closer spots). We want this to be small..
    ..for low resolution spots so we by default set it at 1.2 -> should corresponding to only considering spot itself for 100 micron diam spots

    '''

    #First make adata.raw have counts, and .X matrix have log normalized expression as needed
    if('counts' in slide.layers.keys()): #If there is a separate counts layers, assume some kind of normalization done already, so then make X be that counts layer and re-normalize. Otherwise just normalize using log transform
        slide.X = slide.layers['counts'].copy()
    slide.raw = slide
    sc.pp.normalize_total(slide, target_sum=1e4) #log-normalized expression in adata.X
    sc.pp.log1p(slide)
    print('Done with transform')

    name = 'all' #For print statement later; whether we are looking at all spots or only ivy region
    if region[0] != False:
        slide = slide[slide.obs['patt'].isin(region),:] #GET all spots only from this ivy region
        #s_keys = list(slide.uns['spatial'].keys())
        #s_spatial = np.array(s_keys)[i]
        #slide.uns['spatial'] = {s_spatial: slide.uns['spatial'][s_spatial]}
        if len(region) > 1:
            name = 'rest'
        elif len(region) == 1:
            name = f"patt-{region[0]}"

    if (len(slide.obs_names) < n_neighbors): #If there aren't enough spots in ivy region...
        print(f'Sample {s} does not have enough spots in region {name}. Skipping this sample in union analysis')
        return(slide)
    
    slide.var_names_make_unique()
    sdm.weight_matrix(slide, l=1.2, n_neighbors=n_neighbors, single_cell=False) # weight_matrix by rbf kernel
    #plt.scatter(slide.obsm['spatial'][:,0], slide.obsm['spatial'][:,1],
     #       c=slide.obsp['weight'].A[50]) #PLOT to check!
    #plt.show()
    sdm.extract_lr(slide, 'human', min_cell=5)      # find overlapping LRs from CellChatDB
    sdm.spatialdm_global(slide, 1024, specified_ind=None, method='z-score', nproc=32)     # global Moran selection
    sdm.sig_pairs(slide, method='z-score', fdr=True, threshold=0.1)     # select significant pairs
    print('global pairs done')
    sdm.spatialdm_local(slide, n_perm=1024, method='z-score', specified_ind=None, nproc=32)     # local spot selection
    print('local spot scores done')
    sdm.sig_spots(slide, method='z-score', fdr=False, threshold=0.1)
    print('all done')

    if (p != False):
        save_path = p + f"{name}/{s}/"
        isExist = os.path.exists(save_path) #Check if save dir exists; make it if not
        if not isExist:
            os.makedirs(save_path)
        save_lr_info(slide, s, save_path)

    return(slide)


def make_int(ad):
    for s in ad:
        s.obsm['spatial'] = s.obsm['spatial'].astype('int')
        s.obs['in_tissue'] = s.obs['in_tissue'].astype('int')
        s.obs['array_row'] = s.obs['array_row'].astype('int')
        s.obs['array_col'] = s.obs['array_col'].astype('int')
    return(ad)

def ct_info(ad, ct):
    '''ad is list of anndata objects representing samples. ct is list of all cell types (that are obs variables)'''
    for s in ad:
        s.obsm['celltypes'] = s.obs[ct]
    return(ad)

def save_lr_info(st,i,path):
    df = st.uns['global_res']
    df.to_csv(path + f'{i}_global-LR-res.csv')
    df = st.uns['selected_spots']
    df = pd.DataFrame(df)
    df.to_csv(path + f'{i}_local-LR-spots.csv')
    
    df = st.uns['local_z']
    df = pd.DataFrame(df)
    df.to_csv(path + f'{i}_local-LR-z.csv')
    df = st.uns['local_z_p']
    df = pd.DataFrame(df)
    df.to_csv(path + f'{i}_local-LR-z_p.csv')

def select_slide(adata, sid, s = 0, s_col='sample'):
    r""" This function selects the data for one slide from the spatial anndata object.

    :param adata: Anndata object with multiple spatial experiments
    :param sid: name of selected experiment/sample
    :param s: number of selected experiment/sample
    :param s_col: column in adata.obs listing experiment name for each location
    """

    slide = adata[adata.obs[s_col].isin([sid]), :]
    s_keys = list(slide.uns['spatial'].keys())
    s_spatial = np.array(s_keys)[s]

    slide.uns['spatial'] = {s_spatial: slide.uns['spatial'][s_spatial]}

    return slide

def select_ivy_slide(adata, sid, ivy = 'ivy_CT', s=0, s_col='sample'):
    slide = adata[adata.obs[s_col].isin([sid]), :]
    slide = slide[slide.obs['IVY_label'] == ivy,:] #GET all spots only from this ivy region
    s_keys = list(slide.uns['spatial'].keys())
    s_spatial = np.array(s_keys)[s]

    slide.uns['spatial'] = {s_spatial: slide.uns['spatial'][s_spatial]} #Be careful - when plotting in the future, not all spots will be in actual X matrix...
    #..so won't be able to plot all of it. 

    return slide


def save_dicts(dicts,names, p):
    '''Dicts should be a list of dictionaries, names should be list of names each corresponding to a description of the dictionary'''
    for i,info in enumerate(dicts):
        # create json object from dictionary
        json_str = json.dumps(info)
        # open file for writing, "w" 
        f = open(f"{p}{names[i]}_only_sig_pairs.json","w")
        # write json object to file
        f.write(json_str)
        # close file
        f.close()


if __name__== "__main__":

    #Load in all samples (with patt and deconv info)
    home = "/nfs/turbo/umms-ukarvind/"
    res = "hest_fake_ffpe_res"
    path = f"{home}shared_data/bulk_to_spatial_ai/output/molecular_analysis/{res}/broad_subref/all_spot_patts_deconv.h5ad"
    all_s = ad.read_h5ad(path)
    samples = all_s.obs['sample'].unique()

    #Change based on region of interest
    interest = '13'

    #Save union info to dataframes with rows being final LR pairs and cols are p-values, zscores for each sample -> need to find all LR pairs in union first
    patt_union = []
    rest_union = []
    p = f'{home}shared_data/bulk_to_spatial_ai/output/molecular_analysis/spatialdm_res/{res}/{interest}_llm/' #Path to save LR pair info
    if not os.path.exists(p):
        os.makedirs(p)
        print(f'Path to save created at {p}')
    neighbors = 10 #How many minimum spots we need to calculate spatial co-exp

    for i,s in enumerate(samples):
        temp = all_s[all_s.obs['sample'] == s] #Get this sample adata obj

        #FOR specific regions check I have saved results
        '''
        if os.path.isfile(p + f"{p}/patt-{interest}/{s}/{s}_global-LR-res.csv"): #If I have saved results already for pattern reg, read them in 
            patt_df = pd.read_csv(p + f"{p}/patt-{interest}/{s}/{s}_global-LR-res.csv")
            patt_sig_i = list(patt_df[patt_df['selected'] == True]['Unnamed: 0'])
            print(len(patt_sig_i)) #Double check
        elif os.path.isfile(p + f"{p}/rest/{s}/{s}_global-LR-res.csv"):
            rest_df = pd.read_csv(p + f"{p}/rest/{s}/{s}_global-LR-res.csv")
            rest_sig_i = list(rest_df[rest_df['selected'] == True]['Unnamed: 0'])
            print(len(patt_sig_i)) #Double check
        '''

        #Otherwise calculate spatial co-exp via spatialdm for patt and nonpatt regions
        #else:
        pattern = temp[temp.obs['patt'] == interest]
        rest = temp[temp.obs['patt'] != interest]
        print(s)
        print(temp)
        print(pattern)
        print(rest)
        
        #Run spatial coexp; set p = False if we don't want to save lr info
        pattern = run_lr_one(pattern, s, region = [interest], n_neighbors = neighbors, p = p) 
        rest = run_lr_one(rest, s, region = list(set(all_s.obs['patt'].unique()) - set([interest])), n_neighbors = neighbors, p = p)

        if "global_res" not in pattern.uns_keys():
            patt_sig_i = None
        else:
            patt_sig_i = list(pattern.uns['global_res'][pattern.uns['global_res'].selected == True].index)
            patt_union = list(set(patt_union) | set(patt_sig_i))
        if "global_res" not in rest.uns_keys():
            rest_sig_i = None
        else:
            rest_sig_i = list(rest.uns['global_res'][rest.uns['global_res'].selected == True].index)
            rest_union = list(set(rest_union) | set(rest_sig_i))
    
    print(patt_union)
    print(rest_union)
    #Save region specific unions across tissue
    np.save(p + f'patt-{interest}_union_fixed.npy', patt_union)
    np.save(p + f'rest_union_fixed.npy', rest_union)

    ############


 