import numpy as np
import matplotlib.pyplot as plt
import json
import anndata as ad
import scanpy as sc
from sklearn.manifold import MDS
from sklearn.preprocessing import OneHotEncoder
from sklearn.neighbors import KNeighborsClassifier
from sklearn.metrics import silhouette_score, davies_bouldin_score #Needed when evaluating how many neighbors to use in KNN graph construction before leiden clustering
from sklearn.metrics.pairwise import pairwise_distances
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
from collections import Counter
import utils as ul #Ours
import argparse
import multiprocessing


#In this script, to be run after classify.py -> calculate_tile_attention.py, we identify patterns via leiden clustering (either clustering a subset of tiles or all the tiles across samples)

def cluster(n_neighbors, adata, distances=False, score = False, top_attn_subset = True, low_attn_subset=False, self_attn=True, save=True):
    '''This function performs leiden clustering for n_neighbors for given data features
    By default, it assumes we are working with top attn tiles from self attn trained model and want to save umap but not calculate any metric (no sweep)

    Arguments:
    n_neighbors: How many neighbors we want in KNN graph for downstream clustering
    adata: X is tile x feature
    distances: Pairwise distance matrix (tile x tile) using tile features to calculate silhouette score; if don't want to calculate its false by default
    score: Whether we want to calculate a metric for this clustering - options are silhouette, davies, and False by default 
    top_attn_subset: Whether the adata object contains tiles from top attn regions across slides
    low_attn_subset: Whether the adata object contains tiles from the remaining (low attn) regions across slides
    self_attn: Whether our model is trained on feature embeddings after self attn
    save: Whether we want to save sample umaps or not (usually not when sweep n_nbs)'''

    print(f'Number of neighbors is {n_neighbors}', flush=True)
    sc.pp.neighbors(adata, n_neighbors = n_neighbors, use_rep = 'X') #Use the original feature vectors in X to cluster
    sc.tl.umap(adata)

    if save: 
        if top_attn_subset:
            save_p = f"Attention subset {args.subset} features_neighbors={n_neighbors}_selfattn={self_attn}.png"
        elif low_attn_subset:
            save_p = f'Low attn subset features_neighbors={n_neighbors}_selfattn={self_attn}.png'
        else:
            save_p = f'All tiles features_neighbors={n_neighbors}_selfattn={self_attn}.png'

        sc.pl.umap(adata, 
                   color="sample", 
                   size=2, #Setting a smaller point size to get prevent overlap
                   save = save_p #Include specific percent of attn spots we're considering if we want!
                )

    #Run leiden clustering
    print('starting leiden clustering', flush=True)
    sc.tl.leiden(adata, flavor = "igraph", n_iterations=2)
    print(len(adata.obs['leiden'].unique()), flush=True) #See how many clusters there are when evaluating how many neighbors to choose...

    if(score == 'silhouette'):
        score = silhouette_score(distances, adata.obs['leiden'])
        print(f'Mean silhouette score over all data points is {score}', flush=True) #See what score is for this n_neighbors value
        return(adata, score)
    elif(score == 'davies'):
        score = davies_bouldin_score(adata.X, adata.obs['leiden'])
        print(f'Davies boulding score is {score}', flush=True)
        return(adata, score)
    else:
        return(adata)
    


if __name__ == "__main__":

    home = "/nfs/turbo/umms-ukarvind/shared_data/bulk_to_spatial_ai/output/Yale_trastuzumab_response_cohort/"
    tfrecords_p = "tfrecords/224px_154um"

    #Use command line to specify whether we want to subset, what percent attention, and accordingly subset
    #IF we want to cluster subset, use the get top attn func to subset adata before clustering
    parser = argparse.ArgumentParser(description = 'Tells us whether to subset the top attention tiles for clustering, or across all tiles')
    # Add arguments
    #Just set --subset in the command to set the variable to True
    parser.add_argument("--subset", action = "store_true", help="Stores whether we want to subset the tiles per sample based on some criteria or cluster across all tiles")
    parser.add_argument("--percent", type = float, help = 'Give percent (in decimal) if subset is true above')
    parser.add_argument("--low_attn_cluster", action = "store_true", help = "Stores whether or not user wants to cluster 'low' attention regions as well")
    parser.add_argument("--self_attn", action = "store_true", help = 'Stores whether we are using model results trained with self attention mechanism')
    args = parser.parse_args()

    #Create adata obj based on bag features
    if args.self_attn:
        weights_path = home + "mil/weighted_tile_self_attn/" #Change this (and location of bag features) below based on which method I'm using to extract features
    else:
        weights_path = home + "mil/weighted_tile_attention/"

    #Get sample names
    names = os.listdir(home + tfrecords_p) #Path to our tfrecord files (one per sample)
    samples = []
    for n in names: #Get just sample names
        if(n.endswith('.npz') or n.endswith('.tfrecords')):
            samples.append(n.split(".")[0])
    samples = list(set(samples))
    adata = ul.concat_tensors(samples, home + "bags/") #.X of this object is tiles x features (over all tiles across all samples)
    print(adata)


    #Implement the conditional check
    if args.subset and not args.percent:
        # If --subset is set but --percent is missing, print an error and exit
        print("Error: --percent is required when --subset is set.")
        sys.exit(1)

    elif args.subset and args.percent:
        print(f"Top percent for attention: {args.percent}")

        #COULD either make it as a second required input or just make user input it at the start which is easier for slurm jobs
        #add_input = input('Do you want to cluster the remaining attention regions?')
        #args.value = add_input

        print('Subsetting...')
        if not args.low_attn_cluster:
            adata = ul.get_top_attention_all(adata, home, weights_path, samples, percent = args.percent)
        else:
            print('Clustering low attn regions')
            all_s = adata.copy()
            adata = ul.get_top_attention_all(adata, home, weights_path, samples, percent = args.percent)
            remaining = all_s[list(set(all_s.obs_names) - set(adata.obs_names)),:] #Also get the 'low' attn spots so we can save this cluster if desired
            print(remaining)

            #Sweep to find best n_nbs for the remaining spots + do clustering here since below will do adata clustering regardless of subset or not
            '''
            dists = pairwise_distances(remaining.X)
            scores = []       
            for n_neighbors in [400, 700, 1000, 1500]:
                _,score = cluster(n_neighbors, remaining, dists, score = 'davies', top_attn_subset=False, low_attn_subset=True, save=False)
                scores.append(score)
            print(scores)
            '''
            #OR just run for 1 n_nbds
            n_neighbors = 1200
            score, adata2 = cluster(n_neighbors, remaining, distances=False, score=False, top_attn_subset= False, low_attn_subset= True, self_attn=args.self_attn)

            #Save anndata object - first make it 1-indexed, not 0-indexed 
            adata2.obs['leiden'] = adata2.obs['leiden'].astype('int') #Change the cluster assignments to be ints instead of strings to be able to add 1
            adata2.obs['leiden'] = adata2.obs['leiden'] + 1 
            adata2.write_h5ad(home + f"Clustering_res/low_attn_{1-args.percent}_nbs={n_neighbors}_selfattn={args.self_attn}.h5ad") #Change file name as desired. This will save adata obj of tiles x features, with labeled clusters, of just bottom attn tiles


    ########################
    #RUN leiden clustering on adata (whether top attn or all data)
    #OPTIONAL first step: run PCA if very high dimensional data. For us, 2048 dimensions is ok so not needed
    #sc.tl.pca(adata)
    #Investigate the variance explained by each PC -> the below function will plot variance ratio, which is rly just ratio of eigenvalue of PC i / sum of eigenvalues..
    #..since eigenvalue of covariance matrix represents amount of variance explained by that PC
    #sc.pl.pca_variance_ratio(adata, n_pcs=50, log=False)

    #Get pairwise distance matrix for calculating silhouette score later
    #print('Calculating dist matrix')
    #distances = pairwise_distances(adata.X) #Since we made adata ourselves and the .X is a np array, not sparse matrix

    #Create KNN graph and plot umap showing patch features in 2D
    print('starting to calculate neighbors')

    #Note: For 40 neighbors, silhouette score was -0.04 -> close to 0 means clusters are more blurry; points are similar distances from their own clusters' points and nearest neighboring cluster
    #Scores were -0.023, -0.020, -0.01 for 50,60 and 70 neighbors respectively. 
    #Scores are -0.01, 0.007, 0.009, 0.0035 for 150, 250, 350, and 450 neighbors respectively 
    #Scores are 0.009, 0.023, and 0.018 for 700, 1200, and 1700 neighbors respectively
    #Scores are 0.021, 0.012, 0.008, 0.015, -0.002, 0.016 for 2200, 2700, 3200, 3700, 4200, and 4700 respectively
    #Look at scores for below sweep, otherwise go with 1200 -> use exact reasoning as in notes when explaining parameters in paper

    #Sweep n_neighbors of interest to calculate silhouette score
    '''
    scores = []       
    for n_neighbors in [500, 700, 1000, 1200, 1800, 3000, 4000]:
        _,score = cluster(n_neighbors, adata, score = 'davies', save = False)
        scores.append(score)
    print(scores)
    '''

    #Once n_neighbors decided, run once
    
    n_neighbors = 1200
    adata = cluster(n_neighbors, adata, distances=False, score=False)
    
    #Save anndata object - first make it 1-indexed, not 0-indexed 
    adata.obs['leiden'] = adata.obs['leiden'].astype('int') #Change the cluster assignments to be ints instead of strings to be able to add 1
    adata.obs['leiden'] = adata.obs['leiden'] + 1 

    #PLOT with cluster assignments starting from 1 indexing!
    adata.obs = adata.obs.astype({'leiden': 'str'}) #Convert back to str to be able to plot with correct legend 
    sc.pl.umap(adata, color=["leiden"], save = f"Features_w_subset={args.subset}_nbs={n_neighbors}_selfattn={args.self_attn}.png") #Now plot with cluster assignments
    adata.obs = adata.obs.astype({'leiden': 'int'}) 
    if(args.subset):
        adata.write_h5ad(home + f"Clustering_res/top_attn_{args.percent}_nbs={n_neighbors}_selfattn={args.self_attn}.h5ad") #Change file name as desired. This will save adata obj of tiles x features, with labeled clusters, of just top attn tiles over all samples
    else:
        adata.write_h5ad(home + f"Clustering_res/all_data_nbs={n_neighbors}_selfattn={args.self_attn}.h5ad") #Change file name as desired
    
    
    ############################
    #Create composition matrices for responder and non-responder groups
    #if(args.subset):
     #   adata = ad.read_h5ad(home + "Clustering_res/top_attn_{args.percent}.h5ad") #Change file name as desired. This will save adata obj of tiles x features, with labeled clusters, of just top attn tiles over all samples
    #else:
     #   adata = ad.read_h5ad(home + "Clustering_res/all_data.h5ad") #Change file name as desired
    
    total_patts = len(adata.obs['leiden'].unique())
    compositions = np.zeros((len(samples), len(adata.obs['leiden'].unique())))
    compositions, samples = ul.calculate_compositions(adata, compositions, start = 0) #This gives matrix of (samples, cluster)
    group_info = pd.read_csv(home + 'annotations.csv')
    ordered = np.array([group_info[group_info['patient'] == sa]['Responder'].values[0] for sa in samples]) #Get list of which group each sample belongs to in order
    #Note: we need to get values[0] since otherwise each value in 'ordered' list is a pd Series with just 1 value
    print(ordered)

    #Create 2 matrices 
    resistant_indices = np.argwhere(ordered == 'nonresponder').flatten()
    print(resistant_indices)
    res = compositions[resistant_indices,:]
    nonres_indices = np.argwhere(ordered == 'responder').flatten()
    nonres = compositions[nonres_indices,:]

    res = pd.DataFrame(res, columns = range(1,total_patts+1))
    res.index = np.array(samples)[resistant_indices]
    res['group'] = ['nonresponder'] * len(res.index)
    nonres = pd.DataFrame(nonres, columns = range(1, total_patts+1))
    nonres.index = np.array(samples)[nonres_indices]
    nonres['group'] = ['responder'] * len(nonres.index)

    #Get full matrix too but with each groups' samples in contiguous order
    compositions = pd.concat([res, nonres], axis=0)
    #print(compositions)
    #print(res)
    #print(nonres)

    #Save full matrix and each group's matrix
    compositions.to_csv(home + f'/Clustering_res/all_comps_nbs={n_neighbors}_selfattn={args.self_attn}.csv', index=True) #Save the full matrix so we can create heatmap
    res.to_csv(home + f'/Clustering_res/nonresp_nbs={n_neighbors}_selfattn={args.self_attn}.csv', index=True) #Save the full matrix so we can create heatmap
    nonres.to_csv(home + f'/Clustering_res/resp_nbs={n_neighbors}_selfattn={args.self_attn}.csv', index=True) #Save the full matrix so we can create heatmap
    
    