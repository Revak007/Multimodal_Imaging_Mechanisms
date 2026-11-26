import numpy as np
import matplotlib.pyplot as plt
import anndata as ad
import json
from sklearn.manifold import MDS
from sklearn.preprocessing import OneHotEncoder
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
import sklearn as sk
from sklearn.metrics import roc_curve
from sklearn.metrics import roc_auc_score
import shutil
import json
import utils as ul
from scipy.spatial import KDTree
from scipy.special import softmax


#In this script, we calculate weighted aggregate of features per tile using similarity between tile and k=10 nearest neighbors
#This is essentially self attention without multilayer perceptons involved

def calc_NN_self_attn(temp, k, save, s):
    '''This function finds k nearest tiles per tile in sample adata obj called temp, calculates similarity btwn these and current tile,
    ...and uses these as weights to take weighted aggregate of feature vectors over neighbors which will be new feature vec of this tile. This is done per sample.

    Arguments:
    temp: adata obj with X being tiles x feature for 1 sample
    k: How many neighbors 
    save: New bags folder
    s: Name of sample

    Returns:
    Nothing; saves new tiles x feature tensor per sample 
    '''

    points = np.array(temp.obs.loc[:, ['x','y']])
    print(len(points))
    tree = KDTree(points)
    new_X = np.zeros((temp.X.shape[0], temp.X.shape[1]))
    for j,p in enumerate(points):
        p_feat = temp.X[j,:] #Get feature vec of tile of interest (1xfeatures)
        distances, indices = tree.query(p, k=k)
        neighbor_feats = temp.X[indices,:] #Get feature vecs of neighboring tiles (10xfeatures)
        weights = np.matmul(p_feat, neighbor_feats.T) #Get similarity (dot product) btwn current tile and nearest neighbors (1x10)
        normalized_wts = weights / math.sqrt(len(p_feat)) #Divide by length of "key vector"...
        normalized_wts = softmax(normalized_wts) #...and run through softmax so weights add up to 1 (1x10)
        new_row = np.matmul(neighbor_feats.T, normalized_wts.T) #This is of dim (featuresx1) which is new row of .X
        new_X[j,:] = new_row #Insert in new np array 

    #all_X.extend(new_X) #Add rows individually to bigger array (so this will be a list of np arrays, which we can convert to a 2d np array below)
    new_tensor = torch.from_numpy(new_X).float()
    index = {'arr_0': points}
    torch.save(new_tensor, save + f"{s}.pt") #SAVE new tile x features tensor to pt file
    np.savez(save + f"{s}.index.npz", **index)

    return


if __name__ == "__main__":
    home = "/nfs/turbo/umms-ukarvind/shared_data/bulk_to_spatial_ai/output/Yale_trastuzumab_response_cohort/"

    #Get sample names
    names = os.listdir(home + "tfrecords/224px_154um") #Path to our tfrecord files (one per sample)
    samples = []
    for n in names: #Get just sample names
        if(n.endswith('.npz') or n.endswith('.tfrecords')):
            samples.append(n.split(".")[0])
    samples = list(set(samples))
    adata = ul.concat_tensors(samples, home + 'tfrecords/224px_154um/') #.X of this object is tiles x features (over all tiles across all samples)

    #For each sample, for each tile, get 10 nearest neighbor tiles indices. Calculate similarities btwn current tiles' feature and these others -> 1xfeatures * featuresx10
    #Then take weighted avg -> featuresx10 * 10x1 to get featurex1 which is new row of .X

    save = home + "bags_context_virchow/"
    all_X = []
    k=10
    for i,s in enumerate(samples):
        print(s)
        temp = adata[adata.obs['sample'] == s]
        calc_NN_self_attn(temp, k, save)


