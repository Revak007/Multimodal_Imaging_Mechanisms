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

def rescale_aucs(aucs):
    'Rescale aucs to be compositional, so the aucs add to 1'
    print(aucs)
    return (np.array(aucs)/sum(aucs))
        
def class_aucs(model, pred_file, num_classes):
    '''Calculate average AUC over all classes from a specific model
    Parameters: 
    model: Full path to model - usually will point to mil_eval folder within slideflow project directory 
    pred_file: The name of the predictions file once the model has been evaluated (on all samples) - usually something like 'predictions.parquet'
    num_classes: Number of classes/pat groups

    Returns:
    avg_auc: Float representing avg auc for this model'''

    avg_auc = 0
    for i in range(num_classes):
        v1 = pd.read_parquet(model + pred_file)
        probs = v1[f"y_pred{i}"]
        true = list(v1['y_true'])
        true = [0 if tr != eval(str(i)) else 1 for tr in true]
        #fpr, tpr, __ = roc_curve(true, probs)
        auc = roc_auc_score(true, probs)
        avg_auc += auc
    avg_auc = float(avg_auc/num_classes)
    return(avg_auc)


def calc_tile_attn_cv(home, samples, weights, folds, pxl, micron, save):
    '''Calculate attention per tile as weighted average of attention score per fold if crossval, and the weights are given by (avg if many classes) AUC per fold
    Parameters:
    home: Path to the slideflow project (with /)
    samples: List of sample names to go through (should be same as the tfrecords names)
    weights: List of weight per fold that should be given to attn scores in this fold 
    folds: Names of folds in crossval (should be the title of each folder in mil_eval that contains predictions using that folds' best model)
    pxl: tile size in pixels
    micron: tile size in micron
    save: Where to save the attention scores over tiles per sample  

    Returns: 
    Nothing; this function saves a npz file with attention score per tile 
    '''

    for s in samples:
        print(s)
        tfr = home + f"tfrecords/{pxl}px_{micron}um/{s}.tfrecords"
        tf = sf.TFRecord(tfr)
        full_att = np.zeros(len(tf)) #Set array of 0's initially, with length = number of tiles in sample img

        for i,fold in enumerate(folds): 
            path = home + f"mil_eval/{fold}/attention/"
            s_att = np.load(path + f'{s}_att.npz')
            full_att += (weights[i]*np.array(s_att['arr_0']))
            
        np.savez(save + f"weighted_attention_{s}.npz", full_att) #Save the weighted total score for each tile to 1 np array 


def concat_tensors(samples, bags):
    '''Given a list of samples, read in the saved pytorch tensors (features) for each of these samples from the home/bags directory, concatenate these tensors,..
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
        

def get_top_attention_tiles_s(att_scores, adata, percent, home, s):
    #Assumption: Order of tiles in tfrecords (actual img content per tile), attention scores, feature bag tensor (feature vector per tile) are all the same
    '''This function gets the top percent attention score tiles, and returns adata subset for a specific sample
    Arguments:
    att_scores: np array of scores over all tiles for sample i
    adata: object for sample i
    percent: What top percent of attn tiles we want to identify
    home: home directory path (in our ccase, slideflow_sammy)
    s: Name of sample

    Returns:
    Subsetted adata obj

    '''
    num = math.ceil(len(att_scores) * percent) #How many tiles to pick
    indices = np.argsort(att_scores)[-num:] #Get which tile indices are in the top percent for attn scores
    #print(indices)
    barcodes = np.array(adata.obs_names)[indices] #Since I think indices of adata obs_names might be from the larger adata obj, make it a list before subsetting
    sub = adata[barcodes]
    return(sub)

def get_top_attention_all(adata, home, weights_path, samples, percent = 0.20):
    '''This function gets top percent attn score tiles per sample and returns concatenated large adata obj
    Arguments:
    adata: Full object with .X representing tile x feature, across all samples
    home: Path to slideflow project
    weights_path: Full path to folder with weighted attn scores over tiles based on method used
    samples: List of samples
    percent: What percent top attention tiles we want
    '''

    all_top = []
    for i,s in enumerate(samples):
        att_scores = np.load(weights_path + f"weighted_attention_{s}.npz")['arr_0']
        temp = adata[adata.obs['sample'] == s]
        temp_sub = get_top_attention_tiles_s(att_scores, temp, percent=percent, home=home, s=s) #Assuming tile order is same btwn attn scores np array and the row order in temp, get only top attn tiles for this sample   
        all_top.append(temp_sub)

    all_subs = all_top[0].concatenate(
        all_top[1:],
        batch_key="sample", #default is 'batch' (column in obs)
        uns_merge="unique",
        batch_categories=samples,
        index_unique=None
    )
    return(all_subs)


def calculate_compositions(adata, compositions, start, labels=[]):
    '''Given an anndata object made up of multiple samples and labels (clusters) across all patches per sample, calculate composition of each label in each sample.
    Then fill in compositions matrix which could be made up of the result of many adata matrices...

    Arguments:
    adata: anndata object with obs variables ['sample', 'leiden'] describing sample that each patch came from and its corresponding cluster...
    ..X data matrix is (total num patches, features)
    compositions: Full matrix that is (sample, cluster) that will be filled in with compositional info -> what percent of each sample i is cluster j
    start: Which row to start filling in compositions (if first half is already filled for example)
    labels: If no labels in the 'leiden' obs category (or for ex, if there are 18 patterns total but current adata doesn't have all 18 but still want to..
    include in composition matrix), this is a list of labels for the tiles in adata'''

    if len(labels) == 0:
        all_labels = adata.obs['leiden'].astype('int')
    else:
        all_labels = labels
    #all_labels = adata.obs['leiden'].astype('int')
    samples = [] #Track the order of samples 

    #print(set(all_labels))
    for i,s in enumerate(adata.obs['sample'].unique()): 
        #print(s)
        samples.append(s)
        #Get labels for all patches for this sample
        labels = all_labels[list(adata.obs['sample'] == s)]

        for j,c in enumerate(range(1, max(all_labels)+1)): #Go through each cluster IN ORDER to calculate its composition per sample
            #print(c) #This should start from 1 right???
            patch_count = sum(labels.isin([c])) #Count how many patches are of this label 
            comp = patch_count / len(labels) #Percent of total patches that is of this cluster/label
            compositions[i+start,j] = comp

    return(compositions, samples)