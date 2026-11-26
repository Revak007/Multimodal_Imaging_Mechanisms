import numpy as np
import matplotlib.pyplot as plt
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
import argparse
import utils as ul
import calculate_self_attn_features as cc

#Here, we use MIL to classify patients
#Steps are as follows: 
#1) Load project (or create it), 2) Create dataset class for tiles created already (and/or extract tiles if not), 3) Extract features from tiles, 
#...3.5) If we want to incorporate self-attn, ie, spatial context for our tile features, run self_attn 
#...4) Save bags of features (as .pt files), 5) Configure the MIL approach (attention based regular, CLAM, etc), 
#...6) Train & validate, generate attention heatmaps if desired - False by default

#NOTE: Memory used was only ~2 GB for training with already extract tiles, likely because we are using tfrecords & reading into memory only as needed 

############## Arguments ######################
parser = argparse.ArgumentParser(description = 'Tells us whether we also want to calculate and save self-attn features')
parser.add_argument("--self_attn", action= 'store_true', help = 'Stores whether we want to calc, save, and use nearest neighbor self-attn features for MIL')
args = parser.parse_args()
print(args.self_attn)

########### LOAD project, create training dataset class, extract tiles with preprocessing (Otsu, normalizer) if needed
home = '/nfs/turbo/umms-ukarvind/shared_data/bulk_to_spatial_ai/output/Yale_trastuzumab_response_cohort/'

#Load project (already created in slideflow_survival script) & create dataset
P = sf.load_project(home)

#Create dataset class for tiles
dataset = P.dataset(
    tile_px = 224,
    tile_um = 154,
    filters = {'Responder': ['nonresponder','responder']})

#Extract tiles if needed
#Specify stride_div for 50% overlap if we want it! Make sure to save non-overlap tfrecords in a different folder in tfrecords/ (no need to change dataset path configs)
#IF ROI path is specified when project was made (which it was, in this case, by Joanne), by default this will only extract tiles within ROI
#I believe Otsu is applied first (before tile extract), then cut tiles and only keep within ROI, then normalize @ tile level 
#dataset.extract_tiles(qc=qc.Otsu(), stride_div = 2, save_tiles=True, normalizer='reinhard') #Joanne did this already 

################ Extract features & model config ###################

#Extract features and save 
#**RetCCL relies on ResNet50 backbone so minimum input tile size is 224...
#..otherwise output of conv layers will be very small if we do 74 (as in ST level tiles). If tiles around ST spots, use imagenet pretrained 
#Need to make images the same size if ST level tiles (not able to be cropped since smaller than input size...)
#retccl = build_feature_extractor('retccl', tile_px=224) #The backbone model is ResNet50 
virchow = build_feature_extractor('virchow', weights = '/nfs/turbo/umms-ukarvind/shared_data/MCTP_prostate/output/sf_features/virchow_model/pytorch_model.bin')

#Running image through backbone encoder
#print(retccl.num_features)
bag_path = f'{home}bags_virchow/' #BY default, if we aren't using the self-attn mechanism for model training
P.generate_feature_bags( 
     virchow, #retccl,
     dataset,
     outdir=bag_path #Save .pt files (tile features per sample) in folder
)

##################### Run self-attn on these features to get features with spatial context if desired ######################
if(args.self_attn):
    #Get sample names
    names = os.listdir(home + "tfrecords/224px_154um") #Path to our tfrecord files (one per sample)
    samples = []
    for n in names: #Get just sample names
        if(n.endswith('.npz') or n.endswith('.tfrecords')):
            samples.append(n.split(".")[0])
    samples = list(set(samples))
    adata = ul.concat_tensors(samples, bag_path) #.X of this object is tiles x features (over all tiles across all samples)

    #For each sample, for each tile, get 10 nearest neighbor tiles indices. Calculate similarities btwn current tiles' feature and these others -> 1xfeatures * featuresx10
    #Then take weighted avg -> featuresx10 * 10x1 to get featurex1 which is new row of .X

    save = home + "bags_context_virchow/"
    if not os.path.exists(save):
        os.makedirs(save)
    all_X = []
    k=10 #Number of tile neighbors we want
    for i,s in enumerate(samples):
        print(s)
        temp = adata[adata.obs['sample'] == s]
        cc.calc_NN_self_attn(temp, k, save, s)

    bag_path = f'{home}/bags_context_virchow/' #Change bag path if we want to use self attn features to train






