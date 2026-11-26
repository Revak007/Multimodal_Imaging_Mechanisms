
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
#import utils as ul
#import calculate_self_attn_features as cc

############## Arguments ######################
parser = argparse.ArgumentParser(description = 'Tells us whether we also want to look & use previously calculated self-attn features')
parser.add_argument("--self_attn", action= 'store_true', help = 'Stores whether we want to look for & use nearest neighbor self-attn features for MIL')
args = parser.parse_args()
print(args.self_attn)

########### LOAD project, create training dataset class, extract tiles with preprocessing (Otsu, normalizer) if needed
home = '/nfs/turbo/umms-ukarvind/shared_data/bulk_to_spatial_ai/output/Yale_trastuzumab_response_cohort/'
attn_heatmaps = False #If we want to create heatmaps for every fold's best model

#Load project (already created in slideflow_survival script) & create dataset
P = sf.load_project(home)

#Create dataset class for tiles
dataset = P.dataset(
    tile_px = 224,
    tile_um = 154,
    filters = {'Responder': ['nonresponder','responder']})

#Extract tiles & create bag features if necessary
#dataset.extract_tiles(qc=qc.Otsu(), stride_div = 2, normalizer='reinhard')
#retccl = sf.build_feature_extractor('retccl')
#P.generate_feature_bags(
 #   retccl,
  #  dataset,
   # outdir='/home/haotingc/scratch_ukarvind/Yale_trastuzumab_response_cohort/bags_path')


#Set location of bag features to 
if (args.self_attn):
    bag_path = f'{home}bags_context_virchow/'
else:
    bag_path = f'{home}bags_virchow/' 

#################### Configure MIL model and train either using cross validation or simple train/test split (as indicated in csv...) 
##Configure MIL model
config = mil_config(
     model='attention_mil',
     lr=1e-4,
     batch_size=16, #Since we have much less data, and need to keep it to power of 2. I believe in the case of MIL, batch size refers to slides and not tiles since...
     #..we need all tiles from 1 slide to be able to train the prediction + attention networks
     epochs=15,
     fit_one_cycle=True #*WHAT is 1 cycle learning rate scheduling??
)

# Split the dataset using three-fold cross-validation
splits = dataset.kfold_split(
    k=3, #Number of folds = number of slides for LOOCV = len(dataset.slides()) OR just 3 for 3-fold
    labels='Responder' #This ensures each fold is balanced for each class as best it can be -> stratified sampling; not equal number per class!
    #preserved_site=True
)

# Train on each of k folds. Will save in mil folder
for train, val in splits:
    P.train_mil(
        config=config,
        outcomes='Responder',
        train_dataset=train,
        val_dataset=val,
        bags=bag_path, 
        attention_heatmaps=attn_heatmaps,
    )
