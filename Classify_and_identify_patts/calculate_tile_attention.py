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
import sklearn as sk
from sklearn.metrics import roc_curve
from sklearn.metrics import roc_auc_score
import shutil
import json
import utils as ul #Our script in same folder

#In this script, we calculate attention score per tile across all samples for crossval modeling
#NOTE: OLD ROI and tfrecords paths (sources) in datasets.json (in the main project folder) were "/home/haotingc/scratch_ukarvind/Yale_trastuzumab_response_cohort/ROI_all"
#Keep the tiles path to her scratch since that would take up too much space to copy

#NOTE: The evaluate_mil function in slideflow uses torch.load with weights_only=False but this gives a warning; 

if __name__ == "__main__":

    #1) Create general paths and load project
    home = "/nfs/turbo/umms-ukarvind/shared_data/bulk_to_spatial_ai/output/Yale_trastuzumab_response_cohort/"
    self_attn = False
    names = os.listdir(home + "tfrecords/224px_154um") #Path to our tfrecord files (one per sample)
    samples = []
    for n in names: #Get just sample names
        if(n.endswith('.npz') or n.endswith('.tfrecords')):
            samples.append(n.split(".")[0])
    samples = list(set(samples))
    #samples = list(set(list(map(lambda x: x.split(".")[0], names)))) #This will get list of names of samples + other files in this folder too...

    #Get bag path for eval based on whether we wanted to use self attn or not - for transMIL we shouldn't (redundant), but for attention-MIL we should
    if self_attn:
        bag_path = home + "/bags_context_virchow/"
    else:
        bag_path = home + "/bags_virchow/"

    #Load project
    P = sf.load_project(home)
    pxl_size = 224
    um_size = 154
    #Create dataset class for all samples - default config is project configuration which is by default the first source
    dataset = P.dataset(
        tile_px = pxl_size,
        tile_um = um_size,
        filters = {'Responder': ['responder','nonresponder']})
    #Model paths for 3 fold crossval
    #models = [f"{home}mil/00014-attention_mil-Responder/",
     #    f"{home}mil/00015-attention_mil-Responder/",
      #   f"{home}mil/00016-attention_mil-Responder/"]
    #CHANGE based on which model(s) I'm running
    models = [f"{home}mil/00000-transmil-Responder/", 
              f"{home}mil/00001-transmil-Responder/",
              f"{home}mil/00002-transmil-Responder/"
    ]
    
    #########################################################
    
    #2) Next, evaluate trained model per fold on ALL samples 
    
    for i in range(3):
        model = models[i]
        #Use best trained MIL model (attention + prediction network!) to make predictions on ALL samples -> the best model has the highest AUC for validation set according to slideflow
        #Save @ mil_eval model folders
        P.evaluate_mil(
            model,
            'Responder',
            dataset = dataset,
            bags = bag_path,
            attention_heatmaps = False #If we want attention heatmaps...
        )
    
    #############################################################
    #3)Once we've evaluated, they're saved to mil_eval. Now, we get attention score per tile
    #First get avg (test) auc over all classes in each fold
    #IF we just have 2 classes ie, responder/nonresponder + from output from mil eval above, they both have same/very close AUC's..
    #..just weigh by the 1 AUC so use num_classes = 1 to calculate weight of attention score from a fold
    
    aucs = [] #(avg) AUC per fold so list of 3 
    num_classes = 1

    #IF we change path to mil eval models (with predictions over all samples from best model from training stage),
    #,...this will calculate AUC based on probabilities for ALL samples using the best model for a fold
    #VS if we calculate AUC per fold based on validation set probabilities (from training split) we are retaining fold specific information.

    #I believe the second approach is more representative of model performance since in a fold, 2/3 sets are training so adding those in (and considering all samples)..
    #.. will definitely increase AUC regardless of which folds' model. So in the end we'd get a high AUC for each fold even if the model isn't generalizing well (as in fold 3).
    #So **we should use AUC per fold based on validation set probs as weights**
    #BELOW is the FIRST approach since in this case std dev over folds is pretty low so wouldn't make a huge difference, but in the future use the same AUC calc as plot_roc_from_preds.py!!
   
    models = [f"{home}mil_eval/00000-attention_mil/",
         f"{home}mil_eval/00001-attention_mil/",
         f"{home}mil_eval/00002-attention_mil/"]
    
    for model in models:
        aucs.append(ul.class_aucs(model, "predictions.parquet", num_classes))
    weights = ul.rescale_aucs(aucs) 
    print(weights)

    #For each sample, calculate attn score per tile and save to npz file
    #'folds' list points to folders inside mil_eval where attention scores are stored
    folds = ["00000-attention_mil", "00001-attention_mil", "00002-attention_mil"] #Either (0,1,2) or (6,7,8) -> (3,4,5) is the not as good self attn model
    #folds = [""]
    save = home + "mil/weighted_tile_transmil/"  #weighted_tile_self_attn/
    ul.calc_tile_attn_cv(home, samples, weights, folds, pxl = pxl_size, micron = um_size, save=save)
    










