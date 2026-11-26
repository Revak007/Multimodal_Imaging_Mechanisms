import numpy as np
import matplotlib.pyplot as plt
import json
import math
import slideflow as sf
from slideflow.slide import qc
from slideflow.model import build_feature_extractor
from slideflow.mil import mil_config
from slideflow.mil import train_mil
import pandas as pd

#In this script we extract tiles and (if no style transfer) corresponding feature vectors at the same size as training dataset and using retccl

if __name__ == "__main__":

    home = '/nfs/turbo/umms-ukarvind/shared_data/bulk_to_spatial_ai/'

    #Create annotations file in correct format for spatial data wsis if needed
    '''
    meta_df = pd.read_csv(home + 'data/spatial/HEST_v1_1_0.csv')
    meta_df = meta_df[meta_df['organ'] == 'Breast']
    meta_df = meta_df[meta_df['disease_comment'] == 'HER2-positive breast cancer'] #Disease comment was old variable for tnbc
    um_per_pixel_thresh = 0.7 #WE don't want a ratio higher than this otherwise too far from 20X (remove the 0.9 samples)
    meta_df = meta_df[meta_df['pixel_size_um_estimated'] < um_per_pixel_thresh]
    meta_df['patient'] = meta_df['id'] #ADDED these two based on slideflow usage
    meta_df['slide'] = meta_df['id']

    meta_df.to_csv(home + "output/molecular_analysis/annotations.csv")
    print('done with meta_df')
    '''

    #Create project 
    #P = sf.create_project(
     #   root= home + 'output/molecular_analysis/spatial_tiles',
      #  annotations = home + "output/molecular_analysis/annotations.csv",
       # slides= home + 'data/spatial/HEST_HER2+/wsis/'
        #)
    
    P = sf.load_project(home + 'output/molecular_analysis/10x_spatial_tiles')

    #Create dataset class
    dataset = P.dataset(
        tile_px = 224,
        tile_um = 154) #This is very close to spatial data's actual res (around 0.67 mpp) so slideflow shouldn't need to do any resizing bts (as it did for training set)
    
    dataset.extract_tiles(qc=qc.Otsu(), stride_div = 2, normalizer='reinhard', save_tiles=True) 

    #Extract and save features
    retccl = build_feature_extractor('retccl') #The backbone model is ResNet50 
    print(retccl.num_features)
    P.generate_feature_bags( 
        retccl, #retccl,
        dataset,
        outdir=f'{home}output/molecular_analysis/spatial_tiles/bags/' #Save .pt files (tile features per sample) in folder
    )
