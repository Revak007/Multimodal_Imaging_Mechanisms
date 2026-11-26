import numpy as np
import torch
import torchvision.transforms as transforms
from PIL import Image
import anndata as ad
import os
import slideflow as sf
from slideflow.slide import qc
from slideflow.model import build_feature_extractor
import math
import pandas as pd


#In this script, we create tile array of pattern examples from both training dataset and spatial dataset

def tfr_to_png(s, samp, p, patt_tiles_path):
    ''' This function reads in tfrecord of sample, converts each img to png, and saves
    Arguments:
    s: Name of sample
    samp: anndata object with only tiles belonging to pattern of interest
    p: path to all samples' tfrecords
    patt_tiles_path: path to where we are saving these png images (ending with /)
    
    returns nothing'''

    #MAKE sample specific folder if doesn't exist already
    if not os.path.exists(patt_tiles_path):
        os.makedirs(patt_tiles_path)

    tfr = sf.TFRecord(p + f'{s}.tfrecords')
    coords = samp.obs[['x','y']]
    coords['x'] = coords['x'].astype('int')
    coords['y'] = coords['y'].astype('int')

    print(coords)

    for x,y in coords.values:
        slide, image = tfr.get_record_by_xy(x,y)
        img_tensor = sf.io.decode_image(image) #Shd be (224, 224, 3) in our case

        changed_img = np.zeros((3,pxl,pxl),dtype=np.uint8) #THIS is the dimensions PIL image will take
        changed_img[0,:,:] = img_tensor[:,:,0] #np reshape won't do this correctly 
        changed_img[1,:,:] = img_tensor[:,:,1]
        changed_img[2,:,:] = img_tensor[:,:,2]
        changed_img = torch.from_numpy(changed_img)
        #print(isInstance(img_tensor, torch.Tensor))
        # Convert the tensor to a PIL Image
        to_pil_image = transforms.ToPILImage()
        pil_image = to_pil_image(changed_img)

        # Save the PIL Image as a JPG file
        pil_image.save(f"{patt_tiles_path}{s}_tile_{x}_{y}.jpg")

    return
    

if __name__ == "__main__":

    home = "/nfs/turbo/umms-ukarvind/shared_data/bulk_to_spatial_ai/"
    interest = '13'
    pxl = 224
    um = 154

    #####################
    #First save training data as png/jpg tiles for specific pattern(s)
    '''
    #Make directory to save pattern tile imgs if doesn't exist already
    save = home + f'output/Yale_trastuzumab_response_cohort/tiles_patt{interest}/'
    if not os.path.exists(save):
        os.makedirs(save)

    #First load training dataset
    adata = ad.read_h5ad(home + "output/molecular_analysis/visium_results/both_sets_batchnorm_ref.h5ad")
    train = adata[adata.obs['dataset'] == 'training']

    #Get only tiles belonging to patt of interest
    patts = train[train.obs['leiden'] == interest]

    #Now go through each sample, filter correspond tfrecord to only include these tiles, convert to png or jpg and save
    p = home + f'output/Yale_trastuzumab_response_cohort/tfrecords/{pxl}px_{um}um/'
    for i,s in enumerate(patts.obs['sample'].unique()):
        print(s)
        samp = patts[patts.obs['sample'] == s]
        if(len(samp.obs_names) == 0): #We could have a sample with 0 pattern tiles
            continue
        else:
            dir = home + f'output/Yale_trastuzumab_response_cohort/tiles_patt{interest}/{s}/'
            tfr_to_png(s, samp, p, patt_tiles_path = dir)
    '''       
    
    ######################
    #REPEAT for spatial data to get tiles belonging to a pattern
    #Make directory to save pattern tile imgs if doesn't exist already
    #save = home + f'output/molecular_analysis/spatial_tiles_hest/tiles_patt{interest}/'
    #if not os.path.exists(save):
     #   os.makedirs(save)

    #First load spatial data if we have it
    #Note: This should have center tile coordinates as x,y obs variable which is done when the adata obj is made in check_combat_norm
    test = ad.read_h5ad(home + "output/molecular_analysis/hest_fake_ffpe_res/all_spatial_labeled.h5ad")

    #Get only tiles belonging to patt of interest
    patts = test[test.obs['patt'] == interest]

    #Now go through each sample, filter correspond tfrecord to only include these tiles, convert to png or jpg and save
    p = home + f'output/molecular_analysis/spatial_tiles_hest/tfrecords_fake_ffpe/{pxl}px_{um}um/'
    for i,s in enumerate(patts.obs['sample'].unique()):
        print(s)
        samp = patts[patts.obs['sample'] == s]
        if(len(samp.obs_names) == 0): #We could have a sample with 0 pattern tiles
            continue
        else:
            #MAKE sample specific folder if doesn't exist already
            dir = home + f'output/molecular_analysis/spatial_tiles_hest/tiles_fake_patt{interest}/{s}/'
            tfr_to_png(s, samp, p, patt_tiles_path = dir)
    
    
    ############################
    #ALT: Get all png tiles right from tfrecords

    '''
    #Re-extract tiles if needed
    #Not re-extracting bag features since assuming the tile extraction starts at same place (and we are specifying all the same parameters re size, normalizer, stride)
    P = sf.load_project(home + 'output/molecular_analysis/spatial_tiles_hest/')

    #Create dataset class
    dataset = P.dataset(
        tile_px = 224,
        tile_um = 154) #This is very close to spatial data's actual res (around 0.67 mpp) so slideflow shouldn't need to do any resizing bts (as it did for training set)
    
    #dataset.extract_tiles(qc=qc.Otsu(), stride_div = 2, normalizer='reinhard', save_tiles=False) 
    '''

    '''
    #Here we are prepping for AI-FFPE input, so 1) Split dataset of interest into train, val, and test. 
    # 2) Save the train, val and test image tiles in corresponding train{domain}, val{domain}, test{domain} respectively 
    
    domain = 'B' #A if frozen, B if FFPE
    dataset = home + f'output/Yale_trastuzumab_response_cohort/'
    p = dataset + f'tfrecords/{pxl}px_{um}um/'

    #GET name of samples -> ideally should read names from os.listdir
    #samples = ['Visium_V19L29-097', 'Visium_V19L29-098','Visium_V19B23-014-fixed']
    #samples = ['SPA119','SPA120','SPA121','SPA122','SPA123','SPA124','SPA125','SPA126','SPA128','SPA129','SPA130',
     #          'SPA131','SPA132','SPA133','SPA134','SPA135','SPA136','SPA137','SPA138','SPA139','SPA140','SPA141','SPA142',
      #         'SPA143','SPA144','SPA145','SPA146','SPA147','SPA148']

    samp_info_ffpe = pd.read_csv(home + f'output/Yale_trastuzumab_response_cohort/annotations.csv')
    samples = list(samp_info_ffpe['slide'])
    
    #Get the samples in each split
    #np.random.seed(1)
    #train_size = math.ceil(len(samples) * 0.70)
    #val_size = math.ceil(len(samples) * 0.10)
    #test_size = len(samples) - (train_size + val_size)

    #train = np.random.choice(samples, size = train_size, replace=False)
    #val = np.random.choice(list(set(samples) - set(train)), size = val_size, replace=False)
    #test = np.random.choice(list(set(samples) - set(np.concatenate([train,val]))), size = test_size, replace=False)

    #I put all samples in train for FFPE, BUT in future could also split FFPE domain set
    train = samples
    val = [None]
    test = [None]

    for i,s in enumerate(samples):

        print(s)
        #SET directory name based on which split this sample is in
        if(s in train):
            dir = home + f'output/AI-FFPE/train{domain}/'
        elif(s in val):
            dir = home + f'output/AI-FFPE/val{domain}/'
        else:
            dir = home + f'output/AI-FFPE/test{domain}/'

        print(dir)
        if not os.path.exists(dir):
            os.makedirs(dir)

        #Assuming these coordinates are in full resolution
        tfr = sf.TFRecord(p + f'{s}.tfrecords')
        index = np.load(p + f'{s}.index.npz')['locations']
        #index_bags = np.load(dataset + f'bags/{s}.index.npz')['arr_0'] #Load (x,y) from bags; just to check in the same order


        for x,y in index:
            slide, image = tfr.get_record_by_xy(x,y)
            img_tensor = sf.io.decode_image(image) #Shd be (224, 224, 3) in our case

            changed_img = np.zeros((3,pxl,pxl),dtype=np.uint8) #THIS is the dimensions PIL image will take
            changed_img[0,:,:] = img_tensor[:,:,0] #np reshape won't do this correctly 
            changed_img[1,:,:] = img_tensor[:,:,1]
            changed_img[2,:,:] = img_tensor[:,:,2]
            changed_img = torch.from_numpy(changed_img)
            #print(isInstance(img_tensor, torch.Tensor))
            # Convert the tensor to a PIL Image
            to_pil_image = transforms.ToPILImage()
            pil_image = to_pil_image(changed_img)

            # Save the PIL Image as a png or jpg file
            pil_image.save(f"{dir}{s}_tile_{x}_{y}.png")

    '''
    
    