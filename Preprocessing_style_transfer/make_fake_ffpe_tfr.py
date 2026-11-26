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
import os
import shutil

#extra copied from sf.io functions
import cv2
import copy
import struct
from PIL import Image
from multiprocessing.dummy import Pool as DPool
from os.path import exists, isdir, isfile, join
from random import shuffle
from typing import Any, Dict, Optional, Tuple, Union, List

from slideflow import errors
from slideflow.io.io_utils import detect_tfrecord_format, convert_dtype
from slideflow.util import log, tfrecord2idx
from slideflow.util.tfrecord2idx import get_tfrecord_by_index, get_tfrecord_length
from rich.progress import Progress


# --- Backend-specific imports and configuration ------------------------------

if sf.backend() == 'tensorflow':
    from slideflow.io.tensorflow import (
        get_tfrecord_parser, read_and_return_record, serialized_record
    )
    from slideflow.io.tensorflow import auto_decode_image as decode_image
    from tensorflow.data import TFRecordDataset
    from tensorflow.io import TFRecordWriter

elif sf.backend() == 'torch':
    from slideflow.io.torch import (
        get_tfrecord_parser, read_and_return_record, serialized_record,
        decode_image
    )
    from slideflow.tfrecord import TFRecordWriter
    from slideflow.tfrecord.torch.dataset import TFRecordDataset

else:
    raise errors.UnrecognizedBackendError

# -----------------------------------------------------------------------------


def write_tfrecords_single(
    input_directory: str,
    output_directory: str,
    filename: str,
    slide: str
) -> int:
    """Scans a folder for image tiles, annotates using the provided slide,
    exports into a single tfrecord file.

    Args:
        input_directory (str): Directory of images.
        output_directory (str): Directory in which to write TFRecord file.
        filename (str): TFRecord filename (without path).
        slide (str): Slide name to assign to records inside TFRecord.

    Returns:
        int: Number of records written.

    """
    if not exists(output_directory):
        os.makedirs(output_directory)
    tfrecord_path = join(output_directory, filename)
    image_labels = {}
    files = [
        f for f in os.listdir(input_directory)
        if ((isfile(join(input_directory, f)))
            and (sf.util.path_to_ext(f) in ("jpg", "jpeg", "png", "tif", "tiff")))
    ]
    for tile in files:
        image_labels.update({
            join(input_directory, tile): bytes(slide, 'utf-8')
        })
    keys = list(image_labels.keys())
    shuffle(keys)
    writer = TFRecordWriter(tfrecord_path)
    for filename in keys:
        label = image_labels[filename]
        if filename.endswith(".tif") or filename.endswith(".tiff"):
            img = np.array(Image.open(filename).convert("RGB"))
            img = cv2.cvtColor(img, cv2.COLOR_RGB2BGR)
            image_string = cv2.imencode(".png", img)[1].tobytes()
        else:
            image_string = open(filename, 'rb').read()

        #GET the x,y locations of this tile -2/17, RK
        x = int(filename.split("_")[-2])
        y = int(filename.split("_")[-1].split(".")[0]) #Since the last string will be something like '8354.png', need to further split by '.'

        record = serialized_record(label, image_string, x, y) #Instead of 0,0, we get the x,y coordinates based on the formatting of filename! -2/17, RK
        writer.write(record)

    writer.close()
    log.info(f"Wrote {len(keys)} images to {sf.util.green(tfrecord_path)}")
    return len(keys)



def write_tfrecords_multi(input_directory: str, output_directory: str) -> None:
    """Write multiple tfrecords, one for each slide, from a directory of images.

    Scans a folder for subfolders, assumes subfolders are slide names.
    Assembles all image tiles within subfolders, assuming the subfolder is the
    slide name. Collects all image tiles and exports into multiple tfrecord
    files, one for each slide.

    Args:
        input_directory (str): Directory of images.
        output_directory (str): Directory in which to write TFRecord files.

    """
    #log.info("No location data available; writing (0,0) for all locations.")
    log.info("Will write (x,y) for all locations based on png name formatting as sampname_tile_x_y")

    slide_dirs = [
        _dir for _dir in os.listdir(input_directory)
        if isdir(join(input_directory, _dir))
    ]
    total_tiles = 0
    for slide_dir in slide_dirs:
        total_tiles += write_tfrecords_single(
            join(input_directory, slide_dir),
            output_directory,
            f'{slide_dir}.tfrecords',
            slide_dir
        )
    log.info(
        f"Wrote {total_tiles} tiles across {len(slide_dirs)} tfrecords "
        f"in [green]{output_directory}"
    )


if __name__ == "__main__":

    #First define paths to the fake ffpe images (from running trained model), where to move them, and other variables
    #WILL HAVE TO RERUN  for validation & test (AND at first, train - so we have all samples' tfrecords & bags for epoch 15, and then for other epochs we just have test/val for FID score calcs..
    #..since we use all samples' epoch 15 features for KNN downstream!)

    home = "/nfs/turbo/umms-ukarvind/"
    sf_dir = home + "shared_data/bulk_to_spatial_ai/output/molecular_analysis/spatial_tiles_hest/"
    epochs = range(1,15) #So we know which GAN model we're using
    phase = 'val'

    #Save tfrecords and tile features for every epoch except 15 since we have that already
    for epoch in epochs:
        print(f'Epoch {epoch} GAN')
        tiles_save = sf_dir + f"tiles_fake_other_epochs/epoch-{epoch}/" #Original is tiles_fake_ffpe
        tfr_save = sf_dir + f"tfrecords_fake_other_epochs/epoch-{epoch}/"
        epoch_folder = home + f"kulkarnr/slideflow_test/Modularized_framework/Preprocessing_style_transfer/AI-FFPE/results/{phase}_{epoch}/"
        model_res = epoch_folder + "images/fake_B/"

        #2 Checks required: 1) Have I moved images in the structure that sf expects. 2) Have I actually generated tfrecords and bag features already (internal check in sf functions)
        #First check if we even ran this epoch's model to get psuedo images
        if not os.path.exists(epoch_folder):
            continue

        #Then check if the path exists, but the 'fake_B' folder is empty, I've moved it already
        if os.path.exists(epoch_folder) and len(os.listdir(model_res)) == 0:
            check_1 = True #I made these changes already 
        else:
            check_1 = False
        
        #Print number of tiles in this set of results -> will be 0 if above is true
        tile_names = np.array(os.listdir(model_res)) #np array so its easily indexed later
        print(len(tile_names))


        #################
        #MOVE the fake ffpe images from the AI-FFPE results folder to the sf project folder
        '''
        #Trying to rename each tile file with x,y ...
        for root, dir, files in os.walk(to_save):
            if (root == to_save or root.split('\')[-1] == 'Thumbs.db'): #We don't care about the first iteration; this is just looking at the overall file structure
                continue
            else:
                tile_names = files #After the first (i=0) iteration, os.walk looks inside every directory to get tile names
        '''

        
        #Go through each tile one at a time - move to corresponding directory if not already there
        if not check_1:
            print('here')
            for i,name in enumerate(tile_names):
                s = name.split("_")[0]
                #Create sample directory if not already 
                dir = tiles_save + f"{s}/"
                if not os.path.exists(dir):
                    os.makedirs(dir)

                #Move tile to desired directory 
                source = model_res + name
                dest = dir + name
                shutil.move(source, dest)
        

        ####################
        #Create tfrecords and bag features after all samples in spatial dataset (including train, test, and val splits) have been..
        #..moved + organized into nested directories
        #Check 2 - Check if tile and tfr folders exist first, and make them if not. Then if they do exist + actually have files, skip the rest
        pxl_size = 224
        um_size = 154
        if not os.path.exists(tiles_save):
            os.makedirs(tiles_save)
        if not os.path.exists(tfr_save):
            os.makedirs(tfr_save)
        if not os.path.exists(tfr_save + f'{pxl_size}px_{um_size}um/'):
            os.makedirs(tfr_save + f'{pxl_size}px_{um_size}um/')

        write_tfrecords_multi(
            tiles_save, #Path to the nested directories
            tfr_save + f"{pxl_size}px_{um_size}um/" #Destination name; orig is tfrecords_fake_ffpe
        )
        print('Done creating tfr, loading project')
        #Create bag features after all samples in spatial dataset (including train, test, and val splits) have been converted to tfrecords form
        P = sf.load_project(sf_dir)

        #Create new dataset source representing new tfrecords if necessary
        P.add_source(
            name="fake_ffpe_other",
            slides= "/nfs/turbo/umms-ukarvind/shared_data/bulk_to_spatial_ai/data/spatial/HEST_HER2+/wsis/",
            tiles= tiles_save,
            tfrecords= tfr_save)

        #ADD index files
        #Just reading them in creates index files
        p = tfr_save + f'{pxl_size}px_{um_size}um/'
        names = [n for n in os.listdir(p) if n.endswith('tfrecords')]
        for n in names: 
        #   print(n)
            tfr = sf.TFRecord(p + n)
            #index = np.load(p + f'{n.split(".")[0]}.index.npz')['locations'] #Check if index can be read in. Sometimes, even if it can be read, it's corrupted

        #Create dataset from the fake ffpe source
        print(P.sources)
        dataset = P.dataset(
            sources = ['fake_ffpe_other'],
            tile_px = 224,
            tile_um = 154
        )

        # OR manually create a dataset
        '''
        tfrecords_path = "/nfs/turbo/umms-ukarvind/shared_data/bulk_to_spatial_ai/output/molecular_analysis/spatial_tiles_hest/tfrecords/"
        #print("TFRecords exist:", os.listdir(tfrecords_path))
        dataset = sf.Dataset(
            slides= "/nfs/turbo/umms-ukarvind/shared_data/bulk_to_spatial_ai/data/spatial/HEST_HER2+/wsis/",
            tfrecords= tfrecords_path,
            annotations= "/nfs/turbo/umms-ukarvind/shared_data/bulk_to_spatial_ai/output/molecular_analysis/spatial_tiles_hest/annotations.csv",
            tile_px=224,
            tile_um=154
        )
        '''
        print('starting feature extract')
        #Extract and save features
        retccl = build_feature_extractor('retccl') #The backbone model is ResNet50 
        print(retccl.num_features)
        P.generate_feature_bags(
            retccl, #retccl,
            dataset,
            outdir=f'{sf_dir}/bags_fake_other_epochs/epoch-{epoch}' #Save .pt files (tile features per sample) in folder
        )