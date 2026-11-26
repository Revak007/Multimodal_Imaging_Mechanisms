Module 1:

#FIRST preprocessing + tiling of training dataset
0) (Manually) download Yale training dataset images and save WSIs as svs or tif in a folder in project_dir/data/HER2_tumor_ROIs, and ROIs in another folder within same path.
Create annotations.csv to assign (patient, outcome, slide) to each WSI, and put in a folder that will be a slideflow (sf) project
1) preprocess_extract_train_tiles.py to create sf project, extract tiles, and save bag features with or without a self-attention mechanism


#SECOND preprocessing + tiling of spatial dataset
2) hest_download.py to get spatial dataset, *and* also (manually) download single cell reference from BROAD online
3) extract_spatial_tiles_features.py to get tiles and also bag features if no style transfer. Make sure to extract tiles at the same size (both pxl and um). If your ST H&E images are different resolution that the training dataset, slideflow will automatically downsample as needed based on the required um & pxl sizes.

IF you need to do style transfer between frozen ST images & FFPE images
4) Split train and spatial tiles into train/test folders with tile images as jpg/png (There's no need for validation set unless we're being very picky about GAN metrics).
Split based on slide level and save these into 'trainA', 'trainB', 'testA', 'testB' folders (A for frozen, B for FFPE & mapping A -> B)
5) Go into AI-FFPE folder in this source code repository, run train.py based on command line in ai_ffpe slurm file example 
6) Once we see that the total G is steady and values aren't changing much (or, generator loss is actually increasing + G is steady + D loss is decreasing)
then *stop the code*. Run test.py on the training dataset using the 'train' phase argument; example in ai_ffpe-test in AI-FFPE folder.
Run test.py on test dataset 
7) make_fake_ffpe_tfr.py to get tile features from fake ffpe tile images. 
7.5) *Can repeat steps 6-7 on different epoch models. Then run fid_score.py to calculate score(s) over different epoch(s) of interest.

8) Output is saved tile features from each dataset (in 2 project folders in output/molecular_analysis)

(For authors reference) IN airflow: 
-> Automate tile extraction for training -> spatial -> training style transfer if we want (this if statement would be within DAG)

