from huggingface_hub import login
import datasets
import pandas as pd

#In this script, we interact with huggingface API to download HEST data 

key = "YOUR_HUGGINGFACE_TOKEN"  # insert your own Hugging Face access token here
login(token = key)
local_dir='/nfs/turbo/umms-ukarvind/shared_data/bulk_to_spatial_ai/data/spatial/HEST_HER2+' # hest will be dowloaded to this folder

meta_df = pd.read_csv("hf://datasets/MahmoodLab/hest/HEST_v1_1_0.csv")

# Filter the dataframe by organ, oncotree code, disease comment, etc...
meta_df = meta_df[meta_df['organ'] == 'Breast']
meta_df = meta_df[meta_df['disease_comment'] == 'HER2-positive breast cancer'] #Disease comment was old variable for tnbc
um_per_pixel_thresh = 0.7 #WE don't want a ratio higher than this otherwise too far from 20X (remove the 0.9 samples)
meta_df = meta_df[meta_df['pixel_size_um_estimated'] < um_per_pixel_thresh]

ids_to_query = meta_df['id'].values
list_patterns = [f"*{id}[_.]**" for id in ids_to_query]
print(list_patterns)
dataset = datasets.load_dataset(
    'MahmoodLab/hest', 
    cache_dir=local_dir,
    patterns=list_patterns
)