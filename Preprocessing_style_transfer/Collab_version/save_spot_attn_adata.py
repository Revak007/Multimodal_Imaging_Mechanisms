import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import anndata as ad
import warnings

import json
import pickle as pkl
import math
from utils import high_attention_spots
import scanpy as sc
from argparse import ArgumentParser

warnings.filterwarnings("ignore")

#In this script, we calculate top attention spots based on filtering method we choose to use (top 20%, etc)..
#..and also filter based on pattern if we want 

if __name__ == "__main__":

    #General variables
    home = '/nfs/turbo/umms-ukarvind/kulkarnr/slideflow_test/slideflow_sammy/'
    p2 = "/nfs/turbo/umms-ukarvind/kulkarnr/Burks_collab/mIF_prior_deconv_results/"
    samples = ['S1','S2','S4','S5','S6','S7','S8','S9','S10','S11','S12','S13','S14','S15','S16','S17','S18','S19','S20',
            'S21','S22','S24','S25','S26','S27']
    groups = ['C','C','C','Re','Re','Re','Re','R','R','R','R','R','C','C','Re','C','C','C','C','C','C','R','Re','Re','Re']
    ct = ['B.cell', 'T.cell','Mast.cell','Myeloid.cell', 'Plasma.cell','Dendritic.cell','Endothelial.cell','Fibroblast','Ovarian.cancer.cell']

    #1) First, load in (avg over models) attention scores across all spots per sample 
    p1 = f"{home}mil/spot_attention/all_spot_attention.json"
    f = open(p1)
    att_info = json.load(f)
    f.close()

    #2) NOW, load in pattern/cluster information if we are including that as additional filter (to get the most distinct spots btwn groups that belong to pattern..
    #that is compositionally different between groups)
    #NOTE: The barcodes from this csv file have the sample name appended to end of barcode name to make it unique. We have to deal with that twice in the loop below
    parser = ArgumentParser()
    parser.add_argument("-p", "--pattern_num",
                        help = "If we want to further filter top attention scores by pattern, enter pattern of interest. Otherwise, enter 0.")
    args = parser.parse_args()
    print(int(args.pattern_num))
    
    if(int(args.pattern_num) != 0):
        cluster_info = pd.read_csv(home + f"Clustering_res/mixed_effect_ct_enrichment/aggregate_pattern{args.pattern_num}.csv")
        cluster_info.index = cluster_info['Unnamed: 0']
    
    old_ad = [] #To save each sample object with all original spots + columns specifying 'high attn' spots (based on our def)
    value = 0.20 #IF filter method is top%, this is the percentage (btwn 0 and 1)
    method = 'top%'
    for i,s in enumerate(samples):

        #In this loop, 1) Label top attn spots. 2) If we want to further filter with pattern, create new high_attn var and patt var and calculate
        #SO make_cell_type_dataframe.py actually labels the high attn regions + patt info and this script converts to adata obj and saves

        #LOAD in adata deconv result and filter to only include barcodes from table (spots underlying tiles w/cell type props)
        adata = ad.read_h5ad(p2 + f"{s}_integrated_results.h5ad")
        sample_sp = cluster_info[cluster_info['sample'] == s]
        split_all = list(map(lambda x: x.split('-')[:-1], list(sample_sp.index)))
        final_all = list(map(lambda x: '-'.join(x), split_all)) 
        intersect = list(set(adata.obs_names) & set(final_all))
        adata = adata[intersect]

        #Add column to specify top 20% attention to this adata obj. Note: Order of barcodes is not the same in both so explicitly state this
        back_names = [n + f"-{s}" for n in intersect]
        adata.obs[f'top_perc_{int(value*100)}'] = [False] * len(adata.obs_names) #Create column of all false
        adata.obs[f'top_perc_{int(value*100)}'][intersect] = sample_sp.loc[back_names, f'{method}_{int(value*100)}_attn'] #Set the column, indexing in correct order

        #IF we want to filter with pattern info
        if(args.pattern_num != 0):
            #Create a new column in obs to store pattern info 
            adata.obs[f'pattern_{args.pattern_num}'] = [0]*len(adata.obs_names)
            #Create a new col in obs to store both top % attn and pattern presence info 
            adata.obs['high_attn'] = [False]*len(adata.obs_names)
            #Get spots that are in pattern of interest
            names = list(sample_sp[sample_sp[f'pattern_{args.pattern_num}'] == 1].index) #Either index, or 'Unnamed: 0' column is the barcode column
            if(names != []): #Since its possible that there are no spots of this pattern in sample s
                #FIRST, remove the '-S14' (for example) at the end of each barcode that I saved for info purposes in the csv
                split_up = list(map(lambda x: x.split('-')[:-1], names))
                final_names = list(map(lambda x: '-'.join(x), split_up)) 

                #Then, fill in general pattern info
                pattern_names = list(set(adata.obs_names) & set(final_names))
                adata.obs.loc[pattern_names, f'pattern_{args.pattern_num}'] = [1] * len(pattern_names)

                #Now, set the high attn AND pattern 12 spots - get names first 
                set_high = list(set(adata[adata.obs[f'top_perc_{int(value*100)}'] == True].obs_names) & set(final_names)) #This is the final list of barcodes to set to 'high_attn'
                
                #Reset high_attn variable. NOTE: It's possible that none of the top 20% attn spots belong to this pattern (like in pats with less of this pattern...)
                if(len(set_high) != 0):
                    adata.obs['high_attn'][set_high] = [True] * len(set_high)
                    print(adata.obs['high_attn'].dtype)


        adata.obs_names = adata.obs_names + f"_{i+1}" #Add _1, _2, etc to the observation names so they match the observation names in DGE R file (combined.st) later
        old_ad.append(adata)

    #Concatenate to create 1 big adata object with .X being cell type composition. The group column will be our covariate
    '''
    adata = st_ad[0].concatenate(
            st_ad[1:],
            batch_key="sample", #default is 'batch' (column in obs)
            uns_merge="unique",
            batch_categories=samples,
            index_unique=None
        )
    '''
    #IF we want to, create 1 big adata object where .X are gene exp values as in the original adata, but with additional obs column specifying attention scores and which spots are high attn
    adata2 = old_ad[0].concatenate(
            old_ad[1:],
            batch_key="sample", #default is 'batch' (column in obs)
            uns_merge="unique",
            batch_categories=samples,
            index_unique=None
        )
    
    if(method == 'top%'):
        save = f'allw_attn_{method}_{int(value*100)}'
    else:
        save = f'allw_attn_{method}'

    if(args.pattern_num != 0):
        save += f'_pattern_{args.pattern_num}'

    print(adata2[adata2.obs[f'pattern_{args.pattern_num}'] == 1])

    adata2.write_h5ad(f"/nfs/turbo/umms-ukarvind/kulkarnr/slideflow_test/slideflow_sammy/Clustering_res/cside/{save}.h5ad")

    #########################
    #Mixed effect modeling below via sccoda package
    #2) Subset to get only the 2 conditions of our interest, create boxplots. Starting with chemosens vs resistant groups
    '''
    cvr_ad = adata[adata.obs["group"].isin(["C", "R"])]
    viz.boxplots(cvr_ad, feature_name="group")
    #plt.show()
    plt.savefig(f"Chemo_vs_Resistant_compositions_{method}.png")

    #3) Fit the compositional model
    model_cvr = mod.CompositionalAnalysis(cvr_ad, formula="group", reference_cell_type="automatic")
    sim_results = model_cvr.sample_hmc()
    print(sim_results.summary())

    #4) Save summary 
    path = f"/nfs/turbo/umms-ukarvind/kulkarnr/slideflow_test/slideflow_sammy/sccoda_res/{method}/chemo_vs_res_comp"
    sim_results.save(path)

    #Save actual adata matrix with chemo vs resistant
    cvr_ad.write_h5ad(f"/nfs/turbo/umms-ukarvind/kulkarnr/slideflow_test/slideflow_sammy/sccoda_res/{method}/chemo_vs_res.h5ad")  
    '''
