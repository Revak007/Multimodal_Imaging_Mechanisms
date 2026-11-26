import os
import select
from venv import create
import numpy as np
import pandas as pd
import anndata as ad
import scipy.sparse as sp
import omnipath as op
import liana as li
import scanpy as sc


def contact_co_exp(ligand, receptor, adata):
    #Pair is tuple of (ligand, receptor), adata is one sample. Assuming X is log normalized
    lig_idx = adata.var_names.get_loc(ligand) 
    rec_idx = adata.var_names.get_loc(receptor) 

    #Since some samples' X matrices are sparse (wajd's) but some are np arrays (others), convert to np array if needed
    if isinstance(adata.X, sp.csr_matrix):
        ligand_exp = adata.X[:,lig_idx]
        recep_exp = adata.X[:,rec_idx]
        ligand_exp = ligand_exp.toarray().flatten()
        recep_exp = recep_exp.toarray().flatten()
    else:
        ligand_exp = adata.X[:,lig_idx]
        recep_exp = adata.X[:,rec_idx]

    prod = ligand_exp * recep_exp #Should be np array of (spots,1)
    return (prod)


if __name__ == "__main__":

    #Run liana on every sample, all lr pairs. Log normalizing over all samples is same as normalizing to the same library depth across all samples
    #Create and save one large dataframe of spot x (lr_scores, ivy region, sample) for modeling 

    start = "/nfs/turbo/umms-ukarvind/"
    #start = "Z:/"
    res = "hest_fake_ffpe_res"
    path = f"{start}shared_data/bulk_to_spatial_ai/output/molecular_analysis/{res}/broad_subref/all_spot_patts_deconv.h5ad"
    all_s = ad.read_h5ad(path)
    samples = all_s.obs['sample'].unique()
    spot_res = 'low' #High vs low spot res indicates whether I will use liana for diffusion pairs or just do spot-level co-expression
    all_s.obs['patt_13'] = list(map(int, all_s.obs['patt'] == '13')) #Set patt 13 presence to 1's and 0's since this can be a column in dataframe
    print(all_s.obs['patt_13'])

    all_df = [] #Append each 2D array from each sample to this list 
    spots_order = [] #This will be list of lists -> each list is spot names per sample
    cols_order = [] #This will be list of lists -> each list represents colnames per sample 

    '''
    #IF getting pairs from omnipath
    #Check diffusion vs contact-based interactions for cellchat db (since we're overlapping w cellchat db later anyway)
    ligrec = op.interactions.import_intercell_network(
        interactions_params = {'license':'commercial'},
        transmitter_params = {'database':'OmniPath'}, #CellChatDB is alt
        receiver_params = {'database':'OmniPath'},
    )
    info = ligrec[['secreted_intercell_source', 'secreted_intercell_target']]

    #Check which pairs ligand or receptor (or both) needs diffusion -> these are formatted as (ligand, receptor_complex)
    subset = ligrec[(ligrec['secreted_intercell_source'] == True) | (ligrec['secreted_intercell_target'] == True)]
    diffusion = subset[['genesymbol_intercell_source', 'genesymbol_intercell_target']]
    diff_pairs = list(map(lambda x: (diffusion.loc[x, 'genesymbol_intercell_source'], diffusion.loc[x, 'genesymbol_intercell_target'].split(":")[-1]), diffusion.index))
    diff_pairs = list(set(diff_pairs)) #To make sure we aren't duplicating!

    #Check which pairs are contact-dependent -> these are formatted as 'ligand^receptor_complex' 
    contact_sub = ligrec[(ligrec['secreted_intercell_source'] == False) & (ligrec['secreted_intercell_target'] == False)] #Note: 'and' only works with boolean values, not comparing bool arrays like this case
    contacts = contact_sub[['genesymbol_intercell_source', 'genesymbol_intercell_target']]
    #print(contacts.loc[contacts.index[0], 'genesymbol_intercell_source'])
    contact_pairs = list(map(lambda x: str(contacts.loc[x, 'genesymbol_intercell_source']) + "^" + str(contacts.loc[x, 'genesymbol_intercell_target']), contacts.index))
    contact_pairs = list(set(contact_pairs)) #To make sure we aren't duplicating!
    '''

    #IF specifying my own pairs -> note, assuming at least one of these is not empty
    contact_pairs = ['FN1^SDC4', 'CDH1^CDH1', 'PECAM1^PECAM1', 'MIF^ACKR3']
    diff_pairs = []
    print(contact_pairs)
    print(diff_pairs)
   
    i = 0
    for sample in samples:
        print(sample)
        print(f'Sample num is {i}')
        i = i+1
        samp = all_s[all_s.obs['sample'] == sample]

        #Add the ivy scores as columns
        #df.loc[samp.obs_names, 'ivy_CT'] = samp.obs['ivy_CT']
        #df.loc[samp.obs_names, 'ivy_MVP'] = samp.obs['ivy_MVP']
        #df.loc[samp.obs_names, 'ivy_LE'] = samp.obs['ivy_LE']
        #df.loc[samp.obs_names, 'ivy_PAN'] = samp.obs['ivy_PAN']
        #print(df.loc[samp.obs_names, 'ivy_CT'])

        #For some samples (wajd's) the raw data X is normalized already, but since we want to make sure its normalized to the same library depth over all samples,..
        #...do it again here
        #If counts layer present, uncomment these 2 lines
        #samp.X = samp.layers['counts'].copy()
        #samp.raw = samp
        sc.pp.normalize_total(samp, target_sum=1e4) #log-normalized expression in adata.X
        sc.pp.log1p(samp)
        print('Done normalizing')


        #Run liana for diffusion-based interactions IF spot resolution is high enough; otherwise just do the same thing as for contact-based
        if (diff_pairs != []):
            if(spot_res == 'low'):
                diff_res = []
                diff_names = []
                for p in diff_pairs:
                    ligand = p[0]
                    recep = p[1]
                    if(ligand in samp.var_names and recep in samp.var_names):
                        scores = contact_co_exp(ligand, recep, samp) #Should be list of scores over spots for this pair of interest
                        diff_res.append(scores)
                        diff_names.append(p[0] + '^' + p[1])

                lrdata1 = np.transpose(np.array(diff_res)) #Shd be (spot, lr pair)
                
            else:
                #Check number of spot neighbors at diff bandwidth sizes
                plot, _ = li.ut.query_bandwidth(coordinates=samp.obsm['spatial'], start=0, end=500, interval_n=20)
                plot.show()
                
                bw = 100 #From the plot, bandwidth should be around 100 to get about 6 neighbors/immediate ring with max weight
                li.ut.spatial_neighbors(samp, bandwidth=bw, cutoff=0.1, kernel='gaussian', set_diag=True)
                #**CHANGE whether I set to a variable based on version!! If liana version 1.5.0, inplace was removed so this lrdata is an adata object with X containing lr scores (spot x lr)
                diff_res = li.mt.bivariate(samp, 
                        interactions = diff_pairs,
                        local_name='morans', # Name of the function
                        global_name="morans", # Name global function
                        n_perms=100, # Number of permutations to calculate a p-value
                        mask_negatives=False, # Whether to mask LowLow/NegativeNegative interactions
                        add_categories=True, # Whether to add local categories to the results
                        nz_prop=0.2, # Minimum expr. proportion for ligands/receptors and their subunits
                        use_raw=False,
                        verbose=True
                )
                #diff_res = samp.obsm['local_scores'] #This is an adata object itself! X should be spot x lr-pair where we get local moran's stat
                lrdata1 = diff_res.X.toarray() #Spots x lr pair np array
                diff_names = diff_res.var_names

            print(f'Diffusion interaction matrix shape is {lrdata1.shape}')

        #Get spatial co-expression over all spots for contact interactions
        if(contact_pairs != []):
            contact_res = [] #List of lists
            cont_names = [] #Track contact lr pairs we can actually get co-exp scores for
            for p in contact_pairs:
                ligand = p.split("^")[0]
                recep = p.split("^")[1]
                if(ligand in samp.var_names and recep in samp.var_names):
                    scores = contact_co_exp(ligand, recep, samp) #Should be list of scores over spots for this pair of interest
                    contact_res.append(scores)
                    cont_names.append(p)
            lrdata2 = np.transpose(np.array(contact_res)) #Spots x lr pair np array
            print(f'Contact interaction matrix shape is {lrdata2.shape}')

        #Get 2d np array for this sample
        #Append this spot x pairs array to a big list (all_df) and also keep appending lr pair names..
        #..to col list -> find total number of unique lr pairs (over all samples) from that col list -> create empty df (of na's) with that many columns..
        #..-> fill in the df per sample with corresponding spots and lr pairs; will need spot names and lr pair names to index the empty df and set = corresponding sample df
        #Then in the lr score modeling, run for each lr pair but only subset spots that are not na's (in R)
        if (contact_pairs != [] and diff_pairs != []):
            new_set = np.append(lrdata1, lrdata2, axis=1) #Make 1 array that is spots x all lr pairs
            new_set = new_set.astype(float) 
            cols_order.append(list(diff_names) + list(cont_names) + ['pattern', 'patt_13', 'sample']) #List of lists of colnames
        elif(contact_pairs != [] and diff_pairs == []):
            new_set = lrdata2.astype(float)
            cols_order.append(list(cont_names) + ['pattern', 'patt_13', 'sample']) #List of lists of colnames
        elif(diff_pairs != [] and contact_pairs == []):
            new_set = lrdata1.astype(float)
            cols_order.append(list(diff_names) + ['pattern', 'patt_13', 'sample']) #List of lists of colnames
        
        regions = np.array(samp.obs['patt']) #First append general pattern assignment column
        new_set = np.append(new_set, regions.reshape(-1,1), axis=1)
        patt_13 = np.array(samp.obs['patt_13']) #Then append specifically patt13 column
        new_set = np.append(new_set, patt_13.reshape(-1,1), axis=1)
        new_set = np.append(new_set, np.array([f'{sample}']*len(samp.obs_names)).reshape(-1,1),axis=1) #Append sample names col
        all_df.append(new_set)

        spots_order.append(list(samp.obs_names)) #List of lists


        #OLD: Or only keep intersection of lr pairs
        '''
        if len(all_df) == 0: #If the array is empty (so first sample)
            all_df = lrdata.X.toarray()
            regions = np.array(samp.obs['new_ivy_region']) #Need to reshape so it has 2 dimensions and not just 1d vector
            all_df = np.append(all_df, regions.reshape(-1,1), axis=1) #Append the list of ivy regions over spots as a column
            all_df = np.append(all_df, np.array([f'{sample}']*len(lrdata.obs_names)).reshape(-1,1), axis=1) #Append sample name
            spots_order.append(list(lrdata.obs_names)) #Track spots order (to make into index later)
            cols_order.append(lrdata.var_names) #Track column names (to set col index later)
            cols_order.extend(['ivy_region', 'sample'])

        else:
            #Only keep the lr pair scores that intersect between all the samples so far (where genes are not filtered out for these lr pairs)
            #BUT across *all* samples this is only 3
            both_lrs = list(set(cols_order) & set(list(lrdata.var_names)))
            orig_col_indices = np.argwhere(np.isin(cols_order, both_lrs)).ravel() #Gives column indices of existing array that we want to keep
            orig_col_indices = np.append(orig_col_indices, [len(cols_order)-2, len(cols_order)-1]) #And keep the ivy region and sample name indices too
            all_df = all_df[:,orig_col_indices]
            cols_order = both_lrs + ['ivy_region', 'sample']

            subset = lrdata[:,both_lrs]
            new_set = subset.X.toarray()
            regions = np.array(samp.obs['new_ivy_region'])
            new_set = np.append(new_set, regions.reshape(-1,1), axis=1) #Append ivy region col
            new_set = np.append(new_set, np.array([f'{sample}']*len(samp.obs_names)).reshape(-1,1),axis=1) #Append sample names col
            all_df = np.append(all_df, new_set, axis=0) #Append this new matrix of spots x same columns to the full dataframe
            spots_order.extend(list(samp.obs_names)) #Spot (row labels)
            
        '''
        #print(f'Up to {sample} the df shape is:')
        #print(all_df.shape)

    
    all_cols = list(set([str(name) for l in cols_order for name in l])) #This is all column names - since we get unique columns, may not be in same order as cols_order (as in patt, sample being last cols)
    all_spots = [str(name) for l in spots_order for name in l]
    final_df = pd.DataFrame(np.zeros((len(all_spots), len(all_cols)))) #Should be total_spots x (unique lr pairs, patts, patt_13, sample)
    final_df[:] = np.nan #Fill with nan's for later
    final_df.columns = all_cols
    final_df.index = all_spots
    final_df.index.name = None

    #Fill in final_df per sample
    for i,sample in enumerate(samples):
        cols = cols_order[i] #Should include ivy_region, sample columns as well
        spots = spots_order[i]
        lrdata = all_df[i] #This is spots x (lr pairs, ivy_region, sample, each_region_scores (4)) numpy array
        print(lrdata.shape)
        print(sample)
        print(len(cols))
        print(len(spots))

        #print(set(spots).issubset(final_df.index)) #THIS gives true?!
        #print(set(pairs).issubset(final_df.columns))
        #print(final_df.loc[spots,cols])
        final_df.loc[spots, cols] = lrdata
    

    #IF filling in one df based on intersection of lr pairs
    '''
    final_df = pd.DataFrame(all_df)
    final_df.index = spots_order
    final_df.columns = cols_order
    print(final_df.head())'
    '''

    #final_df.to_csv(f"{start}shared_data/bulk_to_spatial_ai/output/molecular_analysis/{res}/broad_subref/select_pairs_liana.csv")

    print(final_df.head())
    




