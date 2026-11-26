import numpy as np
import matplotlib.pyplot as plt
import os
import pandas as pd
import anndata as ad
import scanpy as sc
from scipy.sparse import csr_matrix


#This file takes barcode, features, and matrix files from sc atlas -> h5ad object. 
#Instaprism takes raw counts so no processing done

def read_and_qc(sample_name, path):
    r""" This function reads the data for one 10X spatial experiment into the anndata object.
    It also calculates QC metrics. Modify this function if required by your workflow.

    :param sample_name: Name of the sample
    :param path: path to data
    """

    adata = sc.read_visium(path,
                           count_file='filtered_feature_bc_matrix.h5', load_images=True)
    adata.obs['sample'] = sample_name
    adata.var_names_make_unique() #*I added this - make unique first, then move to symbol column
    adata.var['SYMBOL'] = adata.var_names #Put gene symbols in column and use gene id's as var names
    adata.var.rename(columns={'gene_ids': 'ENSEMBL'}, inplace=True)
    adata.var_names = adata.var['ENSEMBL']
    adata.var.drop(columns='ENSEMBL', inplace=True)

    # Calculate QC metrics
    adata.X = adata.X.toarray()
    sc.pp.calculate_qc_metrics(adata, inplace=True)
    adata.X = csr_matrix(adata.X)
    adata.var['mt'] = [gene.startswith('mt-') for gene in adata.var['SYMBOL']]
    adata.obs['mt_frac'] = adata[:, adata.var['mt'].tolist()].X.sum(1).A.squeeze()/adata.obs['total_counts'] #Track fraction of mitochondrial genes

    # add sample name to obs names
    adata.obs["sample"] = [str(i) for i in adata.obs['sample']]
    #Comment out below - instead of 'S2_AA...', just make obs name 'AATC...' barcode
    #adata.obs_names = adata.obs["sample"] \
     #                     + '_' + adata.obs_names 
    adata.obs.index.name = 'spot_id'

    return adata


if __name__ == "__main__":

    home = "/nfs/turbo/umms-ukarvind/shared_data/bulk_to_spatial_ai/data/spatial/"
    ##################
    
    #FIRST load sc reference with ALL BRCA samples, filter the ones we want (HER2+, cell type info), and save
    adata = ad.read_mtx(home + "sc_references/brca_atlas/matrix.mtx") #Obs are genes, vars are cells which is the input that Instaprism takes
    #SET obs names to be from features tsv
    feat = pd.read_csv(home + "sc_references/brca_atlas/features.tsv", sep = "\t")
    l = [feat.columns[0]] #Since the column title is the first gene
    l.extend(list(feat.iloc[:,0]))
    adata.obs_names = l

    #Then set var names to be from barcodes file
    bcodes = pd.read_csv(home + "sc_references/brca_atlas/barcodes.tsv", sep = "\t")
    m = [bcodes.columns[0]] #Since column title is the first barcode
    m.extend(list(bcodes.iloc[:,0])) 
    adata.var_names = m

    #Then filter based on csv to get 1) Desired subtype spots only and 2) Create and fill celltype obs column
    meta = pd.read_csv(home + "sc_references/brca_atlas/Whole_miniatlas_meta.csv")
    type = 'HER2+'
    subtype = meta[meta['subtype'] == type] #These are are all cells from subtype patients
    inter = list(set(subtype['NAME']) & set(adata.var_names)) #These are subtype pat cells that are in the matrix.mtx too
    adata = adata[:, inter]

    #Add patient label (spot labels are in format "patientid_spotid")
    patient_l = list(map(lambda x: x.split("_")[0],adata.var_names))
    adata.var['patient'] = patient_l

    #REMOVE any samples based on the integrative paper: https://www.nature.com/articles/s41597-024-03127-0#Sec2
    #Here, we only remove 1 sample that comes from post-treatment -> CID4066
    print(adata)
    print(adata.var['patient'])
    adata = adata[:,adata.var['patient'] != 'CID4066']
    print('After removing patient')
    print(adata)

    #Basic QC to filter cells and genes
    min_cells = 20 #Very basic analysis can even have 5 but I want to be a bit more strict 
    sc.pp.filter_cells(adata, min_genes=200, inplace = True) #Typically want cells that express between 200-500 genes
    sc.pp.filter_genes(adata, min_cells = min_cells, inplace=True)
    print('After basic qc')
    print(adata)


    #Add cell type labels
    #First get just the cells we have post filtering above
    subtype = subtype[subtype['NAME'].isin(adata.var_names)] 

    #Then check order of varnames/cells - should be same as inter
    #all(adata.var_names == inter) #To check
    #subtype['NAME'] = pd.Categorical(subtype['NAME'], categories = inter, ordered = True) #Convert barcode names to categorical so that we can reorder the rows in the order of 'inter' 
    #subtype = subtype.sort_values('NAME')
    #adata.var['celltype'] = list(subtype['celltype_major']) #NEED to convert to list otherwise var names needs to be equal to indices of subtype 
    subtype.index = subtype['NAME']
    adata.var['celltype'] = subtype.loc[list(adata.var_names), 'celltype_major']
    print(adata.var['celltype'])

    #NOW get highly variable genes since we don't want to use all 29k for computational reasons (as input into instaprism)
    #THIS affects deconv since it looks for intersect btwn this & spatial data!! Don't do this 
    #adata.layers['count'] = adata.X #genes by cells
    #adata = adata.transpose() #Transpose to cells x genes for scanpy func
    #print('After tranposed, pre-processing')
    #print(adata)
    #sc.pp.normalize_total(adata, inplace=True, target_sum=1e6)
    #sc.pp.log1p(adata)
    #sc.pp.highly_variable_genes(adata)
    #adata = adata[:, adata.var['highly_variable']]
    #adata.layers['log_norm'] = adata.X
    #adata.X = adata.layers['count'] #Get original raw counts again
    #adata = adata.transpose() #MAKE it gene x cells again
    #print('After processing, transpose back to gene x cell')
    #print(adata) 

    #Now save this adata obj, the matrix of raw counts (with labels), and the cell type as vector
    p = home + "sc_references/brca_atlas/her2+/"
    adata.write_h5ad(p + f"{type}_cts_full_pretreat.h5ad")
    raw_counts = pd.DataFrame(adata.X.toarray()) #Should have genes filtered out
    raw_counts.index = list(adata.obs_names)
    raw_counts.columns = list(adata.var_names)
    raw_counts.to_csv(p + f"{type}_sc_raw_full_pre_treat.csv")
    adata.var['celltype'].to_csv(home + f'{type}_types_full_pretreat.csv') #This should have the barcode labels too since adata.var['celltype'] should be a series
    

    ###################
    #Create umap of sc dataset
    '''
    adata = ad.read_h5ad(home + f"sc_references/brca_atlas/her2+/HER2+_formatted_cts.h5ad")
    adata = adata.transpose() #Make it cells x genes (was genes x cells for instaprism purpose)
    sc.pp.neighbors(adata, n_neighbors = 100, use_rep = 'X')
    sc.tl.umap(adata)
    print('plotting first umap')
    sc.pl.umap(adata, color = 'celltype', 
               title = 'Single cell reference',
               save = 'sc_reference_umap.png')
    '''

    #######################################
    #Now format the spatial data
    #Read in one adata at a time, aggregate, and save as 1 big adata obj with raw counts
    #Convert ensembl ids to gene symbols in R
    '''
    path = home + 'HEST_HER2+/st/'
    all_s = []
    for filename in os.listdir(path):
        full_path = os.path.join(path, filename)
        adata = ad.read_h5ad(full_path)
        adata.obs['sample'] = [filename.split(".")[0]] * len(adata.obs_names)
        all_s.append(adata)

    combined = ad.concat(all_s, axis=0) #This doesn't concat the uns spatial info!!
    combined.obs_names_make_unique()

    #REMOVE the ambiguous reads (ones that could be multiple genes -> likely happens if read is in btwn 2 genes/genes are..
    #..physically close)
    check_ambig = list(map(lambda x: x[0]!='_', combined.var_names))
    names = combined.var_names[check_ambig]
    combined = combined[:,names]
    combined.write_h5ad(path + "all_s.h5ad")

    #FOR one sample at a time, need to specify the img_key!!
    #sc.pl.spatial(adata2, color = 'total_counts_mito', img_key = 'downscaled_fullres')
    '''
    #############################
    #IF spatial data just comes in filtered_features_bc_matrix form
    #Just 1 slide for this FFPE data
    #NOTE: MAKE SURE the sample name(s) = FFPE image name(s) which is/are also = sample name(s) in the tile adata obj (from save_both_dataset_tiles)!!
    #adata = read_and_qc(sample_name='CytAssist_FFPE_full-fixed', path = home + "visium_paper_samp/")
    #adata.write_h5ad(home + "visium_samp.h5ad")

