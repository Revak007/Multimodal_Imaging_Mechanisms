library(glue)
library(anndata)
library(stats)
#library(lme4)
library(lmerTest)
#library(clusterProfiler)
#library(org.Hs.eg.db)
#options(expressions = 5000)  # You can increase this number if necessary
library(ggplot2)
library(tidyr)
library(dplyr)
library(UCell)
library(msigdbr)
library(viridis)

###############
#TO-DO: FIX to only run for patt13 or rest of tissue same way as model_lr_genes...
#First get Ucell pathway scores per spot over all samples - so this will be spot x pathway matrix over all samples
home = "/nfs/turbo/umms-ukarvind/"
p = glue("{home}kulkarnr/Wajd-GBM/CellChat/multi_dataset/")
file_names = list.files(glue("{p}allspots_data/"))
names = lapply(file_names, function(x){ strsplit(x, "_allspots")[[1]]})
samples = lapply(names, function(x){ x[[1]]})

get_pathway_scores <- function(p){
  #Calculate Ucell scores for each sample and append to 1 matrix
  covariates = list() #This will be spot x gene matrix across all samples (log transformed) and we'll later run Ucell on this large matrix
  gene_universe <- c() #Track which genes are present across all samples for our own filtering
  
  for(i in 1:length(samples)){
    print(i)
    s = samples[i]
    adata = read_h5ad(glue("{p}allspots_data/{s}_allspots.h5ad"))
    
    #Get matrix of spot x gene (and batch)
    #Some samples are log transformed and some are not (X matrix) SO we should aggregate all raw counts and log normalize over all samples to ensure the same scale
    
    X = as.matrix(adata$layers['counts'])
    rownames(X) <- adata$obs_names
    colnames(X) <- adata$var_names
    #new_col = rep(str(unique(adata$obs['sample'])), nrow(X))
    new_col = adata$obs['sample']
    X <- cbind(X, new_col) #Add batch effect column
    colnames(X) <- c(colnames(X)[1:(ncol(X) - 1)], 'sample') #Just to make sure
    
    #Append to list
    covariates[[i]] <- X
    
    #OPTIONAL: Subset only the spots in region of interest if we want 
    #if(r == 'CT_MVP'){
    # temp = adata[adata$obs[['new_ivy_region']] %in% c('CTmvp', 'CT')] #Single bracket to extract new_ivy_region will return list of all values but not the actual values; we need double bracket 
    #} else{
    # temp = adata[adata$obs[['new_ivy_region']] == r] #This works with single bracket since == is a vectorized function in R so automatically converts into vector 
    #}
    #subset_spots <- c(subset_spots, unlist(temp$obs_names))
    
    if(length(gene_universe) == 0){
      gene_universe = adata$var_names
    }
    else{
      gene_universe = intersect(gene_universe, adata$var_names)
    }
    
  }
  
  covariates = lapply(covariates, function(x){ x[,c(gene_universe, 'sample')]}) #Only keep genes present across all samples (remove the ones that are counted in some/not others, and/or filtered out by vish in spatial seurat obj)
  final_covs  <- do.call(rbind, covariates) #Shd be spots x genes (and one col for batch)
  
  #Log normalize across all spots
  total_counts_per_spot <- rowSums(final_covs[,1:(ncol(final_covs)-1)])# Sum counts per row (spot)
  normalized_counts_matrix <- sweep(final_covs[,1:(ncol(final_covs)-1)], 1, total_counts_per_spot, "/") * 10000  # Normalize to 10,000 (same as commot calcs later, etc)
  logn_final_covs <- log1p(normalized_counts_matrix)
  logn_final_covs <- cbind(logn_final_covs, final_covs[,"sample"]) #Add the sample variable back
  colnames(logn_final_covs) <- c(colnames(logn_final_covs)[1:ncol(logn_final_covs)-1], "sample")
  
  return(logn_final_covs)
}


final_covs <- get_pathway_scores(p) #Should be large matrix of spot x genes (log normalized)

###
#Now get the pathway gene set(s) of interest 
#Run Ucell on these to get spot x pathway matrix 
hallmarks <- msigdbr(species = 'Homo sapiens', category = "H")
hallmark_names <- unique(hallmarks$gs_name)
hallmarks_sets <- list()
for(h in hallmark_names){
  genes <- unlist(hallmarks[hallmarks$gs_name == h, 'gene_symbol'])
  hallmarks_sets[[h]] <- genes
}

#REMOVE sample column so we can run Ucell
expr_only <- t(final_covs[, 1:(ncol(final_covs) - 1)])
expr_only <- as.matrix(expr_only)
mode(expr_only) <- "numeric"
final_pathways <- ScoreSignatures_UCell(expr_only, features= hallmarks_sets) #Should give scores x pathways matrix
final_pathways <- as.data.frame(final_pathways)

####
#Load the liana LR co-expression scores matrix
scores = read.csv(glue("{p}all_samps_liana_inters.csv"))
rownames(scores) = scores[['X']]

