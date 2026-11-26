library(ggplot2)
library(glue)
library(anndata)
library(compositions)
library(dplyr)
library(spatstat)
#BiocManager::install("bluster")
#library(bluster)
#library(cluster)
#library(leiden)
#library(igraph)
#library(stats) #Should be here by default
#library(multivariance)
#library(mclust)

#library(factoextra)
library(coseq) #This package implements kmeans with transformation + penalized constraint to choose best cluster num
library(plotly)
library(gridExtra)
#########################################################
#Define functions first

avg_comps <- function(indices, temp){
  #This function operates per sample. 
  #It takes temp, a dataframe that is spots x cell type (compositions) (among other columns) and indices, a list of k (row) indices we want to avg the compositions over..
  return(colMeans(temp[as.numeric(indices), cts]))
}

get_windows_s <- function(s, deconv, all_windows, cell_types, neighbors = 0, avg = FALSE, interest = 'None'){
  #This function calculates average clr comp for all windows in a sample
  
  #Arguments:
  #s: Name of sample
  #deconv: Full adata object with deconv results (spots x cell type), pattern info, and x,y coordinates
  #all_windows: the resulting dataframe which is windows (same as spots when we allow overlap spot is center of window) x cell type comp (and other cols)
  #cell_types: List of cell types
  #neighbors: number of neighbors to include in a window
  #**avg: IF we want to even calculate nearest neighbors and take avg of composition. If this is FALSE (default), we just return spot x composition dataframe
  #interest: If we later want to do neighborhood enrichment for a certain pattern
  
  #1) Get dataframe of spot x cell type composition for this sample
  samp = deconv[deconv$obs['sample'] == s]
  comps = data.frame(samp$obs[cell_types])
  rownames(comps) <- samp$obs_names #To clarify
  
  
  if(avg){
    #2) Calculate nearest neighbor indices per point.
    df2 = data.frame(row.names = rownames(df)) #This will have average comp of cts, and indices column (indices column will have the k neighbors) for this sample
    df2[,cts] = rep(rep(0,length(cell_types)),nrow(df2))
    
    #Get the k neighbor indices as vector, per spot
    for (i in 1:neighbors){
      indices = nnwhich(samp$obs['x'], samp$obs['y'], k=i) #This will give 1 number per point representing index of kth nearest neighbor (3rd nearest point, etc)
      if(i==1){
        df2[,'indices'] = indices
      }
      else{
        df2[,'indices'] = paste(df2[,'indices'], indices, sep = ',') #SO each value in 'indices' column will be a string like "0,9,25,3' etc
      }
    }
    
    #3) Calculate average cell type composition over k neighbors per spot (treating each spot as center of its own window). Either on all spots or on top attn spots
    num_indices = strsplit(df2[,'indices'], ',') #Convert string of k neighbors into k indices per spot -> so this should be list of lists
    result = lapply(num_indices,\(indices) avg_comps(indices, comps))
    result_transposed = do.call(rbind, result) #Since in an assignment like this, we need each vector in list to be down the rows, not the way result is currently
    print(result_transposed) #Double check the format/dimensions -9/16
  
    #Coseq package can take the transform for us, but it expects count data so I believe it normalizes after transforming which we don't want/need
    #In my data, since we take average over window, we don't have exact 0's in the data (very small values though). Either zero-inflate before clr if we do have 0's, or take ilr
    result_transposed = data.frame(clr(result_transposed)) #Take the transform of averaged compositions (per row, by default)
    rownames(result_transposed) = samp$obs_names #To clarify
      
    all_windows[samp$obs_names, cell_types] = result_transposed
    all_windows[samp$obs_names, 'indices'] = df2[samp$obs_names, 'indices']
    all_windows[samp$obs_names, 'sample'] = samp$obs['sample']
  }
  
  else{
    comps = data.frame(clr(comps)) #TAKE clr transform even if not averaging over a window! Since we are clustering via euclidean distance later
    all_windows[samp$obs_names, cell_types] = comps
    all_windows[samp$obs_names, 'sample'] = samp$obs['sample']
  }
  
  if(interest != 'None'){
    bool = unlist(samp$obs['patt'] == interest)
    all_windows[samp$obs_names, interest] = bool #Should be all spots (since this func is just to average over windows if we want)
  }
  
  return(all_windows)
  
}


###################
#Now load in all data and run
#For each sample, 1) get x,y coordinates of all spots, 2) calculate k nearest neighbors per spot to create windows, 3) take avg composition in each window
#4) set in bigger dataframe

home = "/nfs/turbo/umms-ukarvind/"
#home = 'Z:/'
cts = c('B-cells', 'T-cells', 'Cancer Epithelial', 'CAFs', 'Normal Epithelial',
        'Endothelial', 'Myeloid', 'PVL', 'Plasmablasts') #Full broad 

#cts = c('B cells', 'Endothelial cells', 'Epithelial cells', 'malignant', 'plasmablasts', 
 #      'T cells', 'Myeloid', 'Stromal')

#cts = c('B cells', 'T cells', 'Endothelial cells', 'Stromal', 'malignant', 'Myeloid')


#0) Load full deconv obj
res = "hest_fake_ffpe_res"
reference = "broad_subref"
all_spots = read_h5ad(glue('{home}shared_data/bulk_to_spatial_ai/output/molecular_analysis/{res}/{reference}/all_spot_patts_deconv.h5ad')) #This also has pattern info in a col
samples = unlist(unique(all_spots$obs['sample']))


#IF we want to get composition of window, but if spot resolution is low to begin with we don't need this
# radii = c(1:3) #The GraphITE paper says they limit their cell neighborhood to be 30-300 microns based on cell sizes (lymphocytes btwn 7-20, tumor cells btwn 15-50). If we follow similarly based on literature,
# #... this is anywhere from 1-3 radii away (since distance btwn center of spots is 100 microns in visium)
# neighbors = c() #This is a list of num neighbors in window to try
# running = 0
# for (r in radii){
#   running = running + 6*r
#   neighbors = c(neighbors, running)
# }

neighbors = c(0)
for (n in neighbors){
  n = 0
  print(n)
  
  #First create windows
  #This dataframe will track composition of ALL windows over ALL samples
  #Will also have column named indices to track the indices of every spot/window
  all_windows = data.frame(row.names = all_spots$obs_names)
  all_windows[,cts] = rep(rep(0,length(cts)),length(all_spots$obs_names))
  all_windows[,'sample'] = all_spots$obs['sample']
  all_windows[,'indices'] = rep('0',length(all_spots$obs_names)) #This will remain all 0's if we don't have windows!
  all_windows[,'13'] = rep(0, length(all_spots$obs_names)) #GENERALIZE to any pattern later!
  
  for (s in samples){
    print(s)
    all_windows = get_windows_s(s, all_spots, all_windows, cts, n, interest = '13')
  }
  
  #Remove na's
  all_windows_clean = na.omit(all_windows)
  
  #Use bluster for graph based clustering
  #NOTE: Below paper describes how modularity optimization based clustering does not perform well for small communities/a lot of clusters which could be happening with our data, especially smaller windows
  #https://www.pnas.org/doi/10.1073/pnas.0605965104
  
  #set.seed(101) # just in case there are ties.
  #np <- NNGraphParam(k=20, cluster.fun="leiden") #Try louvain if not leiden
  #graph.out <- clusterRows(all_windows[,cts], np, full=TRUE) 
  #clusters <- graph.out$clusters
  #all_windows_clean[,'cluster'] = clusters
  
  #Calculate silhouette scores -> first per sample, then average over all samples
  #sil <- approxSilhouette(all_windows[,cts], clusters)
  #print('Mean silhouette score from leiden clustering is')
  #print(mean(sil$width))
  
  #USE mclust to run gmm 
  #mod = Mclust(all_windows[,cts])
  #print('Summary of gmm')
  #print(summary(mod))
  #plot(mod, what="BIC")
  
  #Try just k-means, but with different criteria
  #TO-DO: 1/27/25: 
  #FIRST check if sc tl umap has different functionality than umap UMAP...
  #0) SHOULD we even find neighborhoods this way or just cluster spots themselves since its anywhere from 50-100 cells in a spot??
  #1) Create spatial plot of spots colored w pattern so we know how many neighbors if even needed
  #3) Run this analysis without 'windows' and just across spots 
  
  
  clr_res <- coseq(all_windows_clean[,cts], K = 2:25, transformation = 'none', normFactors = 'none',
      model='kmeans', nstart=1, iter.max =30)
  print(summary(clr_res))
  #I THINK that its plotting some kind of normalized version per cluster below since it doesn't match the means we see 
  #plot(clr_res)$boxplots+ scale_x_discrete(labels=c("1" = cts[1], "2" = cts[2],"3" = cts[3], "4" = cts[4], "5" = cts[5], "6" = cts[6], "7" = cts[7], "8" = cts[8], "9" = cts[9])) + theme(axis.text.x = element_text(face="bold",
   #                                 size=5, angle=15)) + xlab("Cell type") #Y axis label doesn't work somehow
  
  clusters = data.frame(assay(clr_res)) #This is df of spots x clusters (one hot encoded)
  cluster_info <- (clusters %>%  #Convert one hot encoded into factors
   rowwise() %>% 
    mutate(remade = which.max(c_across(colnames(clusters)))) %>%
    ungroup %>%
    mutate(remade = factor(remade)))$remade
  
  all_windows_clean[,glue('cluster_wsize_{n}')] = as.numeric(cluster_info)
  
  #NOTE 9/10: Too much memory to calculate silhouette bc of huge distance matrix -> we can decide from the 3 neighbor numbers based on fisher's test result? And/or literature..
  #..regarding paracrine signaling
  
  #TRY kmeans using regular optimization criteria (silhouette) to decide k
  #fviz_nbclust(all_windows_clean[,cts], kmeans, method = 'silhouette')
  #set.seed(123)
  #km.res <- kmeans(all_windows_clean[,cts],4, nstart = 25) #It will try 25 different start values and pick the best one
  #all_windows_clean[,glue('cluster_wsize_{n}')] = as.numeric(km.res$cluster)
  
}

#'all_windows_clean' should have cts, pattern 12, sample, x, y, and cluster assignment for each window size. Save as csv to use in fisher's calcs
write.csv(all_windows_clean, glue('{home}shared_data/bulk_to_spatial_ai/output/molecular_analysis/{res}/{reference}/neighborhood_info_spots.csv'))#
#write.csv(all_windows_clean, "neighborhood_pattern_info.csv")


#Next to-do: 1) Metric for how good this clustering is?? 2) Fisher's test in diff script. 3) Calculate centroids of clusters..
#..of interest
#Fisher's test in a different script 












