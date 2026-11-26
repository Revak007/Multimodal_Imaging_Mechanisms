library(compositions)
library(dplyr)
library(spatstat)
#BiocManager::install("bluster")
#library(bluster)
#library(cluster)
#library(leiden)
#library(igraph)
library(stats) #Should be here by default
#library(multivariance)
library(mclust)
library(glue)

###################################################
#Fisher's test 
#Load table of spots x (cts, pattern 12, neighborhood cluster)
home = '/nfs/turbo/umms-ukarvind/shared_data/bulk_to_spatial_ai/'
#home = "Z:/shared_data/bulk_to_spatial_ai/"
res = "hest_fake_ffpe_res"
reference = "broad_subref"
all_info = read.csv(glue("{home}output/molecular_analysis/{res}/{reference}/neighborhood_info_spots.csv")) 
rownames(all_info) = all_info$X


#Create contingency table and run fishers
#Fishers: (1) What's the probability of seeing k spots of cluster if we randomly sample them from a bin of N spots of pattern 12? -> hypergeometric test
#...(2) To calculate p-vals, consider all possible tables that are more extreme than this one. Calculate probability in same way as 1) for each table..
#..then p-value = sum of probabilities <= the original (want as small as possible to reject the null which is random sampling...)

name = 'cluster_wsize_0'
interest = 'X13' #Pattern of interest - it saves with an X in front of the number!
clusters = unique(all_info[[name]])
pvals = c()
for (c in clusters){
  contingency = matrix(nrow = 2, ncol=2)
  rownames(contingency) = c(glue('Neighborhood {c}'), 'Other neighborhoods')
  colnames(contingency) = c(glue('Pattern {interest}'), 'Other patterns')
  cluster_spots = all_info[all_info[[name]] == c,] #Spots in cluster (nbd) c
  not_cl_spots = all_info[all_info[[name]] != c,] #Spots in other clusters (nbds)
  
  contingency[1,1] = nrow(cluster_spots[cluster_spots[[interest]] == 1,]) #Total number of spots in cluster c, of pattern
  contingency[1,2] = nrow(cluster_spots[cluster_spots[[interest]] == 0,]) #Total num spots in cluster c, not pattern
  contingency[2,1] = nrow(not_cl_spots[not_cl_spots[[interest]] == 1,]) #Total num spots of pattern in other clusters
  #all_considered = union(cluster_spots$X, pattern_spots$X) #These are all spots that are either pattern, cluster c, or both
  #contingency[2,2] = length(setdiff(all_info$X, all_considered)) #Total num spots of other clusters, other patterns
  contingency[2,2] = nrow(not_cl_spots[not_cl_spots[[interest]] == 0,])
  
  
  #WE want to see if cluster is associated with pattern more positively (not less)
  #print(contingency)
  t_res <- fisher.test(x = contingency, alternative = 'greater')
  pvals <- c(pvals, t_res$p.value)
  
  if(t_res$p.value < 0.05){
    print(c)
    print(t_res$p.value)
    print(t_res)
  }
  #if(t_res$p.value < 0.05){
   # print(c)
    #print(t_res)
  #}
}

padjusted = p.adjust(pvals, "BH")
print(clusters[padjusted < 0.05])


#Pattern 13 is enriched for clusters/neighborhoods 8, and 11 based on this analysis


  






