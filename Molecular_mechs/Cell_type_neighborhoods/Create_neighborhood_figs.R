library(ggplot2)
library(glue)
library(anndata)
library(compositions)
library(dplyr)
library(spatstat)
#BiocManager::install("bluster")
library(bluster)
#library(cluster)
#library(leiden)
#library(igraph)
library(stats) #Should be here by default
#library(multivariance)
#library(mclust)

library(factoextra)
library(coseq) #This package implements kmeans with transformation + penalized constraint to choose best cluster num
library(plotly)
library(gridExtra)

###################################################

#PLOTTING after clustering
start = "/nfs/turbo/umms-ukarvind/"
res = "hest_fake_ffpe_res"
reference = "broad_subref"
all_windows_clean = read.csv(glue("{start}shared_data/bulk_to_spatial_ai/output/molecular_analysis/{res}/{reference}/neighborhood_info_spots.csv")) 
all_windows_clean[all_windows_clean$X13 == 1, 'pattern_13'] = '13'
all_windows_clean[all_windows_clean$X13 == 0, 'pattern_13'] = 'Other'

#Boxplot of cluster compositions per pattern
#Want to see, for ex, 50% of spots in pattern 12 are made up of cluster 0 vs spots of other patterns only have 30% makeup of cluster 0 
#Since we'll have only ~200 of patt 13 and 9000 total, compositional difference could still mean this neighborhood is present in 1000..
#..spots in other regions and 79 in patt 13. But I think enrichment is still helpful bc we'll never have 0 spots in rest of region and..
#..70 in patt 13 for ex.

#cts = c('B.cells', 'Endothelial.cells', 'Epithelial.cells', 'malignant', 'plasmablasts', 
 #       'T.cells', 'Myeloid', 'Stromal') #bhupinder
cts = c('B.cells', 'T.cells', 'Cancer.Epithelial', 'CAFs', 'Normal.Epithelial',
              'Endothelial', 'Myeloid', 'PVL', 'Plasmablasts') #Full broad
#cts = c('B.cells', 'T.cells', 'Stromal','Myeloid','malignant','Endothelial.cells')


all_windows_inv = data.frame(clrInv(all_windows_clean[,cts]))
n = max(all_windows_clean['cluster_wsize_0']) #How many neighborhoods we have
pattern = as.factor(rep(unique(all_windows_clean$pattern_13), each = n))
neighborhood = as.factor(rep(sort(unique(all_windows_clean$cluster_wsize_0)), 2))
df = data.frame(pattern, neighborhood)
i = 1 #Track row number 
for(p in unique(pattern)){
  for(c in unique(neighborhood)){
    print(p)
    print(c)
    temp = all_windows_clean[all_windows_clean$pattern_13 == p,]
    df[i,'composition'] = nrow(temp[temp$cluster_wsize_0 == c,]) / nrow(temp)
    print(df[i, 'composition'])
    i = i+1
  }
}

ggplot(df, aes(x=neighborhood, y=composition, color=pattern)) + 
  geom_point() + 
  ggtitle(glue('Neighborhood composition in pattern 13 spots vs rest of tissue')) + 
  theme(plot.title = element_text(hjust = 0.5))


#Once we know makeup of neighborhoods in one pattern vs other, just make cell type composition plot over all spots, per neighborhood
#ggplot x is celltype, y is composition and per neighborhood
all_windows_inv = data.frame(clrInv(all_windows_clean[,cts]))
all_windows_inv['cluster_wsize_0'] = all_windows_clean$cluster_wsize_0
all_windows_inv['pattern_13'] = all_windows_clean$pattern_13
neighborhood = sort(unique(all_windows_inv$cluster_wsize_0))
p <- c()
for(i in 1:length(neighborhood)){
  c = neighborhood[[i]]
  temp = all_windows_inv[all_windows_inv$cluster_wsize_0 == c,]
  cell_types = rep(cts, each = nrow(temp))
  dat = data.frame(cell_types)
  for (ct in cts){
    col = temp[,ct]
    dat[dat$cell_types == ct,'composition'] = col
  }
  
  p[[i]] <- ggplot(dat, aes(x=cell_types, y=composition)) + 
    geom_boxplot() + ggtitle(glue('Neighborhood {c} cell type compositions')) + 
    #theme(plot.title = element_text(hjust = 0.5))
    theme(plot.title=element_text(hjust=0.5), axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1))
  
}
do.call(grid.arrange,p)




#####################################################################
#Extra figures
#JUST plot boxplot for the composition of each cell type in pattern 12 vs not pattern 12 spots belonging to neighborhood i vs not i
#WE SHOULDN'T expect major differences here, since we clustered over ALL spots so neighborhoods should have similar cell type compositions in pattern 12 vs not spots
all_windows_inv = data.frame(clrInv(all_windows_clean[,cts]))
all_windows_inv['cluster_wsize_36'] = all_windows_clean$cluster_wsize_36
all_windows_inv['pattern_12'] = all_windows_clean$pattern_12
nbds = length(unique(all_windows_clean$cluster_wsize_36))
p <- list()
for(i in 1:nbds){
  temp = all_windows_inv[all_windows_inv$cluster_wsize_36 == i,]
  
  cell_types = rep(cts, each = nrow(temp))
  pattern = as.factor(temp$pattern_12)
  dat = data.frame(cell_types, pattern)
  for (ct in cts){
    col = temp[,ct]
    dat[dat$cell_types == ct,'composition'] = col
  }
  p[[i]] <- ggplot(dat, aes(x=cell_types, y=composition, fill=pattern)) + 
    geom_boxplot() + ggtitle(glue('Neighborhood {i} cell type compositions')) + 
    #theme(plot.title = element_text(hjust = 0.5))
    theme(plot.title=element_text(hjust=0.5), axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1))
}
do.call(grid.arrange,p)


#Plot based on cluster -> x-axis is cluster instead of cell type, and we have a boxplot per cell type 
#Not super useful either but made anyway
all_windows_inv = data.frame(clrInv(all_windows_clean[,cts]))
neighborhood = as.factor(all_windows_clean$cluster_wsize_36)
pattern = as.factor(all_windows_clean$pattern_12)
col = None
p <- list()
for(i in 1:length(cts)){
  dat = data.frame(neighborhood, pattern)
  #print(dat)
  print(i)
  ct = cts[[i]]
  for (c in unique(neighborhood)){
    col = all_windows_inv[all_windows_clean$cluster_wsize_36 == c, ct]
    dat[dat$neighborhood == c,'composition'] = col
  }
  p[[i]] <- ggplot(dat, aes(x=neighborhood, y=composition, fill=pattern)) + 
    geom_boxplot() + 
    ggtitle(glue('{ct} composition')) +  #between pattern 12 spots and rest))
    theme(plot.title = element_text(hjust = 0.5))
}
do.call(grid.arrange,p)
