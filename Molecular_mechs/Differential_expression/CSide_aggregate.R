library(Seurat)
#devtools::install_github('satijalab/seurat-data')
#library(SeuratData)
library(patchwork)
library(dplyr)
library(ggplot2)
library(glue)
library(anndata)
library(grid)
library(tidyr)

#options(timeout = 600000000) ### set this to avoid timeout error
#CFLAGS="-I/sw/pkgs/arc/stacks/gcc/10.3.0/gsl/2.7/include"
#LDFLAGS = "-L/sw/pkgs/arc/stacks/gcc/10.3.0/gsl/2.7/lib -lgsl -lgslcblas -lm"

#devtools::install_github("dmcable/spacexr", build_vignettes = FALSE)
library(spacexr)
library(spatstat)
library(hdf5r)
library(data.table)
library(purrr)
#install.packages("rjson")
library("rjson")
library(doParallel)
library(foreach)
set.seed(123)

#GENERAL C-SIDE NOTE: C-side takes in raw counts but we are only including spots that have corresponding CT proportions from deconv. So it's the same QC for GIST + here basically.
#Summary of changed parts from original Cside code: (1) In exvar cell to cell interactions function, using median threshold value to calculate target spots.
#(2) In exvar cell to cell, actually using proportion of cell type of interest (as they originally stated in github repo/paper) to weigh the total uMI count @ each spot
#(3) Setting doublet certain/uncertain/singlet class (results_df) before calculating exvar since our deconv is not RCTD
#(4) Converting from pixels to microns to calculate exvar 
#(5) Combining columns from all covariates to make 1 design matrix/sample
#(6) Redefining the general run Cside functions to test gene significance for all covariates when we have more than 1 + return whether a gene is sig/not for all covariates (not just best one)!!

#Changes to make for different contexts: 
#(1) Specify path to deconv adata matrix when creating spatial object per sample -> whole tissue vs certain regions
#(2) Change explanatory variable to be either density (default in Cside) or distance (higher value for further away spots)

#FOR THIS H&E-molecular project, everything up to the *** line is done on a per sample basis - creating rctd obj w/deconv results and creating covariate vector
#After that, if we would like to aggregate across samples keep running to get df of all covariates + 1 RCTD obj
#Then, we plot results!!


####################################################################################
#Load all samples' ST
home = "/nfs/turbo/umms-ukarvind/"
#p = glue("{home}shared_data/bulk_to_spatial_ai/data/spatial/HEST_HER2+/st/all_s.h5ad")
reference = "broad_subref"
p = glue("{home}shared_data/bulk_to_spatial_ai/output/molecular_analysis/hest_fake_ffpe_res/{reference}/all_spot_patts_deconv.h5ad")
print('Loading in the counts matrices')

just_s = c('SPA144','SPA146','SPA121','SPA142','SPA135','SPA139','SPA147','SPA124','SPA134','SPA128','SPA145','SPA131','SPA122','SPA148',
           'SPA119','SPA125','SPA143','SPA140','SPA123','SPA129','SPA138','SPA141','SPA137','SPA136','SPA130','SPA126','SPA132','SPA120','SPA133')

#patt13_s = c('SPA120','SPA121','SPA125','SPA139','SPA140')

adata = read_h5ad(p)
print('Done loading all samples st')

#If we want to subset:
#Include only samples that have >10 patt 13 spots
#Goal is to hopefully make cell type specific comparison less skewed but still investigate differences in patt 13 vs others

#samples <- c('SPA120','SPA121','SPA125','SPA139','SPA140') #from spatialdm analysis
#remaining <- setdiff(just_s, samples)
#more <- sample(remaining, length(samples))
#samples <- c(samples, more)
#print(glue('Working with the following samples: {samples}'))
#adata = adata[adata$obs[,'sample'] %in% samples]

########################
#Get df of covariate(s)
interest = '13'
df = data.frame(adata$obs['patt'] == interest)
colnames(df) = c(glue('patt_{interest}'))
df[,glue('patt_{interest}')] <- as.numeric(df[,glue('patt_{interest}')])

##################
#Get sc reference - to create RCTD obj below
#p2 = glue("{home}shared_data/bulk_to_spatial_ai/data/spatial/sc_references/Bhupinder_2021.processed.seurat.RData")
p2 = glue("{home}shared_data/bulk_to_spatial_ai/data/spatial/sc_references/brca_atlas/her2+/HER2+_cts_full_pretreat.h5ad") #OLD broad institute dataset
#p2 = glue("{home}shared_data/bulk_to_spatial_ai/data/spatial/sc_references/Wu_2021.processed.seurat.RData")


#LOAD bhupinder dataset and only subset HER2+ patients
#load(p2)
#samps = c("HER20031", "HER20069", "HER20161", "HER20176", "HER20308", "HER20337")
#cells_to_keep = WhichCells(processed.seurat, expression = patient %in% samps)
#new_subset <- processed.seurat[,cells_to_keep]

#OR load full broad (all her2+ pats, from raw matrix of counts) or my own subset broad
sc = read_h5ad(p2) 

#OR load broad subset (processed by integrative paper)
# load(p2)
# samps = c('CID45171', 'CID3921', 'CID3838','CID3586', 'CID4066')
# subset = WhichCells(processed.seurat, expression = patient %in% samps)
# new_subset <- processed.seurat[,subset]
# rm_epi = WhichCells(new_subset, expression = celltype != 'Epithelial cells') #SINCE there was only 1 in the 2 HER2+ samples here
# new_subset <- new_subset[,rm_epi]


###
#CHECK for bhupinder
#LOOK at her2 counts
# epi = subset(x = new_subset, subset = celltype == "Epithelial cells")
# tumor = subset(x = new_subset, subset = celltype == "malignant")
# her2_epi_counts = epi@assays$RNA$counts['ERBB2',]
# her2_tumor_counts = tumor@assays$RNA$counts['ERBB2',]
# 
# hist(her2_epi_counts)
# hist(her2_tumor_counts)
# #These are too similar!! We'd want normal epithelial cells to have less her2 counts than tumor!
# 
# #LOOK at her2 counts in other sc reference (broad institute)
# p3 = glue("{home}shared_data/bulk_to_spatial_ai/data/spatial/sc_references/brca_atlas/her2+/HER2+_formatted_cts.h5ad")
# broad_ad = read_h5ad(p3)
# epi_broad = broad_ad[,broad_ad$var['celltype'] == 'Normal Epithelial']
# tumor_broad = broad_ad[,broad_ad$var['celltype'] == 'malignant']
# her2_epi_counts_br = t(epi_broad$X)['erbb2']

###
#REMOVE plasmablasts if full broad since too few for rctd -> so cside will not consider plasmablasts either
#Should be fine since usually very small amount anyway
#sc_filtered = sc[,sc$var['celltype'] != 'Plasmablasts']

#Get cell type labels and counts
#For bhupinder or the broad (wu et al) subset
#sc_counts = as.matrix(new_subset@assays$RNA$counts) #should be gene x cell
#cell.type.labels <- as.character(new_subset@meta.data$celltype)
#Full broad
sc_counts <- sc$X #This alone is ~73 gb. Should be labeled; gene x cell here. From the broad institute
cell.type.labels <- as.character(sc$var$celltype) #For broad


#Replace spaces and dashes (if any) with periods in labels since R will do this anyway when loading in the deconv output below
cell.type.labels <- lapply(cell.type.labels, function(x) ifelse(length(strsplit(x," ")[[1]]) == 2, paste(strsplit(x," ")[[1]][1], strsplit(x," ")[[1]][2], sep = "."), x))
cell.type.labels <- lapply(cell.type.labels, function(x) ifelse(length(strsplit(x,"-")[[1]]) == 2, paste(strsplit(x,"-")[[1]][1], strsplit(x,"-")[[1]][2], sep = "."), x))
cell.type.labels <- as.factor(unlist(cell.type.labels))
names(cell.type.labels) <- colnames(sc_counts)

#Only keep the genes that intersect btwn reference and spatial (~500)
both = intersect(rownames(sc_counts), colnames(adata$X))
sc_counts = sc_counts[both,]

###########################################################################
#Create 1 RCTD object with aggregate over all samples -> To do this, we just need 3 things: The full normalized aggregate adata obj, the names of top attn spots from all_w_attn..etc., and the covariate matrix
#We are treating aggregate as '1 sample' for Cside purposes, but normalization is done within cside so just pass in raw counts
#1) Import anndata over ALL samples and get raw counts matrix from there. 2) Get pos coords also from anndata matrix, 3) Use this to create spatialRNA obj + use any samples' sc reference to make rctd obj
#4) Import deconv weights also from anndata obj

counts = t(adata$X) #Need to be gene x spot too 

#Get deconv result
data = data.frame(adata$obs['B-cells'], adata$obs['Endothelial'], adata$obs['Normal Epithelial'], adata$obs['Cancer Epithelial'], adata$obs['Plasmablasts'],
                  adata$obs['T-cells'], adata$obs['Myeloid'], adata$obs['CAFs'], adata$obs['PVL'])
#data = data.frame(adata$obs['B cells'], adata$obs['Endothelial cells'], adata$obs['Myeloid'], adata$obs['T cells'], 
 #                 adata$obs['Stromal'], adata$obs['malignant']) #For broad subset (processed from paper, wu et al)

#Get corresponding x,y positions of counts
pos <- data.frame(adata$obsm$spatial) 
rownames(pos) <- adata$obs_names #Assuming the coords are in the same order which they should be since I concatenated adata objs in order in helper.py

#Now create SpatialRNA obj, convert to RCTD, add weights, and return
#rownames(counts) = make.names(rownames(counts), unique=TRUE) #MAKE rownames of counts matrix unique if not already...
mode(counts) <- 'integer' #CONVERT to integer since that's what spatialRNA works with. Ours won't be integers since its log normalized but we can coerce it; rounds down
s_rna <- SpatialRNA(pos, counts) #Recall, counts here need to be gene x spot
ref <- Reference(sc_counts, cell.type.labels, min_UMI = 20) #Just make min library depth small since we aren't actually using the ref later anyway!!
agg_rctd <- create.RCTD(s_rna, reference = ref) #THIS doesn't work bc it can't find more than 10 DE genes in each cell type (vs others) from single cell... There should be >10; not sure why its saying this..
#..but since we want to run cside this part isn't as important I think
agg_rctd <- import_weights(agg_rctd, data) #Import deconv info
print(glue('Done creating aggregate rctd obj'))


#Set per spot singlet or doublet info 
# #Helper func per row
per_row <- function(rowvec){ #rowvec is one row from weights, t is one row from temp (results_df) we're filling in
  cts <- names(rowvec)
  indices <- order(rowvec,decreasing=TRUE) #Gives cell type indices in decreasing order
  sum <- sum(rowvec[c(indices[1],indices[2])]) #Get sum of top 2 cell type props for this spot
  #Now set the mode. If max cell type is >0.8 in prop, single CT. If the sum >=0.6, mostly two CT. If sum is btwn 0.4 and 0.6,
  #..mostly 2 CT but unsure. If sum <0.5, reject.
  
  if(rowvec[indices[1]] >= 0.8){
    rowvec['spot_class'] <- "singlet"
  }
  else if(sum >= 0.6){
    rowvec['spot_class'] <- "doublet_certain"
  }
  else if(sum >=0.45 & sum <0.6){
    rowvec['spot_class'] <- "doublet_uncertain"
  }
  else{
    rowvec['spot_class'] <- "reject"
  }
  if(rowvec['spot_class'] != "reject"){
    rowvec['first_type'] <- cts[indices[1]]
  }
  else{
    rowvec['first_type'] <- "NA"
  }
  rowvec['second_type'] <- cts[indices[2]]
  
  return(rowvec)
  
}

temp <- data.frame(matrix(nrow = nrow(agg_rctd@results$weights), ncol = 3))
r <- apply(agg_rctd@results$weights, 1, per_row)
r <- t(r)
j=1
for(row in 1:nrow(r)){
  temp[row,] <- r[row,c('spot_class','first_type','second_type')]
  j <- j+1
}
agg_rctd@results$results_df <- temp

#SET mode of whole object
set_mode <- function(rctd){
  rctd@config$RCTDmode <- "full"
  rctd@config$doublet_mode <- "full"
  return(rctd)
}
agg_rctd <- set_mode(agg_rctd)


#NOW, flip the coordinates (so when we plot covariate later, it looks like deconv result)
flip_coords <- function(rctd){
  rctd@originalSpatialRNA@coords[["y"]] = -rctd@originalSpatialRNA@coords[["y"]]
  rctd@spatialRNA@coords[["y"]] = -rctd@spatialRNA@coords[["y"]]
  return(rctd)
}
agg_rctd <- flip_coords(agg_rctd)


##########################################
#RUN Cside (single sample)
vec = unlist(df)
names(vec) <- rownames(df)

#cell_types = c('B.cells', 'Endothelial.cells', 'Epithelial.cells', 'malignant', 'plasmablasts', 'T.cells', 'Myeloid', 'Stromal')
cell_types = as.character(unique(cell.type.labels)) #From sc reference
agg_rctd_res <- run.CSIDE.single(agg_rctd, vec, cell_types = cell_types,
                                 doublet_mode=F, cell_type_threshold = 4, weight_threshold = 0.80) 
#Need to have very low cell type threshold so we can include all cell types in the modeling but will only look at results of epi, endo, stromal, malig (of interest).
#This threshold defines 1) How many spots belonging to 0 and 1 of covariate we need, and 
#..2) Sum of cell type A proportions over all spots in 0 and all spots in 1 need to be > threshold/2 

#Run the below lines to verify the second point
#X2 <- build.designmatrix.single(agg_rctd, vec)
#barcodes <- rownames(X2)
#region_thresh <- cell_type_thresh/2 #Decide what this is
#r1 <- barcodes[X2[,2] < 0.5] #Spots belonging to covariate = 0
#r2 <- barcodes[X2[,2] > 0.5] #Spots belonging to covariate = 1
#aggregate_cell_types(agg_rctd, r2, doublet_mode = FALSE) >= region_thresh #Checks if the sum of cell type props in r1 and r2 > thresh/2 (can also just print aggregate func result)

#Some stats on spatial data: 
#Smallest = plasmablasts with total sum of 2. Then B cells at 3, T cells at 6, malignant also at 6.7, stromal at 19.8, myeloid at 20.2,
#..endothelial at 32.2, and epithelial at 109.7
#Plasmablast proportion sum is 142 in rest of spots (non-patt) and that's minimum (plus b cells at 138)
#***BUT this could make sense because ofc we have less spots in cov=1 but also, less immune infiltration!!

#save.image('/nfs/turbo/umms-ukarvind/shared_data/bulk_to_spatial_ai/output/molecular_analysis/cside_res_discrete_agg_broad_full.RData')
print('DONE successfully!')
# #Then run default population inference on only the refractory group samples, and the other group samples. Get the non overlapping genes
# #...And/or run meta regression

###################
#Some tests
# filter_genes <- function(puck, threshold = 5e-5, batch_size = 1000) {
#   message(c('filter_genes: filtering genes based on threshold = ', threshold))
#   gene_means <- numeric(length(rownames(puck@counts))); names(gene_means) <- rownames(puck@counts)
#   n_batches <- ceiling(length(gene_means) / batch_size)
#   for(j in 1:n_batches) {
#     if(j < n_batches)
#       index_range <- (1:batch_size) + (j-1)*batch_size
#     else
#       index_range <- (1 + (n_batches-1)*batch_size):length(gene_means)
#     norm_counts <- sweep(as.matrix(puck@counts[index_range,]),2,puck@nUMI,'/')
#     gene_means[index_range] <- rowMeans(norm_counts)
#   }
#   gene_list_tot <- names(which(gene_means > threshold))
#   if(length(grep("mt-",gene_list_tot)) > 0)
#     gene_list_tot <- gene_list_tot[-grep("mt-",gene_list_tot)]
#   return(gene_list_tot)
# }
# gene_list_tot <- filter_genes(agg_rctd@originalSpatialRNA, threshold = 0)
# intersect(gene_list_tot, rownames(cell_type_info[[1]]))

#########################
#Uncomment this after cside is done -3/3/25
#SAVE Cside res in csv without overlapping with DE genes 
#(1) Run thru IPA to get upstream reg, 
#(2) Go back to my orig spatalk filtering method (pattern-specific LR pairs not in union of non-patt regions) that assumes upstream regs (l's and r's)..
#..may not be found DE. See if any of these Ls or Rs are upstream regs from (1)

# home = "/nfs/turbo/umms-ukarvind/"
# pattern = 13
# ref = 'broad_subref'
# #method = glue("top%_20_pattern_{pattern}") #CHANGE based on which attention spots we are considering! Here, we use top 20% attn scores belonging to pattern 12 tiles for our covariate
# load(glue('{home}shared_data/bulk_to_spatial_ai/output/molecular_analysis/cside_res_discrete_agg_broad_full.RData'))
# 
# #I wouldn't trust immune results as much since we only have total 3 or 6 proportion sum across patt13 spots
# #Malignant is also summed to only ~6 (vs 400 in cov=0) so it only has 1 DE gene
# #T, B, malignant, and plasmablasts have <3 DE genes each because so few represented in cov=1
# 
# #Resulting df explained:
# #Mean 0 is log2 of average normalized(? I believe, since it always seems to be 0.0 something..)
# #..exp across cov=0 spots. Similar for mean_1. Log fc is log2 of (mean exp over cov=1)/(mean exp over cov=0)
# #ONLY save those with log fc > 0.5
# thresh = 0.5
# Tcells = agg_rctd_res@de_results$sig_gene_list$T.cells
# #Tcells = Tcells %>% filter('log_fc' < -thresh | 'log_fc' > thresh)
# Tcells = Tcells[Tcells$log_fc < -thresh | Tcells$log_fc > thresh,]
# 
# cafs = agg_rctd_res@de_results$sig_gene_list$CAFs
# cafs = cafs[cafs$log_fc < -thresh | cafs$log_fc > thresh,]
# 
# tumor = agg_rctd_res@de_results$sig_gene_list$Cancer.Epithelial
# tumor = tumor[tumor$log_fc < -thresh | tumor$log_fc > thresh,]
# 
# endo = agg_rctd_res@de_results$sig_gene_list$Endothelial
# endo = endo[endo$log_fc < -thresh | endo$log_fc > thresh,]
# 
# myeloid = agg_rctd_res@de_results$sig_gene_list$Myeloid
# myeloid = myeloid[myeloid$log_fc < -thresh | myeloid$log_fc > thresh,]
# 
# plasma = agg_rctd_res@de_results$sig_gene_list$Plasmablasts
# plasma = plasma[plasma$log_fc < -thresh | plasma$log_fc > thresh,]
# 
# 
# path = glue("{home}shared_data/bulk_to_spatial_ai/output/molecular_analysis/hest_fake_ffpe_res/{ref}/cside_res/")
# write.csv(Tcells, glue("{path}tcells_cside.csv"))
# write.csv(cafs, glue("{path}cafs_cside.csv"))
# write.csv(endo, glue("{path}endo_cside.csv"))
# write.csv(myeloid, glue("{path}myeloid_cside.csv"))
# write.csv(tumor, glue("{path}tumor_cside.csv"))
# write.csv(plasma, glue("{path}plasma_cside.csv"))

###############################
#LOOK at results and intersection with DE genes (without checking direction from general DE...)
# path = "Z:/" #"/nfs/turbo/umms-ukarvind"
# pattern = 12
# method = glue("top%_20_pattern_{pattern}") #CHANGE based on which attention spots we are considering! Here, we use top 20% attn scores belonging to pattern 12 tiles for our covariate
# load(glue('{path}/kulkarnr/slideflow_test/slideflow_sammy/Clustering_res/cside/cside_res_single_{method}_discrete_agg_raw.RData'))
# 
# #Import general DE genes to see if any overlap
# p = glue("{path}/kulkarnr/slideflow_test/slideflow_sammy/Clustering_res/DE_co-occurrence/alls_DE_patt12_top20%_attn_only.csv")
# de_res = read.csv(p)
# b = agg_rctd_res@de_results$sig_gene_list$B.cell
# t = agg_rctd_res@de_results$sig_gene_list$T.cell
# fib = agg_rctd_res@de_results$sig_gene_list$Fibroblast
# tumor = agg_rctd_res@de_results$sig_gene_list$Ovarian.cancer.cell
# b['name'] = rownames(b)
# t['name'] = rownames(t)
# tumor['name'] = rownames(tumor)
# fib['name'] = rownames(fib)
# 
# #Save overlap for each cell type WITH stats from cside (DE stats not as important since its more general analysis anyway) in a df per cell type -> rows = genes, columns is everything from DE and Cside
# de_names = unlist(de_res['X'])
# b_intersect = intersect(unname(de_names), rownames(b))
# t_intersect = intersect(unname(de_names), rownames(t))
# fib_intersect = intersect(unname(de_names), rownames(fib))
# tumor_intersect = intersect(unname(de_names), rownames(tumor))
# 
# b = b[b_intersect,]
# fib = fib[fib_intersect,]
# t = t[t_intersect, ]
# tumor = tumor[tumor_intersect,]
# 
# home = "/nfs/turbo/umms-ukarvind/kulkarnr/slideflow_test/"
# write.csv(b, glue("{home}slideflow_sammy/Clustering_res/Combined/B_intersect_DE_cside.csv"))
# write.csv(t, glue("{home}slideflow_sammy/Clustering_res/Combined/T_intersect_DE_cside.csv"))
# write.csv(tumor, glue("{home}slideflow_sammy/Clustering_res/Combined/Tumor_intersect_DE_cside.csv"))
# write.csv(fib, glue("{home}slideflow_sammy/Clustering_res/Combined/Fib_intersect_DE_cside.csv"))


#######################











