library(InstaPrism)
library(BayesPrism)
library(glue)
library(anndata)
library(reticulate)
library(utils)
library(Seurat) #For the whichcells function
#library(clusterProfiler)
#library(org.Hs.eg.db)
############################################
#Import single cell info first to create reference
#Total ~16000 genes, 160k cells in bhupinder et al
#Then for HER2 subset, we have 40k cells, 14k genes. Minimum to max cell counts:
#Endothelial: 902 cells, B cells: 2130, Stromal: 2740, plasmablasts: 2944, Myeloid: 4258, Malignant: 7004, T cells: 11520, Epithelial: 11889
#This is better than the broad institute dataset that only has <2000 cells of each type (mostly ~1000)
#..,only 500 genes after intersecting w ST, and has similar level of cell type annotations
#Broad dataset with only 2 her2+ samples (from Wu et al processed): Stromal: 221, Endo: 227, B cells:384, Myeloid:559, malig:1254, T cells:2825


home = "/nfs/turbo/umms-ukarvind/"
#p = glue("{home}shared_data/bulk_to_spatial_ai/data/spatial/sc_references/Bhupinder_2021.processed.seurat.RData")
#p = glue("{home}shared_data/bulk_to_spatial_ai/data/spatial/sc_references/brca_atlas/her2+/HER2+_formatted_cts.h5ad") #OLD broad institute dataset
#p = "/nfs/turbo/umms-ukarvind/shared_data/bulk_to_spatial_ai/data/spatial/sc_references/Wu_2021.processed.seurat.RData"
p = glue("{home}shared_data/bulk_to_spatial_ai/data/spatial/sc_references/brca_atlas/her2+/HER2+_cts_full_pretreat.h5ad") #Full genes + posttreatment pat removed broad institute dataset


#LOAD bhupinder dataset and only subset HER2+ patients
# load(p)
# samps = c("HER20031", "HER20069", "HER20161", "HER20176", "HER20308", "HER20337")
# cells_to_keep = WhichCells(processed.seurat, expression = patient %in% samps)
# new_subset <- processed.seurat[,cells_to_keep]
#
#OR load broad
sc = read_h5ad(p) #from broad 
#
#OR load Wu et al: CID4066(removed), CID45171, CID3921, CID3838, CID3586
#Looks like they removed most except 2 samples -> 45171 and 3921
# load(p)
# samps = c('CID45171', 'CID3921', 'CID3838','CID3586', 'CID4066')
# subset = WhichCells(processed.seurat, expression = patient %in% samps)
# new_subset <- processed.seurat[,subset]
# rm_epi = WhichCells(new_subset, expression = celltype != 'Epithelial cells') #SINCE there was only 1 in the 2 HER2+ samples here
# new_subset <- new_subset[,rm_epi]


#Get cell type labels
#cell.type.labels <- as.character(new_subset@meta.data$celltype) #bhupinder or wu
cell.type.labels <- as.character(sc$var$celltype) #Old broad

#Get counts
#sc_counts = t(as.matrix(new_subset@assays$RNA$counts)) #For bhupinder or wu et al; transpose so its cell x gene
sc_counts <- t(sc$X) #For broad, this alone is ~73 gb. Should be labeled; cell x gene. From the broad institute 

###
#Check erbb2 counts if we want (just tumor, or tumor and normal epi)
#If reference is seurat obj
# tumor = subset(x = new_subset, subset = celltype == "malignant")
# her2_tumor_counts = tumor@assays$RNA$counts['ERBB2',]
# hist(her2_epi_counts)

#If reference is h5ad (not from integrative paper)
normal = sc[,sc$var['celltype'] == 'Normal Epithelial']
tumor = sc[,sc$var['celltype'] == 'Cancer Epithelial']
norm_counts = normal$X
hist(norm_counts['ERBB2',], main = 'Normal Epithelial reference counts', xlab = 'Raw counts')
hist(tumor$X['ERBB2',], main = 'Cancer Epithelial reference counts', xlab = 'Raw counts')
##


#filter outlier genes
sc.dat.filtered <- BayesPrism::cleanup.genes(input=sc_counts,
                                             input.type="count.matrix",
                                             species="hs", 
                                             gene.group=c( "Rb","Mrp","other_Rb","chrM","MALAT1","chrX","chrY") ,
                                             exp.cells=20)
sc.dat.filtered <-  BayesPrism::select.gene.type(sc.dat.filtered,
                                                    gene.type = "protein_coding")

#refPhi_obj = refPrepare(sc_Expr = sc_counts, cell.type.labels = cell.type.labels, cell.state.labels = cell.type.labels)

###########################################
#Import aggregated spatial data (all spots over all samples, raw counts) and convert gene ensembl ids to symbols
#Mitochondrial genes already removed
p2 = glue("{home}shared_data/bulk_to_spatial_ai/data/spatial/HEST_HER2+/st/all_s.h5ad")
st = read_h5ad(p2)

# Convert Ensembl IDs to Gene Symbols IF needed
# ids <- st$var_names
# converted <- bitr(  #2.5% failed to map
#     ids,
#     fromType = "ENSEMBL",
#     toType = "SYMBOL",
#     OrgDb = org.Hs.eg.db
#   )

#IF symbol is within adata obj but not the var names
#st$var['enseml'] = st$var_names
#st$var_names = st$var$SYMBOL

st_counts = st$X #Sample (spot) x gene (or transpose if following their beginning tutorial and not ahmed's script)
intersect_genes = intersect(colnames(sc.dat.filtered), colnames(st_counts)) 
#10875 for bhupinder (1521 for my FFPE sample w/broad sc, only 518 if using the *entire HER2+ broad*, and 10727 if using..
#..the 2 her2+ from broad (wu et al) once processed

#NEED to remove rows with very low total transcript counts! Since within the prism obj creation func..
#..its running a filtered func that ends up dividing by total number of counts per row which leads to NAs bc of divide by 0
#Choose 500 as threshold regardless of the sc reference
st_counts = st_counts[rowSums(st_counts) > 500,] #Most of the spots are between 200-400 counts for HEST dataset

#This approach takes genes as columns
#Deconvolve
sc.dat.filtered = as.matrix(sc.dat.filtered)
st_counts = as.matrix(st_counts)
sc.dat.filtered = sc.dat.filtered[,intersect_genes]
st_counts = st_counts[,intersect_genes]
colnames(st_counts) <- as.character(colnames(st_counts))
colnames(sc.dat.filtered) <- as.character(colnames(sc.dat.filtered))
colnames(sc.dat.filtered) <- trimws(colnames(sc.dat.filtered))
colnames(st_counts) <- trimws(colnames(st_counts))

#Issue is in the mixture filtering 
myPrism <- new.prism(
  reference=sc.dat.filtered,
  mixture=st_counts,
  input.type="count.matrix", 
  cell.type.labels = cell.type.labels, 
  cell.state.labels = cell.type.labels,
  key=NULL,
  outlier.cut = 100,
  outlier.fraction = 100)

InstaPrism.res = InstaPrism::InstaPrism(input_type = 'prism', prismObj = myPrism,
                                        n.iter = 100, verbose = T, n.core = 36) 
ref = "broad_subref"
save.image(glue("{home}shared_data/bulk_to_spatial_ai/output/molecular_analysis/hest_fake_ffpe_res/{ref}/instaprism_result.RData"))

###################################################
###################################################
#Read in the result and save as adata obj with proportions and also cell type specific gene exp vec per spot..
#..so we will have cell type names as obs variables with spot x gene matrices

home = "/nfs/turbo/umms-ukarvind/"
ref = "broad_subref"
load(glue("{home}shared_data/bulk_to_spatial_ai/output/molecular_analysis/hest_fake_ffpe_res/{ref}/instaprism_result.RData"))
# The deconvolved cell type fraction is now accessible with
estimated_frac = t(InstaPrism.res@Post.ini.ct@theta)
head(estimated_frac)

#Create anndata obj to hold spot x gene with samples info and deconv info in obs
adata <- AnnData(X = st_counts)
adata$obs <- cbind(adata$obs, estimated_frac)

# InstaPrism also returns the deconvolved gene expression Z
###########
#SAVE cell type-specific gene expression in csv files
ref = "broad_subref"
Z = get_Z_array(InstaPrism.res) # a sample by gene by cell-type array. Will likely be sparse
cell_types = dimnames(Z)[[3]]
for(c in cell_types){
  print(c)
 # print(head(data.frame(Z[,,c])))
  df <- data.frame(Z[,,c])
  #adata$obsm[[c]] <- df #Instead of obsm, save as uns since obsm has size limits
  write.csv(df, glue("{home}shared_data/bulk_to_spatial_ai/output/molecular_analysis/hest_fake_ffpe_res/{ref}/iprism_{c}_exp.csv"))
}


#######
#Save final anndata object with deconvolved cell types
#Copy other obs from original st dataset to this adata obj
temp <- st[adata$obs_names]
adata$obs <- cbind(adata$obs, temp$obs)
#adata$obsm <- cbind(adata$obsm, temp$obsm) #This is same as pxl row and pxl col (y,x respectively)

start <- "/nfs/turbo/umms-ukarvind/"
adata$write_h5ad(glue("{start}shared_data/bulk_to_spatial_ai/output/molecular_analysis/hest_fake_ffpe_res/{ref}/instaprism_res.h5ad"))

###
#If giving reticulate error when saving, check size using object.size(adata$uns['Stromal'])
#IF nothing works, just save adata object without the cell type specific gene exp over spots..
#..and save the gene exp values as matrix

  


