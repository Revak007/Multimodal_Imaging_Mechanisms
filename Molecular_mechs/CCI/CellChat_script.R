library(CellChat)
library(patchwork)
options(stringsAsFactors = FALSE)
library(anndata)
library(glue)
library(reticulate)
library(org.Hs.eg.db)
library(clusterProfiler)#Has the 'bitr' function to convert btwn entrez id and gene name
library(ReactomePA)
library(Seurat)
library(ggplot2)
# reticulate::use_python("/Users/suoqinjin/anaconda3/bin/python", required=T) 

###############################################
## Data input and processing
#Load all single cell data (same as what we used for deconvolution and process it to create cellchat object)

home = "/nfs/turbo/umms-ukarvind/"
#p = glue("{home}shared_data/bulk_to_spatial_ai/data/spatial/sc_references/Bhupinder_2021.processed.seurat.RData")
p = glue("{home}shared_data/bulk_to_spatial_ai/data/spatial/sc_references/brca_atlas/her2+/HER2+_cts_full_pretreat.h5ad") #broad institute dataset


#LOAD dataset and only subset HER2+ patients if procssed seurat obj
#load(p)
#samps = c("HER20031", "HER20069", "HER20161", "HER20176", "HER20308", "HER20337")
#cells_to_keep = WhichCells(processed.seurat, expression = patient %in% samps)
#new_subset <- processed.seurat[,cells_to_keep]
sc = read_h5ad(p) #If saved h5ad from broad

#Get counts and cell types
#counts <- as.matrix(new_subset@assays$RNA$counts) #If procssed seurat obj; should be gene x cell matrix as we want for cellchat
#cell_types <- as.character(new_subset@meta.data$celltype)
counts <- sc$X
cell_types <- as.character(sc$var$celltype) 

#ONLY convert the caps formatting once I've change all_spots_deconv...
#cell_types <- replace(cell_types, cell_types == 'malignant', 'Malignant')
#cell_types <- replace(cell_types, cell_types == 'plasmablasts', 'Plasmablasts')

#Log transform counts matrix
library.size <- Matrix::colSums(counts)
data.input <- as(log1p(Matrix::t(Matrix::t(counts)/library.size) * 10000), "dgCMatrix") #Transform
#meta <- data.frame(labels = cell_types, row.names = colnames(counts), samples = new_subset@meta.data$patient) #Old labels were celltype and Sample
meta <- data.frame(labels = cell_types, row.names = colnames(counts)) #Sample info for broad sc ref is in a csv, but don't really need it..
#..if we are looking across entire sc ref

#IF the rownames of data.input are ensembl ids, convert to symbols
#annots <- AnnotationDbi::select(org.Hs.eg.db, keys=rownames(data.input), columns=c("SYMBOL", "ENSEMBL"), keytype="ENSEMBL")
#new = annots[rowSums(is.na(annots)) == 0,] #ONLY pick genes with corresponding symbols -> goes from 28447 to 22522 genes
#Index only rownames with symbols. First remove rows without symbols from input matrix though
#data.input = data.input[new$ENSEMBL,]
#rownames(data.input) = new$SYMBOL
#
cellchat <- createCellChat(object = data.input, meta = meta) #This gives a warning saying barcodes in meta are different than those in data matrix, but if we run "length(intersect(colnames(data.input), rownames(meta)))", its the same 

############################
## Get lr database and process our data to get overexpressed ligands or receptors + which pairs to evaluate + their smoothed expression values via projecting onto network

CellChatDB <- CellChatDB.human # use CellChatDB.mouse if running on mouse data
#showDatabaseCategory(CellChatDB)
# Show the structure of the database
#dplyr::glimpse(CellChatDB$interaction)
# use all CellChatDB except for "Non-protein Signaling" for cell-cell communication analysis
CellChatDB.use <- subsetDB(CellChatDB)
# set the used database in the object
cellchat@DB <- CellChatDB.use


#Process our data
future::plan("multisession", workers = 1) # do parallel
cellchat <- subsetData(cellchat) # This step is necessary even if using the whole database
cellchat <- identifyOverExpressedGenes(cellchat) #do.fast =FALSE will not use approximate to ranksum test and use exact
cellchat <- identifyOverExpressedInteractions(cellchat)
cellchat <- smoothData(cellchat, adj = PPI.human) #Project data onto PPI (optional, specify raw.use=FALSE in the compute comm probs function later)
#*projectData function is outdated: https://github.com/jinworks/CellChat/issues/185

#######################################
## Compute communication probability. Loop through each list of abundant cell types in ivy region, and for each list of cell types get top LR pairs for each possible combo
# Can create interaction network fig for these specific lr pairs to show the cell type combos rly are correct. Also can make network per cell type showing strength of sending...
cellchat <- computeCommunProb(cellchat, type = "triMean", raw.use=FALSE) #By default, normalized counts are used (not projected)
res = 'hest_fake_ffpe_res'
reference = 'broad_subref'
#save.image(glue("/nfs/turbo/umms-ukarvind/shared_data/bulk_to_spatial_ai/output/molecular_analysis/{res}/{reference}_llm/cellchat_preres_broad.RData"))

#######################################
#Filter by major cell types in each region
#To-do: Rename cell types so they're all caps in the deconv results adata obj (all_spot_patts_deconv.h5ad)
#Do we need the rest of this extensive script if we only have 11 spatially co-exp pairs in pattern 13 across 5 samples? I think still run it -> to see which of these show up in sc..
#.., btwn what cell types, and if in cell type specific DE 

#patt_types = c('B cells', 'Endothelial cells', 'Epithelial cells', 'malignant', 'Myeloid', 'plasmablasts', 'Stromal','T cells')
patt_types = c("T-cells", "Myeloid", "Normal Epithelial", "B-cells", "Plasmablasts", "Endothelial",    
               "PVL", "Cancer Epithelial", "CAFs")
df.netl <- subsetCommunication(cellchat, sources.use = patt_types, targets.use = patt_types) #Give list of source and target cell types for which we want lr pair probabilities/scores
ordered1 <- df.netl[order(df.netl$prob, decreasing=TRUE),] 

####################################
#Filtering cellchat results with (1) spatial co-exp, (2) Cell type specific DE
#LOAD in the cellchat results if needed
home = "/nfs/turbo/umms-ukarvind/"
ref = 'broad_subref'
pat = glue("{home}shared_data/bulk_to_spatial_ai/output/molecular_analysis/hest_fake_ffpe_res/{ref}/cellchat_preres_broad.RData")
np <- import("numpy")
load(pat)

#Filter by spatial coexp first
interest = '13' #WHICH pattern are we focusing on
res = "hest_fake_ffpe_res"
pat = glue("{home}shared_data/bulk_to_spatial_ai/output/molecular_analysis/{res}/spatialdm_res_fixed/{interest}/") #IF needed again after rerunning the above section. *Change path as needed
spatial = np$load(pat + glue("patt-{interest}_union_fixed.npy")) #Pairs in at least 1 samples' pattern region
df = ordered1[ordered1$interaction_name %in% spatial,]

# 
# #Now load DE genes. For cell type combos in each region, pick LR pairs with both L and R in the DE list or just one
# # de_genes = read.csv(glue("{home}shared_data/bulk_to_spatial_ai/output/molecular_analysis/{res}/differential_genes_{interest}.csv"))
# # reg_genes = de_genes[grepl(reg, de_genes[['cluster']]),] #THIS WORKS for every region except CT! Since the mvp and pan are labeled as CTpan
# # #reg_genes = de_genes[de_genes[['cluster']] == 'CT',] #Specifically for CT
# # reg_genes = reg_genes[reg_genes[['avg_log2FC']]>1,'gene']
# # names = top_pan$interaction_name #These come as "ligand_receptor"*
# # genes_lr = lapply(names, function(n) strsplit(n, "_")[[1]]) #This will be list of lists where each value in list is "L", "R"
# # both = lapply(genes_lr, function(g) intersect(g, reg_genes)) #This will be list of lists where each val in list is which genes (L, R1, R2)..
# # #..are DE in reg
# # both = genes_lr[lengths(both)>0]
# # #both = both[lengths(both)>1] #Filter all the pairs with <=1 DE gene -> so only include a pair if BOTH genes are DE!
# # both = unlist(lapply(both, function(b) if(length(b) == 2){return(paste(b[[1]],b[[2]],sep="_"))} else if(length(b) == 3) {return(paste(b[[1]],b[[2]],b[[3]],sep="_"))}))
# # 
# # #SAVE the new list of pairs
# # write.csv(df, glue("{home}/bulk_to_spatial_ai/output/molecular_analysis/{interest}_de_spatial_pairs.csv"))
# 
#To plot, get the top pairs from every cell type combo
tumor_states = c('Cancer Epithelial')
get_combos <- function(types){
  combos <- list() #This will be list of combos
  k = 1
  for (i in types){
    temp= types
    for(j in temp){
      combos[[k]] <- c(i,j)
      k = k+1
      if(i %in% tumor_states | j %in% tumor_states){
        combos[[k]] <- c(i,j)
        k = k+1
      }
      else{
        next
      }
    }
  }
  return(combos)
}

combos <- get_combos(patt_types) #Combos list*
ordered = ordered1 #Cellchat obj*
pairs = c()
for(c in combos){
  print(c)
  temp = df[df['source'] == c[[1]],]
  temp = temp[temp['target'] == c[[2]],]
  if(nrow(temp)>3){
    names = temp[order(temp$prob, decreasing=TRUE),'interaction_name']
    pairs = union(pairs, names) #names[1:5] if too many pairs
  }
  else{
    pairs = union(pairs, temp$interaction_name)
  }
}

# #ADD pairs if we want - specifically after ranking them based on num of samples' unique region from heatmap
# #pairs = c(pairs, "COL6A2_ITGAV_ITGB8")
# 
#PLOT these OR just all of them if there aren't too many to begin with
netVisual_bubble(cellchat, sources.use = unique(ordered$source),
                 targets.use = unique(ordered$target), remove.isolate = FALSE, pairLR.use = data.frame(interaction_name = pairs)) #data.frame(interaction_name = df$interaction_name)

ggsave(glue("patt_{interest}_bubble_plot.pdf"), plot = bubble_plot, width = 13, height = 8, units = "in", dpi = 300)



######################################
#Load in analysis to make additional plots
#load("/nfs/turbo/umms-ukarvind/kulkarnr/Wajd-GBM/CellChat/cellchat_res2.RData")

#Plot expression of ligands, receptors in macrophages, ac-like or opc-like respectively (abundant in CT)
#plotGeneExpression(cellchat, features = c("FN1","NAMPT",'PTN','APP'), enriched.only = TRUE, type = "violin") #ligands, should be high in macrophages
#plotGeneExpression(cellchat, features = c("ITGAV","ITGB8",'NCL','CD74'), enriched.only = TRUE, type = "violin") #receptors shd be high in ac-like and/or opc-like
#Note: could be high in our cell types of interest AND other cell types since LR score..
#..depends basically on product btwn avg gene exp btwn the two cell types of interest (mass action model)


#Getting top 3-4 pairs across (immune, mes-like) combos
#MIF_CD74_CD44 for (glial, mes-like) and (macrophage, mes-like). MIF_CD74_CXCR4 for (glial, mes-like). 
#*Focusing on immune cell sender and mes-like receptor bc this is what literature supports in PAN region; mesench transition..
#..induced by immune cells...
#LGALS9_CD45 for (macrophage, mes-like)
#plotGeneExpression(cellchat, features = c("MIF","LGALS9"), enriched.only = TRUE, type = "violin") #ligands, should be high in glial cells, macrophages
#plotGeneExpression(cellchat, features = c("CD74","CD44","CXCR4"), enriched.only = TRUE, type = "violin") #receptors shd be high in mes-like



