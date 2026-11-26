library(data.table)
library(Seurat)
#devtools::install_github('satijalab/seurat-data')
#library(SeuratData)
library(patchwork)
library(dplyr)
library(ggplot2)
library(glue)
library(anndata)
library(grid)
library(reticulate)
library(scater)
library(lme4)
library(lmerTest)

################################
#Import anndata object
home = "/nfs/turbo/umms-ukarvind/"
res = "hest_fake_ffpe_res"
all_spots = read_h5ad(glue('{home}shared_data/bulk_to_spatial_ai/output/molecular_analysis/{res}/all_spot_patts_deconv.h5ad')) #This also has pattern info in a col

counts = as.matrix(t(all_spots$X)) #Should be gene x cell
#Then do log transform
library.size <- Matrix::colSums(counts)
data.input <- as(log1p(Matrix::t(Matrix::t(counts)/library.size) * 10000), "dgCMatrix") #Transform
data.input <- as.matrix(data.input)

#Get metadata with fixed and random effects - in this case, fixed effect is patt13 presence and random effect is sample
meta = data.frame(all_spots$obs['sample'])
interest = '13'
bool_list = all_spots$obs['patt'] == interest
meta[,'patt13'] = bool_list[rownames(meta),]

#Then DE
#First reshape into long format for mixed effect model
gene_exp_long = reshape2::melt(data.input)
colnames(gene_exp_long) = c('Gene','Sample','Expression')
gene_exp_long$patt = meta[,'patt13']
gene_exp_long$subject = meta[,'sample']
head(gene_exp_long)

results <- list()

#ONLY check which genes from the 11 spatially co-exp LR pairs are DE
pat = glue("{home}shared_data/bulk_to_spatial_ai/output/molecular_analysis/{res}/spatialdm_res/{interest}/") #IF needed again after rerunning the above section
spatial = np$load(pat + glue("patt-{interest}_union.npy")) #Pairs in at least 1 samples' pattern region
genes <- lapply(spatial, function(x) strsplit(x, "_"))
genes <- unique(unlist(genes))

for (gene in genes){ #Instead of unique(gene_exp_long$Gene)
  gene_data <- subset(gene_exp_long, Gene == gene)
  model <- lmer(Expression ~ patt + (1|subject), data = gene_data)
  results[[gene]] <- summary(model)$coefficients
}

pvals <- sapply(results, function(x) x['pattTRUE', 'Pr(>|t|)'])
pvals_adj <- p.adjust(pvals, method = 'BH')
sig_genes <- names(pvals_adj)[pvals_adj < 0.05]

#NONE of the genes from our 11 significantly spatially co-exp pairs are sig upregulated in pattern
#BUT its possible that an LR pair interacts across entire tissue but downstream pathways activated are more pronounced in..
#..certain regions because of crosstalk w/other pathways, which cell types are interacting, etc.
#SO I think most important is to show: (1) Neighborhood and cell type comp enrichment, (2) Cell type specific DE,...
#..(3) Pathways activated + upstream regulators, (4) Spatially sig co-exp and found from sc reference to be likely btwn..
#..cell types abundant in region of interest
  

#NOTE: we were using sctransform, would create seurat object per sample first. Then run prepSCTmarkers to normalize...
#..total library depth over all samples. Then Addmetadata and run findmarkers to get general DE genes btwn regions





