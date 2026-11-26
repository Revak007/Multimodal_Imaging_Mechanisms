library(glue)
library(anndata)
library(stats)
library(lmerTest)
library(clusterProfiler)
library(org.Hs.eg.db)
library(msigdbr)
library(glmnet)
###########################

#Load the full csv file of spots x (lr_pair_scores, 'ivy_region', 'sample') saved from liana_indiv.py
home = "/nfs/turbo/umms-ukarvind/"
#home = "Z:/"
res = 'hest_fake_ffpe_res'
#p = glue("{home}shared_data/bulk_to_spatial_ai/output/molecular_analysis/{res}/broad_subref/all_samps_liana_inters.csv") #The csv labeled 'final' doesn't have ivy scores 
p = glue("{home}shared_data/bulk_to_spatial_ai/output/molecular_analysis/{res}/broad_subref/select_pairs_liana.csv")
data = read.csv(p)
#For some reason if we have spot names saved in 2 cols, remove one and rename other as X
#data = data[,-2]
#colnames(data)[1] = 'X' 

#Optional to reduce skewness: Only keep the 5 samples that have >10 patt13 spots
temp = data[data$patt_13 == 1,]
to_keep = unlist(lapply(unique(temp[['sample']]), function(x){ if(sum(temp[temp[['sample']] == x, 'patt_13']) > 10){ x }}))
data = data[data$sample %in% to_keep,]

#Get spot x gene covariate matrix for just these 5 samples
path = glue("{home}shared_data/bulk_to_spatial_ai/output/molecular_analysis/{res}/broad_subref/all_spot_patts_deconv.h5ad")
all_s = read_h5ad(path)

create_covs <- function(samples, subset=FALSE, subset_spots = NA){
  print(samples)
  #First get spot x gene (and batch) matrix for all genes and spots over all samples 
  #Create empty lists for covariates to fill in later
  covariates = list()
  #subset_spots <- c() #Track which spots I would subset for this region if we want
  gene_universe <- c() #Track which genes are present across all samples for our own filtering
  
  for(i in 1:length(samples)){
    print(i)
    s = samples[i]
    adata = all_s[all_s$obs['sample'] == s]
    
    #Get matrix of spot x gene (and batch)
    #Some samples are log transformed and some are not (X matrix) SO we should aggregate all raw counts and log normalize over all samples to ensure the same scale
    
    X = as.matrix(adata$X)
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
  
  covariates = lapply(covariates, function(x){ x[,c(gene_universe, 'sample')]}) #Only keep genes present across all samples (remove the ones that are counted in some/not others
  final_covs  <- do.call(rbind, covariates) #Shd be spots x genes (and one col for batch)
  
  #Log normalize across all spots
  total_counts_per_spot <- rowSums(final_covs[,1:(ncol(final_covs)-1)])# Sum counts per row (spot)
  normalized_counts_matrix <- sweep(final_covs[,1:(ncol(final_covs)-1)], 1, total_counts_per_spot, "/") * 10000  # Normalize to 10,000 (same as commot calcs later, etc)
  logn_final_covs <- log1p(normalized_counts_matrix)
  
  
  #Below, 'both' is DE genes that we actually test/have chance to be significant in the model -> for pathway enrichment later!
  #both = intersect(gene_list, colnames(logn_final_covs)) 
  #logn_final_covs = logn_final_covs[,both]
  logn_final_covs <- cbind(logn_final_covs, final_covs[,"sample"]) #Add the sample variable back
  colnames(logn_final_covs) <- c(colnames(logn_final_covs)[1:ncol(logn_final_covs)-1], "sample")
  #print(any(is.na(logn_final_covs)))
  
  #Subset regional spots if we want
  if (subset){
    logn_final_covs = logn_final_covs[subset_spots,]
  }
  
  return(logn_final_covs)
}

#SPECIFY here whether we want to run for only pattern 13 spots, rest of tissue, or all spots
subset_spots = data[data[['patt_13']] == 1, 'X']
all_covs = create_covs(to_keep, subset = TRUE, subset_spots = subset_spots) #Should be spot x gene
all_covs = as.matrix(all_covs)

#Filter genes with small counts after transforming
gene_variances <- apply(all_covs, 2, var)
# Set a variance threshold (e.g., keep genes with variance > 0.5)
threshold <- 0.75 #The 75% quantile is 0.33 so most genes have small variance
gene_variances['sample'] = 50 #Make it a large number so we are keeping it and it doesn't throw an error since non-numerical
filtered_data <- all_covs[, gene_variances > threshold]


#Now for each LR pair, model as a function of region with sample as random effect
#pairs = setdiff(colnames(data), c('X','pattern','patt_13', 'sample'))
pairs = c('FN1.SDC4','CDH1.CDH1','PECAM1.PECAM1','MIF.ACKR3')
#Convert both independent fixed effect & random effect to factors so the model can recognize (if we're using labels)
data[['patt_13']] = as.factor(data[['patt_13']])
data[['sample']] = as.factor(data[['sample']])


#coefficients <- list()
#pvals <- list()
pair_genes <- list() #Track genes with >0 coefficient per pair

for (p in 1:length(pairs)){
  pair = pairs[[p]]
  print(pair)
  print(p)
  #First subset spots without NA for LR pair of interest
  subset = data[!is.na(data[[pair]]), c(glue('{pair}'), 'sample')]
  rownames(subset) <- data$X #Name by spot barcodes
  
  #**IF our pair has very little variance across spots (basically constant so same val for all quartiles and mean), move on since model will not fit this correctly
  if(var(subset[[pair]], na.rm = TRUE) == 0){ 
    next
  }
  
  #**At least 40% of samples should have this lr pair present/co-expressed in any of the tissue regions
  if (length(unique(subset[['sample']])) < (0.50 * length(unique(data[['sample']])))){
    next
  }
  
  #Combine covariate matrix with pair/outcome variable
  #First subset the lr coexp matrix to get only subset spots (used in covariate matrix). Then combine
  subset = subset[rownames(subset) %in% subset_spots,]
  full_data = cbind(filtered_data, subset[[pair]])
  colnames(full_data) <- c(colnames(full_data)[1:ncol(full_data)-1], glue("{pair}_scores"))
  full_data = data.frame(full_data)

  #Now define formula
  outcome_var = glue("{pair}_scores")
  predictors <- setdiff(colnames(full_data), c(outcome_var, 'sample'))
  full_data[, predictors] <- lapply(full_data[, predictors], function(x) as.numeric(as.character(x))) #FORCE NUMERIC!! Otherwise character type for some reason
  full_data[,outcome_var] <- as.numeric(full_data[,outcome_var])
  
  #We have more genes than samples. We could select the top ~20 since we're going by rule of thumb - 10 samples per predictor..
  #..by ranking genes by correlation with outcome, BUT this gives collinear genes which mixed effect glm can't handle well. 
  #cors <- sapply(full_data[, predictors], function(gene) cor(gene, full_data[[outcome_var]], use = "complete.obs"))
  #top_genes <- names(sort(abs(cors), decreasing = TRUE))[1:30]  # pick top 40
  
  #formula_str <- as.formula(paste(outcome_var, "~", paste(predictors[1:30], collapse = " + "), "+ (1 | sample)")) #This works
  #model <- lmer(formula_str, data = full_data)
  
  #ALTERNATIVELY, do lasso regression - we only have 5 samples, so assuming there isn't a big sample-specific difference this would account for collinearity
  model <- cv.glmnet(as.matrix(full_data[,predictors]), full_data[,outcome_var], alpha=1) #THIS does CV across diff lambda values to get ideal
  ideal_lambda = model$lambda.min
  coeffs = as.matrix(coef(model, s = "lambda.min")) #Sparse matrix
  genes = rownames(coeffs)[coeffs>0] #There's only 8 genes!!
  genes = setdiff(genes, c('(Intercept)'))
  
  pair_genes[[pair]] <- genes
  
}

#save.image(glue("{home}shared_data/bulk_to_spatial_ai/output/molecular_analysis/hest_fake_ffpe_res/broad_subref/model_LR_genes_res.RData"))

#######################
#Check PTK6 signaling
msig_human <- msigdbr(species = "Homo sapiens", category = 'C2')
ptk6 <- msig_human[msig_human$gs_name == 'REACTOME_SIGNALING_BY_PTK6',]
ptk6_genes = unique(ptk6$gene_symbol)

#PER LR pair
pair = 'FN1.SDC4'
gene_set = pair_genes[[pair]]
all_genes = setdiff(colnames(filtered_data), c("sample"))

if (length(gene_set) > 4) {
  contingency = matrix(nrow = 2, ncol = 2) #Sig genes as rows, PTK6 gene set as columns
  contingency[1,1] = length(intersect(gene_set, ptk6_genes))
  contingency[1,2] = length(setdiff(gene_set, ptk6_genes))
  contingency[2,1] = length(setdiff(ptk6_genes, gene_set))
  contingency[2,2] = length(setdiff(setdiff(all_genes, ptk6_genes), gene_set))
}
t_res <- fisher.test(x = contingency, alternative = 'greater') #Alternative greater -> odds of column 1 value (pt6 gene set) being higher in row 1 vs row 2...
pvals <- c(pvals, t_res$p.value)

