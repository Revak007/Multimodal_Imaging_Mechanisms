library(glue)
library(anndata)
library(stats)
library(lmerTest)
library(clusterProfiler)
library(org.Hs.eg.db)
###########################

#Load the full csv file of spots x (lr_pair_scores, 'ivy_region', 'sample') saved from liana_indiv.py
home = "/nfs/turbo/umms-ukarvind/"
home = "Z:/"
res = 'hest_fake_ffpe_res'
p = glue("{home}shared_data/bulk_to_spatial_ai/output/molecular_analysis/{res}/broad_subref/all_samps_liana_inters.csv") #The csv labeled 'final' doesn't have ivy scores 
data = read.csv(p)
#For some reason if we have spot names saved in 2 cols, remove one and rename other as X
#data = data[,-2]
#colnames(data)[1] = 'X' 

#Optional to reduce skewness: Only keep the 5 samples that have >10 patt13 spots
temp = data[data$patt_13 == 1,]
to_keep = unlist(lapply(unique(temp[['sample']]), function(x){ if(sum(temp[temp[['sample']] == x, 'patt_13']) > 10){ x }}))
data = data[data$sample %in% to_keep,]


#Now for each LR pair, model as a function of region with sample as random effect
pairs = setdiff(colnames(data), c('X','pattern','patt_13', 'sample'))
#Convert both independent fixed effect & random effect to factors so the model can recognize (if we're using labels)
data[['patt_13']] = as.factor(data[['patt_13']])
data[['sample']] = as.factor(data[['sample']])


patt13_coeffs <- list()
patt13_pvals <- list()
random_vars <- list() #Track variance of random effects per lr pair

for (p in 1:length(pairs)){
  pair = pairs[[p]]
  print(pair)
  print(p)
  #First subset spots without NA for LR pair of interest
  subset = data[!is.na(data[[pair]]),]
  
  #**IF our pair has very little variance across spots (basically constant so same val for all quartiles and mean), move on since model will not fit this correctly
  if(var(subset[[pair]], na.rm = TRUE) == 0){ 
    next
  }
  
  #**At least 40% of samples should have this lr pair present/co-expressed in any of the tissue regions
  if (length(unique(subset[['sample']])) < (0.50 * length(unique(data[['sample']])))){
    next
  }
  
  #Now define formula
  outcome_var = glue("{pair}")
  
  #formula <- as.formula(paste(outcome_var, "~ ivy_region + (1 | sample)"))
  formula <- as.formula(paste(outcome_var, "~ patt_13 + (1 | sample)"))
  model <- lmer(formula, data = subset) 
  
  # Store the coefficients and their p-values for the fixed effect 
  patt13_coeffs[[pair]] <- summary(model)$coefficients[2,1]
  patt13_pvals[[pair]] <- summary(model)$coefficients[2,5] 
  
  #Save random effect variance over samples for each pair
  random_vars[[pair]] <- VarCorr(model)$sample[1,1] 
  
}

#Pval correction
patt13_padj <- p.adjust(unlist(patt13_pvals), method = 'BH')
pairs_interest = names(patt13_padj[patt13_padj < 0.1]) #These are pairs of interest


###################################
#IF our covariate is ivy label (categorical)
#Now get pairs *uniquely* interacting in each region across samples
# thresh = 0.05
# ctmvp_info <- list() #Track the pair, ctmvp_pval, le_pval, pan_pval, ctmvp_coeff, le_coeff, pan_coeff for each pair..
# #..unique to ctmvp and convert to matrix to then save as csv
# le_info <- list()
# pan_info <- list()
# 
# for (pair in names(ctmvp_padj)){
#   print(pair)
#   
#   #For CT_MVP, want all 3 significant with intercept coeff >0, and other 2 <0
#   if (ctmvp_padj[[pair]] < thresh && le_padj[[pair]] < thresh && pan_padj[[pair]] < thresh
#       && ctmvp_coeffs[[pair]] > 0 && le_coeffs[[pair]] < 0 && pan_coeffs[[pair]] < 0){
#     
#     tosave <- list('ctmvp_padj' = ctmvp_padj[[pair]], 
#          'le_padj' = le_padj[[pair]],
#          'pan_padj'= pan_padj[[pair]], 
#          'ctmvp_coeffs'= ctmvp_coeffs[[pair]], 
#          'le_coeffs'= le_coeffs[[pair]], 
#          'pan_coeffs'= pan_coeffs[[pair]],
#          'random_effect_var' = random_vars[[pair]])
#     
#     #tosave <- list(ctmvp_padj[[pair]], le_padj[[pair]], pan_padj[[pair]], ctmvp_coeffs[[pair]], le_coeffs[[pair]], pan_coeffs[[pair]])
#     ctmvp_info[[pair]] <- tosave
#   }
#   
#   #For LE, want LE coeff to be significant and positive, and other 2 to be not significant/close to 0
#   if (ctmvp_padj[[pair]] > thresh && le_padj[[pair]] < thresh && pan_padj[[pair]] > thresh 
#       && le_coeffs[[pair]] > 0){
#     tosave <- list('ctmvp_padj' = ctmvp_padj[[pair]], 
#                    'le_padj' = le_padj[[pair]],
#                    'pan_padj'= pan_padj[[pair]], 
#                    'ctmvp_coeffs'= ctmvp_coeffs[[pair]], 
#                    'le_coeffs'= le_coeffs[[pair]], 
#                    'pan_coeffs'= pan_coeffs[[pair]],
#                    'random_effect_var' = random_vars[[pair]])
#     le_info[[pair]] <- tosave
#   }
#   
#   #For PAN, want PAN coeff to be significant and positive, and other 2 to be not significant/close to 0
#   if(ctmvp_padj[[pair]] > thresh && le_padj[[pair]] > thresh && pan_padj[[pair]] < thresh
#      && pan_coeffs[[pair]] > 0){
#     tosave <- list('ctmvp_padj' = ctmvp_padj[[pair]], 
#                    'le_padj' = le_padj[[pair]],
#                    'pan_padj'= pan_padj[[pair]], 
#                    'ctmvp_coeffs'= ctmvp_coeffs[[pair]], 
#                    'le_coeffs'= le_coeffs[[pair]], 
#                    'pan_coeffs'= pan_coeffs[[pair]],
#                    'random_effect_var' = random_vars[[pair]])
#     pan_info[[pair]] <- tosave
#   }
# }
# 
# #Convert pairs uniquely enriched in each region to matrix & save as dataframe
# final_ctmvp <- do.call(rbind, ctmvp_info)
# final_le <- do.call(rbind, le_info)
# final_pan <- do.call(rbind, pan_info)
# 
# write.csv(final_ctmvp, glue("{home}kulkarnr/Wajd-GBM/CellChat/multi_dataset/spatial_coexp_ctmvp.csv"))
# write.csv(final_le, glue("{home}kulkarnr/Wajd-GBM/CellChat/multi_dataset/spatial_coexp_le.csv"))
# write.csv(final_pan, glue("{home}kulkarnr/Wajd-GBM/CellChat/multi_dataset/spatial_coexp_pan.csv"))
# 



