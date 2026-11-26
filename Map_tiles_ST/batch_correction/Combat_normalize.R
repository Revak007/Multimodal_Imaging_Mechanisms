library(glue)
library(anndata)
library(sva)
library(limma)

########################################
#Import the combined adata obj and create boxplot of distrib for a few features btwn training and test
start = "/nfs/turbo/umms-ukarvind/"
#p = glue("{start}shared_data/bulk_to_spatial_ai/output/molecular_analysis/both_datasets_tile_feats2.h5ad")
p = glue("{start}shared_data/bulk_to_spatial_ai/output/molecular_analysis/visium_results/both_train_spatial_feats.h5ad") #THIS also has cluster labels of training data

adata = read_h5ad(p)
#adata$obs_names <- unlist(adata$obs['patch_num'])
#feat = 1 #Just look at first feature (out of 2048)
#col1 <- adata$X[,1]
#col2 <- adata$obs['dataset'] #Get batch names
#col2 <- as.factor(col2)
#full_df <- data.frame(col1, col2)
#names(full_df) <- c('value','group')
#boxplot(value ~ group, data = full_df, main = "Boxplot of feature 1 from datasets", ylab = "Values", col = c("lightblue", "lightgreen"))

###
#Get just training dataset feature x sample matrix
train = adata[adata$obs['dataset'] == 'training']
tdata = train$X #Shd be dataframe already I think of sample x feature
zero_var_indices <- which(apply(tdata, 2, var) == 0) #Find which genes have 0 variance over all samples -> only way there are na's after scaling but not before
tdata <- tdata[, apply(tdata, 2, var) > 0] #Remove "genes" (features in image in my case!) with 0 variance
gene_names = train$var_names[-zero_var_indices]

#WAS originally standardizing per feature across samples, but actually we don't want to normalize or standardize..
#..since the difference in range btwn batches will be accounted for in modeling by ComBat
#In limma, it expects normal distrib but for RNA-seq that's typically inputted as log-expression so no need to standardize here either
#tdata = data.frame(scale(tdata)) 
names(tdata) = gene_names
rownames(tdata) = c(1:nrow(tdata)) #Just number it since the actual rownames are weirdly labeled
tdata = data.frame(tdata)
print('got training')

###
#Get just test dataset feature x sample matrix, standardize each row (across columns)
test = adata[adata$obs['dataset'] == 'spatial']
testdata = test$X
zero_var_indices2 <- which(apply(testdata,2,var) == 0)
testdata <- testdata[,apply(testdata,2,var)>0]
gene_names2 <- test$var_names[-zero_var_indices2] #Remove "genes" (features from img) w 0 variance across all sample

#modified_test = data.frame(scale(testdata)) #No standardizing since combat accts for it!
names(testdata) = gene_names2
rownames(testdata) = c((nrow(tdata)+1):(nrow(tdata)+nrow(testdata)))
testdata <- data.frame(testdata)
print('got test')

###
#Concat the two matrices above
both_feats <- intersect(names(tdata),names(testdata))
final_train <- tdata[both_feats]
final_test <- testdata[both_feats]
final_df = rbind(final_train, final_test) #Sample x feature; concatenating in same order as original adata.X
final_df = t(final_df) #Feature x sample

###
#Get batch class vector 
batch = unlist(adata$obs['dataset'])
levels(batch) <- c(2, 1) #spatial, training in that order

##########
#ONLY run this section if we want to add covariates to model

#Get model matrix so we can account for clusters (actually assigned in train set, set to unknown over all spatial set)
# Create a model matrix that includes cluster info for dataset 1, but not for dataset 2
# This will ensure that cluster information is used only for Dataset 1
metadata_1 <- data.frame(
  tiles = rownames(tdata),
  batch = rep(1, each = nrow(tdata)),  # 2 batches
  leiden = train$obs['leiden']  # To-do: How to make sure these are strings??
)
#metadata_1$leiden <- as.factor(metadata_1$leiden)

metadata_2 <- data.frame(
  tiles = rownames(testdata),
  batch = rep(2, each = nrow(testdata)), 
  leiden = test$obs['leiden']
)

combined_meta <- rbind(metadata_1, metadata_2)
# Convert the entire cluster column to factor (with levels from Dataset 1) -> so should have 41 levels (40 clusters from train set and 1 which is all spatial set)
combined_meta$leiden <- as.factor(combined_meta$leiden)

mod <- model.matrix(~ leiden, data = combined_meta) #Include both batch and leiden for limma 

###################################
rm(tdata) #Make space to run below fun
rm(testdata)
#Fit model and get corrected features
print('starting model fit')
#corrected_exprs_combat <- ComBat(dat = final_df, batch = batch, mod = mod) #Should return feature x sample corrected matrix
#IF I include mod in this way, it says a covariate confounds with batch?? Even clustering within spatial data...

corrected_combat <- ComBat(dat = final_df, batch = batch, ref.batch = 1)

#Try limma
#corrected_expres <- removeBatchEffect(final_df, batch = batch, covariates = mod)
#NA warning for coefficients leiden13-spatial and leiden23_low_attn when I don't include intercept in mod??
#1) None of the covariates shld be correlated. 2) No missing data. 3) Not insufficient samples per covariate
#4) Matrix is full rank (54 -> corresp to 54 covariates).


#Save to image 
print('done, saving')
#save.image(glue("{start}shared_data/bulk_to_spatial_ai/output/molecular_analysis/both_feats_batch_corr.RData"))

#######################################
#Save to new adata object. When I load it in python, I should be able to get latent space vecs for training data and map the test data onto it
#I think if both datasets are normalized/preprocessed the same way + batch corrected, it shouldn't matter whether we calculate umap on just training and map, or ..
#..on both together -> this is largely dependent on computational efficiency.
#If test data not preprocessed the same way for ex, mapping onto train data umap space would show the points further apart than mapping both datasets together..
#..but either way it would show the 2 datasets' points further apart. 

#start = "Z:/"
#p2 = glue("{start}shared_data/bulk_to_spatial_ai/output/molecular_analysis/both_feats_batch_corr.RData")
#load(p2)

#Create/save to new adata obj
new_obj <- AnnData(X = t(corrected_combat), obs = adata$obs) #Sample x feature. We removed 2 features -> 1049 and 1486 indices but not any samples so should be same order btwn this and original adata obj
new_obj$write_h5ad(glue("{start}shared_data/bulk_to_spatial_ai/output/molecular_analysis/visium_results/both_sets_batchnorm_ref.h5ad"))






