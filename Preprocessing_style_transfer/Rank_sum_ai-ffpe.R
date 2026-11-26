library(glue)
library(ggplot2)
library(dplyr)

##################
#In this script, we identify which features are significantly different if any between real and pseudo FFPE features
#First load the 2 csv's
home = "/nfs/turbo/umms-ukarvind/"
p = glue("{home}shared_data/bulk_to_spatial_ai/output/AI-FFPE/training_ffpe_B.csv")
p2 = glue("{home}shared_data/bulk_to_spatial_ai/output/AI-FFPE/psuedo_ffpe_A.csv")
training = read.csv(p)
spatial = read.csv(p2)

##########
#Run test for all features
pvals <- list()
for (i in 2:length(colnames(training))){
  print(i)
  train_var = var(training[,i], na.rm=TRUE)
  spatial_var = var(spatial[,i], na.rm=TRUE)
  if (train_var == 0 | spatial_var == 0){
    print(glue("Feature {i} has training variance {train_var} and spatial variance {spatial_var}"))
    next
  }
  result <- wilcox.test(training[,i], spatial[,i], exact=FALSE, conf.int=TRUE) #Conf.int=TRUE will print out the median of the diff btwn a sample from x and sample from y
  pvals[[as.character(i)]] <- result$p.value
}

padj <- p.adjust(pvals, method='BH')

save.image(glue("{home}shared_data/bulk_to_spatial_ai/output/AI-FFPE/rank-sum_features.RData"))

########
#BOX-PLOT
#First, create dataframe representing every possible value of (cluster/pattern, group, sample value)
# clusters = rep(c(1:length(colnames(training))), each = nrow(training) + nrow(spatial))
# group_real = rep(c('Real_FFPE'), each = nrow(training))
# group_pseudo= rep(c('Pseudo_FFPE(test)'), each = nrow(spatial))
# groups = c(group_real, group_pseudo)
# values = c()
# for (i in 2:length(colnames(training))){
#   values = c(values, res[,i], nonresi[,i])
# }
# comps = data.frame(clusters, groups, values)
# ggplot(comps, aes(x=as.factor(clusters), y=values, fill=groups)) + geom_boxplot() + 
#   xlab('RetCCL features') + ylab('Feature value') + 
#   ggtitle('RetCCL features across real and pseudo FFPE') +
#   theme(plot.title = element_text(hjust = 0.5)) + 
#   expand_limits()


##########
#Plot histograms (supp figures)