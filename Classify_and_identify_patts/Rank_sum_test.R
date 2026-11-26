library(glue)
library(ggplot2)
library(dplyr)

#############################################
#Perform analysis on domain compositions from top attention regions 
#Load in the 2 group matrices first

#home = '/nfs/turbo/umms-ukarvind/kulkarnr/slideflow_test/slideflow_sammy'
start = "Z:" #"/nfs/turbo/umms-ukarvind"
home = glue('{start}/shared_data/bulk_to_spatial_ai/output/Yale_trastuzumab_response_cohort/')
other = "auc_weights_all_s/Rank_sum"

res = read.csv(glue('{home}Clustering_res/nonresp_nbs=1200_selfattn.csv'), header=FALSE)
colnames(res) <- res[1,]
rownames(res) <- res[,1]
res <- res[2:nrow(res),2:ncol(res)]

nonresi = read.csv(glue('{home}Clustering_res/resp_nbs=1200_selfattn.csv'), header=FALSE)
colnames(nonresi) <- nonresi[1,]
rownames(nonresi) <- nonresi[,1]
nonresi <- nonresi[2:nrow(nonresi),2:ncol(nonresi)]

#######
#RANK-SUM btwn each group combo

#NOTE: We have ties in our data. Ie, if we organize all sample values (for 1 cluster) from lowest to highest, and add up the ranks from one of the groups,..
#..we get our test statistic. Then the wilcox.test function subtracts a function of the size of the other group from the rank sum statistic to get the..
#..final statistic used to calculate p-value. We assume this final statistic has a discrete distribution and 2 ways to get it: 1) Permutations, so randomly..
#..pick 8 pats to be in chemo and 8 to be in ref (for ex), calculate W, and repeat, 2) Assume normal distribution 
#BUT if total number of samples >50 and/or there are ties in the ranks, we use method 2 and not the 'exact' method 

total_patts = ncol(res) - 2  #17
pvals = c()
for (i in 1:total_patts){
  #wilcox.test is R's default func without adjustment
  result <- wilcox.test(res[,i], nonresi[,i], exact=FALSE, conf.int=TRUE) #Conf.int=TRUE will print out the median of the diff btwn a sample from x and sample from y
  pvals <- c(pvals, result$p.value)
  #padjusted = p.adjust(result$p.value, "BH")
  #if(padjusted <= 0.05){
   # print(i)
    #print(padjusted)
    #print(result$estimate)
  #}
}

padj <- p.adjust(pvals, "BH")
data <- data.frame(Padjusted <- -log10(padj), High_attention_patterns <- as.factor(c(1:17)))

#Plot pattern vs pvalue bar plot
#high_attention_patts = c(1:17)
#barplot(-log(padj), names.arg = high_attention_patts, xlab = 'High Attention Patterns', ylabel = '-log10(pval_adj)', title = "")
# Barplot
ggplot(data, aes(x=High_attention_patterns, y=Padjusted)) + 
  geom_bar(stat = "identity", fill = 'darkred') + 
  labs(x = "High Attention Patterns", y = '-log10(Pval_adj)', title = 'Rank-sum test between patient group high attention pattern compositions') +
  theme(plot.title = element_text(hjust = 0.5))
  


#ttest for 1 group combo
# for (i in 1:total_patts){
#   result <- t.test(res[,i], nonresi[,i], var.equal=FALSE) #R's default func without adjustment
#   #pvalue = result$p.value
#   padjusted = p.adjust(result$p.value, 'BH')
#   #print(padjusted)
#   if(padjusted <= 0.055){
#     print(i)
#     print(padjusted)
#     print(result)
#   }
# }

########
#BOX-PLOT
#First, create dataframe representing every possible value of (cluster/pattern, group, sample value)
clusters = rep(c(1:total_patts), each = nrow(res) + nrow(nonresi))
groupres = rep(c('Nonresponders/Resistant'), each = nrow(res))
groupnonresi = rep(c('Responders'), each = nrow(nonresi))
groups = c(groupres, groupnonresi)
values = c()
for (i in 1:total_patts){
  values = c(values, res[,i], nonresi[,i])
}
comps = data.frame(clusters, groups, values)
ggplot(comps, aes(x=as.factor(clusters), y=values, fill=groups)) + geom_boxplot() + 
  xlab('Patterns') + ylab('Compositions') + 
  ggtitle('Pattern compositions across patient groups') +
  theme(plot.title = element_text(hjust = 0.5))
  #expand_limits()
  




