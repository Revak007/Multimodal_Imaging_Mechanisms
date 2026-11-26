Module 2

1) classify.py to train model to predict outcome from H&E train tiles
2) plot_rocs_from_preds.py to get ROC/AUC curves with weighted average AUC across folds
3) calculate_tile_attention.py to get weighted attention scores per tile from trained models across folds
3) identify_patterns.py -> run with arguments to either cluster top 20% attention tile features or bottom attention tile features..
..using leiden. Could do a sweep, but currently runs for k = 1200 when building KNN graph for both high and low attention regions
 -> Also within this script, save pattern compositions in high attention regions per patient, per outcome in csv files (matrix per outcome will be patient x pattern)
4) Rank_sum_test.R to see if a pattern is significantly higher in composition in one group's high attn region vs another
5) Fisher's script (to be pushed) to see if pattern is enriched in an outcome group