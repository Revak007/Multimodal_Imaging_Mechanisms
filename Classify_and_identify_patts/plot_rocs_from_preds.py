import numpy as np 
import matplotlib.pyplot as plt
from matplotlib.pyplot import cm
import json
import os
import pickle
import math
import sklearn as sk
import pandas as pd
from sklearn.metrics import roc_curve
from sklearn.metrics import roc_auc_score
import slideflow as sf


def plot_crossval_rocs(home, preds, mapping, num_classes):
    '''Given a home location and list of paths to prediction probabilities from each k-fold crossval model, create ROC plots.
    Num_folds subplots -> one for each fold -> where each subplot has ROC curves for each possible class
    *The colors of ROC curves have been specified here for 3 classes; change if needed'''

    #Take each class as 'positive', get a vector of true labels (1 for positive, 0 for others), and the column..
    #..corresponding to probability of that class

    fig, ax = plt.subplots(1,len(preds), figsize = (20,5))

    #FOR each fold...
    for j in range(len(preds)):
        print(j, flush=True)
        v1 = pd.read_parquet(home + preds[j])
        #fig, ax = plt.subplots(1,3, figsize = (20,5))
        
        #Save list of values for all classes in this fold
        fprs = []
        tprs = []
        aucs = []
        for i in range(num_classes):
            probs = v1[f"y_pred{i}"]
            true = list(v1['y_true'])
            true = [0 if tr != eval(str(i)) else 1 for tr in true]
            fpr, tpr, thresholds = roc_curve(true, probs)
            auc = roc_auc_score(true, probs)
            fprs.append(fpr)
            tprs.append(tpr)
            aucs.append(auc)
        
        #Generate no skill line (say always predicting the other classes)
        ns_probs = [0 for _ in range(len(probs))] #Just all  0's
        ns_fpr, ns_tpr, _ = roc_curve(true, ns_probs)
        
        #ADD lines to plot
        print('starting to plot', flush=True)
        #TO make it generalizable, use rainbow
        #color = iter(cm.rainbow(np.linspace(0, 5, num_classes+10))) #Get an extra number of colors just in case
        colors = ['orange','magenta','blue', 'red']
        for k in range(num_classes):
            #c = next(color)
            c = colors[k]
            ax[j].plot(fprs[k], tprs[k], color = c, label = f'{mapping[k]} AUC = {round(aucs[k],2)}')
        
        #Go to a whole different color for our no skill line
        #for l in range(3):
         #   c = next(color)

        ax[j].plot(ns_fpr, ns_tpr, linestyle='--', color = colors[k + 1])
        ax[j].set_xlabel('FPR')
        ax[j].set_ylabel('TPR')
        ax[j].legend(loc = 'lower right')
        ax[j].title.set_text(f'ROC curves for fold {j+1}')
        print('done with 1 fold plotting', flush=True)

    fig.suptitle(f'ROC curves over all folds', fontsize = 15)
    fig.savefig(home + 'class_3-fold_ROCs.png')


def plot_average_CI(home, preds, mapping, num_classes, self_attn = False):
    ''' For each class, plot average ROC curve showing standard deviation of TPR + light colored ROC curves for each fold
    *Colors assume 3 classes 
    Other arguments same as above function
    Refer here for additional help plotting: https://scikit-learn.org/stable/auto_examples/model_selection/plot_roc_crossval.html'''

    fig, ax = plt.subplots(1,num_classes, figsize = (15,10)) #Change as desired

    #FOR each class
    for i in range(num_classes):

        #Go through each fold to calculate (and plot if we want) tprs, fprs of this class from each fold so we can average it
        tprs = []
        aucs = []
        avg_fprs = np.linspace(0,1,100) #Here, we (indirectly) decide thresholds to plot ourselves -> whatever they are, they are at these 100 FPR values
        #colors = ['orange','magenta','purple'] #Assuming 3 folds...

        for j in range(len(preds)):
            print(j, flush=True)
            v1 = pd.read_parquet(home + preds[j] + 'predictions.parquet')
            print(v1)

            #FILTER TO get *validation set!
            set_info = pd.read_csv(home + preds[j] + 'slide_manifest.csv')
            names = set_info[set_info['dataset'] == 'validation']['slide'] #Validation set names
            v1 = v1[v1['slide'].isin(names)] #Only include this set
            print(v1)

            #print(v1['y_true'])
            probs = v1[f"y_pred{i}"]
            true = list(v1['y_true'])
            true = [0 if tr != eval(str(i)) else 1 for tr in true]
            fpr, tpr, __ = roc_curve(true, probs)
            auc = roc_auc_score(true, probs)
            #print(f'TPR thresholds for fold {j} are {len(tpr)}')
            #print(f'FPR thresholds for fold {j} are {len(tpr)}')
            interp_tpr = np.interp(avg_fprs, fpr, tpr) #LINEAR INTERPOLATION of TPR values @ the specific FPR values that we want
            tprs.append(list(interp_tpr))
            aucs.append(auc)

            #PLOT ROC for each fold but transparent (low alpha)
            #ax[i].plot(fpr, tpr, color = colors[j], alpha = 0.2, label = f'Fold {j} AUC = {round(auc,2)}')
        
        #Calculate values to plot average ROC curve with average AUC label
        print(tprs)
        tprs = np.array(tprs)
        avg_tprs = np.mean(tprs, axis=0) #Take average over all rows in a column (each row corresponds to a fold..)
        avg_auc = np.mean(aucs) #Shd just be 1 value
        std_dev = np.std(aucs)

        #Calculate values to plot TPR 1 standard deviation as gray shade-in
        std_tpr = np.std(tprs, axis=0)
        tprs_upper = np.minimum(avg_tprs + std_tpr, 1)
        tprs_lower = np.maximum(avg_tprs - std_tpr, 0)

        #Generate no skill line (say always predicting the other classes)
        ns_probs = [0 for _ in range(len(probs))] #Just all  0's
        ns_fpr, ns_tpr, _ = roc_curve(true, ns_probs)

        #Actually plot the above 3 features
        if(num_classes == 1):
            ax.plot(avg_fprs, avg_tprs, color = 'blue', label = f'Mean ROC (AUC = {round(avg_auc,2)} $\pm$ {round(std_dev,2)})')
            ax.fill_between( 
                avg_fprs,
                tprs_lower,
                tprs_upper,
                color="grey",
                alpha=0.2,
                label=r"$\pm$ 1 TPR std. dev.",
            )

            ax.plot(ns_fpr, ns_tpr, linestyle='--', color = 'red')

            ax.set_xlabel('FPR')
            ax.set_ylabel('TPR')
            ax.legend(loc = 'lower right', frameon=True, borderpad=1.5, markerscale=2, fontsize=14)
            #ax.title.set_text(f'ROC/AUC for {mapping[i]} class')

        else:
            ax[i].plot(avg_fprs, avg_tprs, color = 'blue', label = f'Mean ROC (AUC = {round(avg_auc,2)} $\pm$ {round(std_dev,2)})')
            ax[i].fill_between( 
                avg_fprs,
                tprs_lower,
                tprs_upper,
                color="grey",
                alpha=0.2,
                label=r"$\pm$ 1 TPR std. dev.",
            )

            ax[i].plot(ns_fpr, ns_tpr, linestyle='--', color = 'red')

            ax[i].set_xlabel('FPR')
            ax[i].set_ylabel('TPR')
            ax[i].legend(loc = 'lower right', frameon=True, borderpad=1.5, markerscale=2, fontsize=20)
            ax[i].title.set_text(f'ROC/AUC for {mapping[i]} class')

        print('done with 1 fold plotting', flush=True)

    if(self_attn):
        title = 'ROC/AUC over 3-fold CV for nonresponder class with self-attention'
    else:
        title = "ROC/AUC over 3-fold CV for nonresponder class"

    #fig.suptitle(title, fontsize = 20)
    fig.savefig(home + f'class-3fold_averageROC_selfattn1.pdf', format='pdf') #dpi = 300, selfattn_{self_attn} instead of transmil



if __name__ == "__main__":

    #For HER2+:
    #If need to evaluate still (or when calculating avg tile attn), run best model from each fold on all data
    '''
    home = '/nfs/turbo/umms-ukarvind/shared_data/bulk_to_spatial_ai/output/Yale_trastuzumab_response_cohort/'
    P = sf.load_project(home)
    pxl_size = 224
    um_size = 154
    dataset = P.dataset(
        tile_px = pxl_size,
        tile_um = um_size,
        filters = {'Responder': ['responder','nonresponder']})
    models = [f"{home}mil/00014-attention_mil-Responder/",
         f"{home}mil/00015-attention_mil-Responder/",
         f"{home}mil/00016-attention_mil-Responder/"]

    for i in range(3):
        model = models[i]
        #Use best trained MIL model (attention + prediction network!) to make predictions on ALL samples -> the best model has the highest AUC for validation set according to slideflow
        #Save @ mil_eval model folders
        P.evaluate_mil(
            model,
            'Responder',
            dataset = dataset,
            bags = home + "/bags_context/",
        )
    '''

    #NOTE: Need to copy slide_manifest.csv from the mil folder to mil_eval to have the validation vs training set labels in there
    #NOTE: In mil_eval, folders 0,1,2 are from 0,1,2 in eval - corresponding to non-self-attn version. Folders 6,7,8 in mil_eval correspond to 14,15,16 in eval - corr to self-attn version
    
    home = "/nfs/turbo/umms-ukarvind/shared_data/bulk_to_spatial_ai/output/Yale_trastuzumab_response_cohort/"
    preds = ["mil_eval/00009-attention_mil/", #TAKE best model from each fold, evaluate on all samples, but only use validation set from each fold to calculate AUC
            "mil_eval/00010-attention_mil/",
            "mil_eval/00011-attention_mil/"]

    mapping = {0: 'Nonresponder'} 
    self_attn = False

    #By default, the way I wrote the function above + since python is 0 indexing, it will treat class 0 as the positive class to calculate AUC
    #In our case, class 0 is 'nonresponder' and class 1 is 'responder' -> so AUC is calculated assuming nonresponder, or therapy resistance, is positive class 
    num_classes = 1
    plot_average_CI(home, preds, mapping, num_classes, self_attn)
    