import numpy as np
import matplotlib.pyplot as plt
from scipy import linalg
import anndata as ad
import pandas as pd
import torch
import os


def calculate_frechet_distance(mu1, sigma1, mu2, sigma2, eps=1e-6):
    """Numpy implementation of the Frechet Distance.
    The Frechet distance between two multivariate Gaussians X_1 ~ N(mu_1, C_1)
    and X_2 ~ N(mu_2, C_2) is
            d^2 = ||mu_1 - mu_2||^2 + Tr(C_1 + C_2 - 2*sqrt(C_1*C_2)).

    Stable version by Dougal J. Sutherland.

    Params:
    -- mu1   : Numpy array containing the activations of a layer of the
               inception net (like returned by the function 'get_predictions')
               for generated samples.
    -- mu2   : The sample mean over activations, precalculated on an
               representative data set.
    -- sigma1: The covariance matrix over activations for generated samples.
    -- sigma2: The covariance matrix over activations, precalculated on an
               representative data set.

    Returns:
    --   : The Frechet Distance.
    """

    mu1 = np.atleast_1d(mu1)
    mu2 = np.atleast_1d(mu2)

    sigma1 = np.atleast_2d(sigma1)
    sigma2 = np.atleast_2d(sigma2)

    assert (
        mu1.shape == mu2.shape
    ), "Training and test mean vectors have different lengths"
    assert (
        sigma1.shape == sigma2.shape
    ), "Training and test covariances have different dimensions"

    diff = mu1 - mu2

    # Product might be almost singular
    covmean, _ = linalg.sqrtm(sigma1.dot(sigma2), disp=False)
    if not np.isfinite(covmean).all():
        msg = (
            "fid calculation produces singular product; "
            "adding %s to diagonal of cov estimates"
        ) % eps
        print(msg)
        offset = np.eye(sigma1.shape[0]) * eps
        covmean = linalg.sqrtm((sigma1 + offset).dot(sigma2 + offset))

    # Numerical error might give slight imaginary component
    if np.iscomplexobj(covmean):
        if not np.allclose(np.diagonal(covmean).imag, 0, atol=1e-3):
            m = np.max(np.abs(covmean.imag))
            raise ValueError("Imaginary component {}".format(m))
        covmean = covmean.real

    tr_covmean = np.trace(covmean)

    return diff.dot(diff) + np.trace(sigma1) + np.trace(sigma2) - 2 * tr_covmean


def concat_tensors(samples, bags):
    '''Given a list of samples, read in the saved pytorch tensors (features) for each of these samples from the home/bags directory, concatenate these tensors,..
    #..and return as adata object

    Parameters:
    samples: List of sample names (same as file names of tensors/indices)
    bags: Location of bag features
    '''

    x = [] #This will have the center x coordinates of patches over all WSI's 
    y = [] #This will have center y coords of patches over all WSI's
    corr_s = [] #This will be array representing which sample each patch belongs to
    #unique_names = [] #This will be array representing the patch name -> {sample_name}_{patchnum} starting from 0 index

    for i,s in enumerate(samples):
        index = np.load(bags + f'{s}.index.npz')['arr_0'] #Load (x,y)
        current = torch.load(bags + f'{s}.pt') #Load tensor data values
        x.extend(map(lambda both: both[0], index)) #Assuming the order is [x,y]
        y.extend(map(lambda both: both[1], index))
        if(i == 0):
            all_data = current
        else:

            all_data = torch.cat((all_data, current), 0)

        corr_s.extend(np.repeat(s,current.shape[0]))
        #unique_names.extend(list(map(lambda x: s + "_" + str(x), np.arange(current.shape[0]))))

    all_ad = ad.AnnData(np.array(all_data))
    all_ad.obs['x'] = x
    all_ad.obs['y'] = y
    all_ad.obs['sample'] = corr_s
    #all_ad.obs['patch_num'] = unique_names #Don't necessarily need this; add back in if needed
    return(all_ad)
        


if __name__ == "__main__":
    home = "/nfs/turbo/umms-ukarvind/"

    #First, get the features for real ffpe dataset with dimensions images x features (before any self-attn mechanism)
    real = home + "shared_data/bulk_to_spatial_ai/output/Yale_trastuzumab_response_cohort/bags/"
    samples = set(list(map(lambda x: x.split(".")[0] if x.endswith('.pt') else '', os.listdir(real))))
    samples = list(filter(None, samples)) #Remove the empty strings (repeats or non-sample files)
    real_adata = concat_tensors(samples, real)
    real_matrix = real_adata.X
    real_df = pd.DataFrame(real_matrix)
    real_df.index = real_adata.obs_names
    real_df.columns = real_adata.var_names
    real_df.to_csv(home + "shared_data/bulk_to_spatial_ai/output/AI-FFPE/training_ffpe_B.csv")
    mu1 = np.mean(real_matrix, axis=0)
    sigma1 = np.cov(real_matrix, rowvar=False)
    print('Real data done')

    #Repeat for fake ffpe dataset, for every epoch
    #First get the test/val samples we want to calculate fid score for
    pseudo_loc = f"bags_fake_other_epochs/epoch-1" #Or just bags_fake_ffpe if epoch 15 
    pseudo = home + f"shared_data/bulk_to_spatial_ai/output/molecular_analysis/spatial_tiles_hest/{pseudo_loc}/" #This may change based on which epoch of GAN we're using to create fake ffpe imgs
    samp_names = list(map(lambda x: x.split(".")[0], os.listdir(pseudo)))
    samp_names = list(set(samp_names) - set(['bags_config']))
    samp_names = list(filter(None, samp_names)) #Remove any Nones or empty strings
    print(samp_names)

    #OLD  way to get just val/test samples
    #fake_imgs = home + "shared_data/bulk_to_spatial_ai/output/AI-FFPE/testA/" #To get which samples are from the test set, since its easier to rerun just 5 samples'..
    #..fake ffpe generation + feature extraction using each model's epoch if necessary
    #samples2 = set(list(map(lambda x: x.split("_")[0] if x != 'Thumbs.db' else '', os.listdir(fake_imgs))))
    #ADD samples from validation set - so we just make it into one big test set
    #fake_val_imgs = home + "shared_data/bulk_to_spatial_ai/output/AI-FFPE/valA/"
    #samples2 = samples2.union(set(list(map(lambda x: x.split("_")[0] if x != 'Thumbs.db' else '', os.listdir(fake_val_imgs)))))

    #epochs = [3,5,10,13,15]
    epochs = [15]
    epoch_vals = [] #SAVE fid scores over epochs for plotting
    for epoch in epochs:
        if (epoch != 15):
            pseudo_loc = f"bags_fake_other_epochs/epoch-{epoch}"
        else:
            pseudo_loc = f"bags_fake_ffpe/"
        pseudo = home + f"shared_data/bulk_to_spatial_ai/output/molecular_analysis/spatial_tiles_hest/{pseudo_loc}/"
    
        #Get tile x features matrix for test/val samples from spatial dataset 
        pseudo_adata = concat_tensors(samp_names, pseudo)
        pseudo_matrix = pseudo_adata.X
        if (epoch == 15): #Save tile x feature matrix for final epoch/epoch we're using, so we can do rank-sum on indiv features + plot distribs as examples
            pseudo_df = pd.DataFrame(pseudo_matrix)
            pseudo_df.index = pseudo_adata.obs_names
            pseudo_df.columns = pseudo_adata.var_names
            pseudo_df.to_csv(home + "shared_data/bulk_to_spatial_ai/output/AI-FFPE/psuedo_ffpe_A.csv")
        print('Fake ffpe data done')

        #Calculate mu and sigma for pseudo ffpe matrix (across axis=0; for 1 col at a time) -> so this will give 2048 dimensional vectors for each dataset
        mu2 = np.mean(pseudo_matrix, axis=0)
        sigma2 = np.cov(pseudo_matrix, rowvar=False)
        print('Calculated feature stats')

        #Copy their frechet distance equation
        dist = calculate_frechet_distance(mu1, sigma1, mu2, sigma2)
        print(dist)
        epoch_vals.append(dist)

    plt.plot(epochs, epoch_vals)
    plt.title('FID score over epochs between real and pseudo (test set) FFPE')
    plt.xlabel('Epochs')
    plt.ylabel('FID score')
    plt.show()


