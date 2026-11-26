import numpy as np
import matplotlib as mpl
import matplotlib.pyplot as plt
import matplotlib.patches as patches
from PIL import Image, ImageDraw, ImageSequence, ImageColor
import json
import anndata as ad
import scanpy as sc
import pandas as pd
import os
import pickle
import math
import cv2
import seaborn as sns
#import squidpy as sq
import argparse
Image.MAX_IMAGE_PIXELS = None


#Set sample 
#From training set
#s = 'O14-02301' #This one has almost 80% of top attn made up of pattern 10 but only 243 tiles total
#s = 'S11-24835' #This one has more tiles...(4150)

#s = 'O10-12717' #Nonresponder too
#s = 'S15-27036' #Nonresp too
#s = 'S16-00356' #Responder -to do

#From test set
s = 'SPA125' #The sample with most patt 13 spots/tiles

#Set patt of interest if required
patt = 13

def map_to_one_cat(adata, patt_var):
    '''This function takes all patterns from low attention regions and maps to 1 group called low attn. Assumes the patterns are stored in variable called patt_var
    ALSO can map all patterns from high attn to 1 group if we want; second new_values line below '''

    #MAKE all low attn patterns into 1 group - makes it easier for plotting + we don't really care about the individual attention patterns
    adata.obs['new_patt'] = adata.obs[patt_var].copy()

    new_values = list(map(lambda x: 'low_attn' if len(x.split("-")) > 1 else x, adata.obs['new_patt'])) #Shd be split on '-' ideally, but should work with _ too
    #new_values = list(map(lambda x: 'low_attn' if len(x.split("-")) > 1 else 'high_attn', adata.obs['new_patt']))

    print(new_values[1:10])
    adata.obs['new_patt'] = new_values
    #adata.obs['new_patt'].unique()
    return(adata)



if __name__ == "__main__":
    #############################
    #Plot umaps of tile features
    home = "/nfs/turbo/umms-ukarvind/"
    #Load both labeled train + unlabeled spatial
    #p = home + 'shared_data/bulk_to_spatial_ai/output/molecular_analysis/hest_fake_ffpe_res/both_train_spatial_feats.h5ad'
    #adata = ad.read_h5ad(p)
    #train = adata[adata.obs['dataset'] == 'training']

    #Load labeled train with UMAP calculated across all features 
    #p = home + 'shared_data/bulk_to_spatial_ai/output/molecular_analysis/hest_fake_ffpe_res/train_feats_umap.h5ad'
    #train = ad.read_h5ad(p)

    #OR load labeled spatial tiles
    p = home + "shared_data/bulk_to_spatial_ai/output/molecular_analysis/hest_fake_ffpe_res/all_spatial_labeled.h5ad"
    adata = ad.read_h5ad(p)

    #Set color palette - use same high attention labels as prev used when creating figs of tiles colored & overlaid on h&e
    #17 high attn, 23 low attn
    color_names = [
        "magenta",
        "green",
        "blue", 
        "white",
        "orange",
        "purple",
        "pink",
        "brown",
        "gray",
        "black",
        "yellow",
        "red",
        "cyan",
        "turquoise",
        "lavender",
        "olive",
        "maroon",
    ]
    low_attn = [
        "navy",
        "teal",
        "gold",
        "coral",
        "lime",
        "indigo",
        "beige",
        "crimson",
        "khaki",
        "orchid",
        "plum",
        "salmon",
        "chocolate",
        "tomato",
        "azure",
        "mintcream",
        "slateblue",
        "seagreen",
        "sienna",
        "skyblue",
        "peru",
        "wheat",
        "steelblue",
    ]

    labels = {str(i+1): color_names[i] for i in range(17)} #high attention
    i = 0
    for label in adata.obs['patt'].unique(): #Named leiden in training set (and the adata obj with both training & spatial), but patt in spatial
        if label in labels.keys():
            continue
        else:
            labels[label] = low_attn[i]
            i+=1
    labels['low_attn'] = 'thistle' #IF we want to just plot low attn and all the high attn patterns, set low attn to thistle (white = patt4) 
    print(labels) #FINAL color dict!

    #Get umap for dataset if needed
    #PLOT spatial dataset umap
    '''
    n_nbs = math.ceil(math.sqrt(len(adata.obs_names)))
    sc.pp.neighbors(adata, n_neighbors = n_nbs, use_rep = 'X')
    sc.tl.umap(adata)

    print('plotting first umap')
    sc.pl.umap(adata, color = 'patt', palette = labels, 
            title = 'Spatial dataset mapped clusters',
            save = 'spatial-umap_colors.png')
    
    '''
    #Plot umap with labeled samples 
    #sc.pl.umap(train, color = 'sample', title = 'Train data all samples', save = 'train-samples_umap.pdf')
    #sc.pl.umap(train, color = 'leiden', palette = labels, 
     #          title = 'All training dataset clusters',
      #         save = 'train-all_umap_colors.png')

    
    #NOW get just the high attn tile names for later
    '''
    onegroup = map_to_one_cat(train, 'leiden') #Group high attn patterns in one, low attn patterns in another
    print('One group')
    print(onegroup)
    high_attn = onegroup[onegroup.obs['new_patt'] != 'low_attn']
    high_attn_names = high_attn.obs_names
    
    #Get umap for entire training set
    n_nbs = math.ceil(math.sqrt(len(train.obs_names)))
    sc.pp.neighbors(train, n_neighbors = n_nbs, use_rep = 'X')
    sc.tl.umap(train)

    #PLOT just high attn
    print('plotting first umap')
    high_subset = train[high_attn_names]
    sc.pl.umap(high_subset, color = 'leiden', palette = labels, 
            title = 'High attention leiden clusters',
            save = 'train-highattn_umap_colors.png')

    #PLOT both high and low attn
    print('plotting second umap')
    sc.pl.umap(train, color = 'leiden', palette = labels,
               title = 'All training dataset clusters',
               save = 'train-all_umap_colors.pdf')
    
    #PLOT both high and low attn, but with low attn as just 1 category
    #Save just training set with umap
    #train.write_h5ad(f"{home}shared_data/bulk_to_spatial_ai/output/molecular_analysis/hest_fake_ffpe_res/train_feats_umap.h5ad")
    '''
    
    #NEED to redo 3 main umaps with the same color palette: (1) Just high attn from training dataset, (2) All tiles from training dataset marked with high and low..
    #..attn patterns. ALSO create one that shows high attn patterns and the color black for all low attn. (3) Just spatial dataset tiles 
    #Then (4) Overlaid on tiles as below for spa125, and (5) Plot spot-level assignments with same colors for 121, 125, and another one (maybe 120)

    ###############################
    #TEST loading and plotting gene exp or other variables from the adata version we know works 
    '''
    p2 = f"/nfs/turbo/umms-ukarvind/shared_data/bulk_to_spatial_ai/output/molecular_analysis/hest_fake_ffpe_res/broad_subref/all_spot_patts_deconv.h5ad"
    spatial_spots = ad.read_h5ad(p2)
    #print(new)
    #print(new.uns['spatial'])
    samp = spatial_spots[spatial_spots.obs['sample'] == s]
    samp = map_to_one_cat(samp, 'patt')
    #with mpl.rc_context({'axes.facecolor':  'black',
     #                   'figure.figsize': [4.5, 5]}):
    print(samp)
    #samp.uns['spatial'] = samp.uns['spatial'][]
    sc.pl.spatial(samp, color = 'new_patt', library_id = s, img_key = 'downscaled_fullres', palette = labels, save = f'{s}_color.pdf')
    '''
    
    ###############################
    #NOW plot spatial maps for cell type neighborhoods
    '''
    #Get the new adata objs saved per sample, with nbd info and all spots saved (not just top attn or anything)
    home = "/nfs/turbo/umms-ukarvind/kulkarnr/slideflow_test/"
    p = f'{home}slideflow_sammy/Clustering_res/DE_co-occurrence/all_spots_var_h5s/{s}_nbds_all.h5ad'
    adata = ad.read_h5ad(p)
    adata.uns['spatial'] = {s: adata.uns['spatial'][s]}
    print(adata)

    with mpl.rc_context({'axes.facecolor':  'black',
                        'figure.figsize': [4.5, 5]}):

        sc.pl.spatial(adata, cmap = 'magma', color = 'nbd')
        plt.show()


    #adata.obs['nbd'] = adata.obs['nbd'].astype('category')
    #sq.pl.spatial_scatter(adata, color="nbd")
    #plt.show()
    '''
    ###################################
    #Plot the tiles labeled with patterns, overlaid on histology figs
    '''
    spatial = True #Whether we are plotting for spatial or training data

    #First set all paths
    home = "/nfs/turbo/umms-ukarvind/"

    #Paths to full image, adata with tiles + center coordinates, and where to save overlaid tile pattern info
    if(spatial):
        path = f"{home}shared_data/bulk_to_spatial_ai/data/spatial/HEST_HER2+/wsis/" 
        name = "all_spatial_labeled"
        all_s = sc.read_h5ad(f"{home}shared_data/bulk_to_spatial_ai/output/molecular_analysis/hest_fake_ffpe_res/{name}.h5ad")
        save_p = f'{home}shared_data/bulk_to_spatial_ai/output/molecular_analysis/hest_fake_ffpe_res/map_patt_figures/{s}_patterns_overlap.pdf'
        all_s = map_to_one_cat(all_s, patt_var = 'patt') #NOW all_s has new_patt category with just 1 group for all low attn patterns
        patt_var = 'new_patt' #WHERE the pattern info is stored when plotting

    else:
        path = f"{home}shared_data/bulk_to_spatial_ai/data/HER2_tumor_ROIs/PKG - HER2 tumor ROIs_v3/Yale_trastuzumab_response_cohort/SVS/"
        name = "top_attn_0.2_nbs=1200_selfattn"
        all_s = sc.read_h5ad(f"{home}shared_data/bulk_to_spatial_ai/output/Yale_trastuzumab_response_cohort/Clustering_res/{name}.h5ad")
        save_p = f'{home}shared_data/bulk_to_spatial_ai/output/Yale_trastuzumab_response_cohort/Clustering_res/{s}_patterns_selfattn.png'
        patt_var = 'leiden'

    im = Image.open(f"{path}{s}.tif") 

   
    #Get dict to represent different color per pattern
    #NOTE: Red was showing up as dark blue, and blue is showing up as red -> but I think bc of how opencv reads in color channels backwards!!
    #Color dict created above!! Called 'labels'; trying to maintain main pattern colors between wsi overlaid tiles + spot level assignment
    #Original labels for patterns mapped to spatial data..
    #color_names = ['white', 'black','red','blue','olive','yellow',
     #     'lime','aqua', 'maroon','violet','deeppink','green','gold', 'teal', 'brown','gray','purple']

    frames=[]
    size = 224 #tile width, height 
    temp = all_s[all_s.obs['sample'] == s] #Sample specific
    #color_dict = {} #This is for the legend later
    #for i,c in enumerate(color_names):
     #   color_dict[f'Pattern {i+1}'] = c

    #Create mapping between pattern names and indices if spatial data
    if spatial:
        patt_indices = {name: i+1 for i,name in enumerate(all_s.obs[patt_var].unique())} #Start from 1, not 0
    else:
        patt_indices = {name: i+1 for i,name in enumerate(all_s.obs[patt_var].unique())} 

    print(patt_indices)

    #ISSUE is we have 50% tile overlap!! So get the one that are actually 224 pixels away and only plot those
    #Get the coordinates in order of x coord? Then by y coord. And then skip coords that are < size away

    for i, page in enumerate(ImageSequence.Iterator(im)):
        if(i>0): #Only run for first page/frame since in svs, this is the baseline fullres image
            break
        print(f'layer {i}')
        page = page.copy()
        x_coords = temp.obs['x']
        y_coords = temp.obs['y']
        coords = pd.DataFrame({'x':x_coords, 'y':y_coords})
        coords = coords.sort_values(by = ['x','y']) #Sort by x, then y
        patterns = temp.obs[patt_var]

        patt_counts = {} #Start off with no patterns -> to track how many of each pattern in this image

        track = (coords['x'][0],coords['y'][0]) #Keep track of the last tile coords
    
        for j, (x,y) in enumerate(zip(coords['x'], coords['y'])):
            #print(f'tile {j}')
            #IF this next tile is overlapping with the previous, skip it (ONLY PLOT non-overlapping tiles)
            #Use absolute val since for first column the track will always be < next coord, but then..
            #..we slide over to next column but track y coordinate will be > next y coord
            #Just comment out below lines if we don't want to skip overlapping tiles
            
            #if(x-track[0] != 0 and abs(x-track[0]) < size):
             #   continue
            #if(y-track[1] != 0 and abs(y-track[1]) < size):
             #   continue
            #track = (x,y) #We are only tracking the tiles we are actually plotting...
            

            ######
            #print(x,y) #Only print if we're actually plotting

            #Coordinates are top left x, top left y, bottom right x, bottom right y
            box = (x-(size/2), y-(size/2), x+(size/2), y+(size/2)) #Assuming top left corner of image is (0,0)

            #ASSUMING we are going through tiles in same order as the 'patterns' adata subset above, patterns[j] is the pattern of this current tile
            if(patt_counts == {}):
                patt_counts[patterns[j]] = 1
            elif(patterns[j] in patt_counts.keys()):
                patt_counts[patterns[j]] += 1
            else:
                patt_counts[patterns[j]] = 1

            #Plot rect onto new img and get composite
            #new = Image.new('RGBA', page.size, (255, 255, 255, 0))
            #draw = D.Draw(new)
            #draw.rectangle(box, outline = colors[patt],
            #           fill=(255, 0, 0, 0))
            #out = Image.alpha_composite(page, new)
            
        
            #Original plotting
            draw = ImageDraw.Draw(page)
            patt = patt_indices[patterns[j]] #Get index of patt for color names
            #if(patterns[j] == '13'):
             #   print(patt)
              #  print(color_names[patt-1])
            draw.rectangle(box, fill = labels[patterns[j]], outline = (0)) #fill = (255,255,255,0))

        print(patt_counts)
        frames.append(page)


    print(frames[0].size)
    frames[0].save(save_p) #compression="jpeg", tiffinfo={"RowsPerStrip": 16}) #save_all=True, append_images=frames[1:])

    # Read the TIFF image using OpenCV and flip channels (Since we're saving colors as RGB but openCV reads in as BGR)
    #image = cv2.imread(save_p)
    #img_rgb = cv2.cvtColor(image, cv2.COLOR_BGR2RGB)

    #plt.imshow(img_rgb)
    #plt.show()
    #plt.savefig(f'{home}shared_data/bulk_to_spatial_ai/output/Yale_trastuzumab_response_cohort/Clustering_res/{s}_patterns.png')
    '''
    
    #Create and save a legend separately if we want
    '''
    # Legend settings
    start_x, start_y = 20, 20  # Starting position for the legend
    rectangle_size = 20
    text_offset_x = 30
    text_offset_y = 15
    line_height = 30

    # Draw each color and label on the image
    for label, color in color_dict.items():
        value = ImageColor.getrgb(color)  
        # Draw the color rectangle
        cv2.rectangle(img_rgb, (start_x, start_y), (start_x + rectangle_size, start_y + rectangle_size), value, -1)
        
        # Put the label text
        cv2.putText(img_rgb, label, (start_x + text_offset_x, start_y + text_offset_y), 
                    cv2.FONT_HERSHEY_SIMPLEX, 0.6, (255, 255, 255), 1, cv2.LINE_AA)
        
        # Move to the next line
        start_y += line_height

    # Display the image with the legend
    #cv2.imshow("Image with Legend", img_rgb)
    #cv2.waitKey(0)
    #cv2.destroyAllWindows()
    #cv2.imwrite(f'{home}kulkarnr/slideflow_test/slideflow_sammy/Clustering_res/{s}_patterns.png', img_rgb)
    '''

    ##########################

    #Plot spatial maps of top attention regions, with boxes overlaid representing where pattern 12 is
    '''
    samples = ['S1','S2','S4','S5','S6','S7','S8','S9','S10','S11','S12','S13','S14','S15','S16','S17','S18','S19','S20',
                'S21','S22','S24','S25','S26','S27']
    home = "/nfs/turbo/umms-ukarvind/kulkarnr/slideflow_test/"

    for i,s in enumerate(samples):
        #Get the new adata objs saved per sample, with nbd info and all spots saved (not just top attn or anything)
        p = f'{home}slideflow_sammy/Clustering_res/DE_co-occurrence/all_spots_var_h5s/{s}_nbds_all.h5ad'
        adata = ad.read_h5ad(p)
        adata.uns['spatial'] = {s: adata.uns['spatial'][s]}
        print(adata)

        total_attn = len(adata[adata.obs['top_perc_20'] == True])
        if(len(adata[adata.obs['high_attn'] == True].obs_names) < 0.15 * total_attn): #If this sample has <15% of top attn spots belonging to patt 12, skip it
            continue

        #FIRST get highres factor conversion and get spot coords in either hires or lowres (for sc spatial plotting since that doesn't use fullres)
        scale = adata.uns['spatial'][s]['scalefactors']['tissue_hires_scalef']
        x_hires = adata.obsm['spatial'][:,0] * scale
        y_hires = adata.obsm['spatial'][:,1] * scale

        #Now draw rectangle around each spot
        ''''''
        highres_diam = adata.uns['spatial'][s]['scalefactors']['spot_diameter_fullres'] * scale
        ordered = np.argsort(adata.obsm['spatial'], axis=0) #This gives min to max x,y values' indices
        fig,ax = plt.subplots(1)
        for i, index in enumerate(ordered):
            #Go by y coordinate order since we want to start at top left, go all the way across, then go to next row in img...
            coords = adata.obsm['spatial'][index[1],:] * scale #Center of spot in highres!

            #Get whether the spot is patt 12 or not
            #attn = int(adata.obs.iloc[[index[1]]]['top_perc_20']) #Get if the spot is top attn or not -> just plot this as color of spot
            patt = int(adata.obs.iloc[[index[1]]][f'high_attn']) #Get if its pattern 12 or not (among high attn spots)
            
            x_min = coords[0] - float(highres_diam/2)
            y_min = coords[1] - float(highres_diam/2)
            width = highres_diam
            height = highres_diam

            if(patt == 1): 
                ax.add_patch(patches.Rectangle((x_min,y_min), width, height, facecolor = 'none', edgecolor = 'r', 
                                                linewidth=2))

        ''''''
        #Draw patches over histology - this works!
        print(adata.uns['spatial'])
        #sc.pl.spatial(adata, color = ['top_perc_20'], ax=ax, palette = ['blue','green'], img_key = 'hires', title = f'{s} top 20% attn regions with pattern 12 spots in red')
        sc.pl.spatial(adata, color = ['top_perc_20'], palette = ['blue','green'], img_key = 'hires', title = f'{s} top 20% attn regions')
        #plt.savefig(f'{home}slideflow_sammy/Clustering_res/General_figs/{s}_spatial_patt.png')

    '''

    ##############################
    #Create heatmap from compositions dataframe
    '''
    home = "/nfs/turbo/umms-ukarvind/shared_data/bulk_to_spatial_ai"
    comps_df = "all_comps_nbs=1200_selfattn"
    comps = pd.read_csv(f"{home}/output/Yale_trastuzumab_response_cohort/Clustering_res/{comps_df}.csv", index_col=0) #Keep row names as first column. Also by default will infer colnames
    g = sns.heatmap(comps.iloc[:,:-1], annot_kws={"fontsize": 3} )

    wanted_label = 12 #Index of pattern of interest
    x, y, w, h = wanted_label, 0, 1, len(comps.index)
    g.add_patch(patches.Rectangle((x, y), w, h, fill=False, edgecolor='white', lw=2, clip_on=False))
    g.tick_params(length=0)


    plt.title("Pattern composition over top 20% attention region across all samples")
    plt.xlabel("Pattern")
    #plt.ylabel("Sample")
    plt.tight_layout()
    plt.show()
    #g.set_yticklabels(g.get_yticklabels(), rotation=0)
    '''
