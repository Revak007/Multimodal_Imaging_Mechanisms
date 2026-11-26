#!/bin/bash
# The interpreter used to execute the script

#SBATCH --job-name=virchow_feats
#SBATCH --mail-user=kulkarnr@umich.edu
#SBATCH --mail-type=ALL
#SBATCH --partition=gpu
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=4
#SBATCH --gpus-per-task=1
#SBATCH --mem-per-cpu=40g
#SBATCH --time=2-00:00:00
#SBATCH --account=ukarvind99
#SBATCH --output=/nfs/turbo/umms-ukarvind/kulkarnr/slideflow_test/Modularized_framework/Preprocessing_style_transfer/virchow_train_feats.log

eval "$(conda shell.bash hook)"
conda activate sf

# The application(s) to execute along with its input arguments and options:
python3 preprocess_extract_train_tiles.py --self_attn
/bin/hostname
sleep 60