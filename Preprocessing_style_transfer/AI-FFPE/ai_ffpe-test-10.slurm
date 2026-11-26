#!/bin/bash
# The interpreter used to execute the script

#SBATCH --job-name=test_frozen_ffpe10
#SBATCH --mail-user=kulkarnr@umich.edu
#SBATCH --mail-type=ALL
#SBATCH --partition=gpu
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --gpus-per-task=1
#SBATCH --mem=20g
#SBATCH --time=2-00:00:00
#SBATCH --account=ukarvind0
#SBATCH --output=/nfs/turbo/umms-ukarvind/kulkarnr/slideflow_test/Modularized_framework/Map_tiles_ST/test_frozen_ffpe_ontest-10.log

eval "$(conda shell.bash hook)"
conda activate ai-ffpe

# The application(s) to execute along with its input arguments and options:
python test.py --dataroot /nfs/turbo/umms-ukarvind/shared_data/bulk_to_spatial_ai/output/AI-FFPE/ --name /nfs/turbo/umms-ukarvind/shared_data/bulk_to_spatial_ai/output/AI-FFPE-trained --CUT_mode CUT --phase val --epoch 10 --num_test 10526

/bin/hostname
sleep 60