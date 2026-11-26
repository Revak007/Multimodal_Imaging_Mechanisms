#!/bin/bash
# The interpreter used to execute the script

#SBATCH --job-name=extract_fake_tfrs_bags
#SBATCH --mail-user=kulkarnr@umich.edu
#SBATCH --mail-type=ALL
#SBATCH --partition=largemem
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=4
#SBATCH --mem-per-cpu=50g
#SBATCH --time=4-00:00:00
#SBATCH --account=ukarvind99
#SBATCH --output=/nfs/turbo/umms-ukarvind/kulkarnr/slideflow_test/Modularized_framework/Preprocessing_style_transfer/extract_fake_tfrs_bags.log

eval "$(conda shell.bash hook)"
conda activate sf

# The application(s) to execute along with its input arguments and options:
python3 make_fake_ffpe_tfr.py
/bin/hostname
sleep 60