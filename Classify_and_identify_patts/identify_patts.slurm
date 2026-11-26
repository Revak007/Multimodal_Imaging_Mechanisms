#!/bin/bash
# The interpreter used to execute the script

#SBATCH --job-name=trastu_patts
#SBATCH --mail-user=kulkarnr@umich.edu
#SBATCH --mail-type=ALL
#SBATCH --partition=largemem
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=200g
#SBATCH --time=3-00:00:00
#SBATCH --account=ukarvind0
#SBATCH --output=/nfs/turbo/umms-ukarvind/kulkarnr/slideflow_test/Modularized_framework/Classify_and_identify_patts/cluster_sweep.log

eval "$(conda shell.bash hook)"
conda activate sf

# The application(s) to execute along with its input arguments and options:
python3 identify_patterns.py --subset --percent=0.20 --self_attn

/bin/hostname
sleep 60