#!/bin/bash
# The interpreter used to execute the script

#SBATCH --job-name=rank_sum_ai-ffpe
#SBATCH --mail-user=kulkarnr@umich.edu
#SBATCH --mail-type=ALL
#SBATCH --cpus-per-task=1
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --mem-per-cpu=100g
#SBATCH --time=02-00:00:00
#SBATCH --account=ukarvind99
#SBATCH --partition=standard
#SBATCH --output=/nfs/turbo/umms-ukarvind/kulkarnr/slideflow_test/Modularized_framework/Preprocessing_style_transfer/rank_sum_ai-ffpe.log

module load R
module load gsl

# The application(s) to execute along with its input arguments and options:
Rscript Rank_sum_ai-ffpe.R
/bin/hostname
sleep 60