#!/bin/bash
# The interpreter used to execute the script

#SBATCH --job-name=model_LR_genes_brca
#SBATCH --mail-user=kulkarnr@umich.edu
#SBATCH --mail-type=ALL
#SBATCH --cpus-per-task=1
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --mem-per-cpu=150g
#SBATCH --time=02-00:00:00
#SBATCH --account=ukarvind99
#SBATCH --partition=standard
#SBATCH --output=/nfs/turbo/umms-ukarvind/kulkarnr/slideflow_test/Modularized_framework/Molecular_mechs/CCI/Model_lr_genes_brca.log

module load R
module load gsl

# The application(s) to execute along with its input arguments and options:
Rscript model_lr_genes.R
/bin/hostname
sleep 60