#!/bin/bash
# The interpreter used to execute the script

#SBATCH --job-name=Cellchat_broad
#SBATCH --mail-user=kulkarnr@umich.edu
#SBATCH --mail-type=ALL
#SBATCH --cpus-per-task=1
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --mem-per-cpu=60g
#SBATCH --time=01-00:00:00
#SBATCH --account=ukarvind0
#SBATCH --partition=standard
#SBATCH --output=/nfs/turbo/umms-ukarvind/kulkarnr/slideflow_test/Modularized_framework/Molecular_mechs/CCI/Cellchat_broad.log

module load R
module load gsl

# The application(s) to execute along with its input arguments and options:
Rscript CellChat_script.R
/bin/hostname
sleep 60