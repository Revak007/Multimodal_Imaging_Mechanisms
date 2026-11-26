#!/bin/bash
# The interpreter used to execute the script

#SBATCH --job-name=Cside_patt13_trial
#SBATCH --mail-user=kulkarnr@umich.edu
#SBATCH --mail-type=ALL
#SBATCH --cpus-per-task=1
#SBATCH --nodes=2
#SBATCH --ntasks-per-node=1
#SBATCH --mem-per-cpu=60g
#SBATCH --time=02-00:00:00
#SBATCH --account=ukarvind0
#SBATCH --partition=standard
#SBATCH --output=/nfs/turbo/umms-ukarvind/kulkarnr/slideflow_test/Modularized_framework/Molecular_mechs/Differential_expression/Cside_patt13_broad_sub_trialgouri.log

module load R
module load gsl

# The application(s) to execute along with its input arguments and options:
Rscript CSide_aggregate.R
/bin/hostname
sleep 60