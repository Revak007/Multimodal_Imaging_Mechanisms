#!/bin/bash
# The interpreter used to execute the script

#SBATCH --job-name=make_figs
#SBATCH --mail-user=kulkarnr@umich.edu
#SBATCH --mail-type=ALL
#SBATCH --partition=standard
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=60g
#SBATCH --time=02:00:00
#SBATCH --account=ukarvind99
#SBATCH --output=/nfs/turbo/umms-ukarvind/kulkarnr/slideflow_test/Modularized_framework/Classify_and_identify_patts/make_figs.log

eval "$(conda shell.bash hook)"
conda activate sf

# The application(s) to execute along with its input arguments and options:
python3 Make_figs.py

/bin/hostname
sleep 60