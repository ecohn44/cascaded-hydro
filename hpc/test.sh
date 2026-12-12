#!/bin/sh
#
#SBATCH -A xulab
#SBATCH -J test
#SBATCH -c 16
#SBATCH -t 0-01:00
#SBATCH --mem=100G
#SBATCH --mail-type=begin
#SBATCH --mail-type=end
#SBATCH --mail-user=ec3766@columbia.edu

module load gurobi/11.0.1
module load MATLAB/R2023b
echo "Launching a MATLAB run"
date

matlab -batch "addpath('/insomnia001/shared/apps/gurobi/11.0.1/matlab'); basicTest" > matoutfile 2>&1