#!/bin/sh
#
#SBATCH -A xulab               # Replace ACCOUNT with your group account name 
#SBATCH -J test               # The job name
#SBATCH -c 16                   # Number of cores to use (max 32)
#SBATCH -t 0-01:00              # Runtime in D-HH:MM
#SBATCH --mem=100G       # The memory the job will use total
#SBATCH --mail-type=begin
#SBATCH --mail-type=end
#SBATCH --mail-user=ec3766@columbia.edu #Replace with your own email address


module load matlab

echo "Launching a Matlab run"
date

#Command to execute Matlab code
matlab -nosplash -nodisplay -nodesktop -r clusterTest > matoutfile

# End of script
