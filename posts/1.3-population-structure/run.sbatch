#!/usr/bin/env bash
#SBATCH --job-name=statgen-post-1.3
#SBATCH --constraint=cpu16mem128b
#SBATCH --cpus-per-task=4
#SBATCH --mem=24G
#SBATCH --time=02:00:00
#SBATCH --output=statgen-post-1.3-%j.log
# Post 1.3 as a Slurm job on a compute node: both tracks and the R = Python check.
# Submit from the repository root:
#   sbatch posts/1.3-population-structure/run.sbatch data results/post-1.3-check
# --constraint picks a node type; without it some clusters give a small default node and reject
# the job. List yours with: sinfo -o "%P %N %f %c %m", and change it here or on the command line:
#   sbatch --constraint=<feature> posts/1.3-population-structure/run.sbatch data
# Needs no internet: everything comes from the genome-wide genotypes the data build made.
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-.}"
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate statgen-r
echo "running on $(hostname), $(date)"
export THREADS=${SLURM_CPUS_PER_TASK:-4}
PYTHON=$(conda run -n statgen-py which python) bash posts/1.3-population-structure/check.sh "${1:-data}" "${2:-results/post-1.3-check}"
