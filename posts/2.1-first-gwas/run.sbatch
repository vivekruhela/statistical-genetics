#!/usr/bin/env bash
#SBATCH --job-name=statgen-post-2.1
#SBATCH --constraint=cpu8mem64b
#SBATCH --cpus-per-task=2
#SBATCH --mem=56G
#SBATCH --time=04:00:00
#SBATCH --output=statgen-post-2.1-%j.log
# Post 2.1 as a Slurm job on a compute node: both tracks and the R = Python check.
# Submit from the repository root, after post 1.3 has run (its PCs are read, not rebuilt):
#   sbatch posts/2.1-first-gwas/run.sbatch data results/post-2.1-check results/post-1.3-check/r
# --constraint picks a node type; without it some clusters give a small default node and reject
# the job. List yours with: sinfo -o "%P %N %f %c %m", and change it here or on the command line:
#   sbatch --constraint=<feature> posts/2.1-first-gwas/run.sbatch data
# Needs no internet: everything comes from the genotypes and GWAS summary statistics the data build made.
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-.}"
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate statgen-r
echo "running on $(hostname), $(date)"
export THREADS=${SLURM_CPUS_PER_TASK:-4}
PYTHON=$(conda run -n statgen-py which python) bash posts/2.1-first-gwas/check.sh "${1:-data}" \
  "${2:-results/post-2.1-check}" "${3:-results/post-1.3-check/r}"
