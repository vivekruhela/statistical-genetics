#!/usr/bin/env bash
#SBATCH --job-name=statgen-post-1.1
#SBATCH --constraint=cpu16mem128b
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=01:00:00
#SBATCH --output=statgen-post-1.1-%j.log
# Post 1.1 as a Slurm job on a compute node: both tracks and the R = Python check (a few minutes).
# Submit from the repository root:
#   sbatch posts/1.1-meet-the-cohort/run.sbatch data results/post-1.1-check
# --constraint picks a node type; without it some clusters give a small default node and reject
# the job. List yours with: sinfo -o "%P %N %f %c %m", and change it here or on the command line:
#   sbatch --constraint=<feature> posts/1.1-meet-the-cohort/run.sbatch data
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-.}"
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate statgen-r
echo "running on $(hostname), $(date)"
PYTHON=$(conda run -n statgen-py which python) bash posts/1.1-meet-the-cohort/check.sh "${1:-data}" "${2:-results/post-1.1-check}"
