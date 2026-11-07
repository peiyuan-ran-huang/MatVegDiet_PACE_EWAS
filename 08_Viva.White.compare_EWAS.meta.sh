#!/bin/bash -l
#SBATCH --job-name=VivaWhite_compare
#SBATCH --account=YOUR_HPC_ACCOUNT
#SBATCH --partition=compute
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --time=01:00:00
#SBATCH --output=%x_%j.out
#SBATCH --error=%x_%j.err

# Load R module
module load languages/R/4.3.3

WORK_DIR="/user/work/zd20208/MatVegDiet_PACE_EWAS/scripts/"
OUT_DIR="/user/work/zd20208/MatVegDiet_PACE_EWAS/results/meta_Viva_White/consistency/"
cd "$WORK_DIR" || exit 1
mkdir -p "$OUT_DIR"

Rscript 08_Viva.White.compare_EWAS.meta.R > "${OUT_DIR}08_run.log" 2>&1
