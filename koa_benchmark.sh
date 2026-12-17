#!/bin/bash
#SBATCH --job-name=brca1-scaling
#SBATCH --cpus-per-task=8
#SBATCH --mem=8G
#SBATCH --time=02:00:00
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-$PWD}"
python3 final_experiment.py --workers 8 --output runs/final-full
for n in 600 1200 2400 4800; do
  python3 final_experiment.py --genes BRCA1 --limit "$n" --shuffles 1 --workers 1 --output "runs/size-$n"
done
for repeat in 1 2 3; do
  for workers in 1 2 4 8; do
    python3 final_experiment.py --genes BRCA1 --shuffles 5 --workers "$workers" --output "runs/scale-$repeat-$workers"
  done
done
