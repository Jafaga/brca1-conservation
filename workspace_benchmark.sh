#!/bin/bash
# Reproduce the local workload separately from the KOA job.
set -euo pipefail
cd "$(dirname "$0")"
python3 validate_final.py
python3 final_experiment.py --workers 8 --output runs/final-full
for n in 300 600 1200 2400; do
    python3 final_experiment.py --genes BRCA1 --limit "$n" --shuffles 0 --workers 1 --output "runs/local-size-$n"
done
for r in 1 2 3; do
    for p in 1 2 4 8; do
        python3 final_experiment.py --genes BRCA1 --limit 600 --shuffles 5 --workers "$p" --output "runs/local-scale-$r-$p"
    done
done
