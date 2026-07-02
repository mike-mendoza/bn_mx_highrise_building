#!/bin/bash
#SBATCH --job-name=notify_wave
#SBATCH --partition=compute
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=100M
#SBATCH --time=00:05:00
#SBATCH --output=logs/notify_%j.out
#SBATCH --error=logs/notify_%j.err
#SBATCH --account=research-ceg-he
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=mikemachuki@gmail.com

echo "Wave finished at $(date)"