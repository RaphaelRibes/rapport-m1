#!/bin/bash
#SBATCH --job-name=plot_results
#SBATCH --partition=agap_short
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=5G
#SBATCH --error=plot_results-%j.err

pixi run python plotresults.py