#!/bin/bash
#SBATCH --job-name=plot_results
#SBATCH --partition=agap_short
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=5G
#SBATCH --error=plot_results-%j.err

module purge
module load bioinfo-cirad
module load snakemake/8.4.11-conda
module load python/3.12.0
python3.12 -m pip install seaborn matplotlib tqdm
python3.12 plotresults.py