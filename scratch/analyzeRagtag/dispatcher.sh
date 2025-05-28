#!/bin/bash
#SBATCH --job-name=launch_sortRagtag_jobs
#SBATCH --output=launch_sortRagtag.out
#SBATCH --error=launch_sortRagtag.err
#SBATCH --partition=agap_long
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G # Peu de RAM nécessaire pour le lanceur

# --- Slurm specific environment setup ---
set -e
set -u

# --- Configuration Variables ---
RESULTS_FOLDER=/lustre/USER/genom-asm-4-pg-haploid/results
WORKER_SCRIPT="/lustre/USER/analyzeRagtag/splitragtag.sh" # Adaptez ce chemin

mkdir -p "logs" # Ensure logs directory exists

echo "Starting job submission for each folder in: $RESULTS_FOLDER"

# Loop through result folders
for folder in "$RESULTS_FOLDER"/*; do
    # Check if 'folder' is a directory
    if [ ! -d "$folder" ]; then
        echo "Skipping non-directory item: $folder"
        continue
    fi

    folder_name="$(basename "$folder")"
    echo "Submitting job for folder: $folder_name ($folder)"

    # Submit the worker script for each folder
    # Pass the full path to the folder as an argument
    sbatch "$WORKER_SCRIPT" "$folder"

    echo "Job submitted for: $folder_name"
done

echo "All jobs submitted!"