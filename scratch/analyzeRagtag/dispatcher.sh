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

# --- Process Command Line Arguments ---
force_blast_option="" # This will store the --force-blast flag if provided

# Parse arguments for the dispatcher itself
while [[ "$#" -gt 0 ]]; do
    case "$1" in
        --force-blast|-f)
            force_blast_option="--force-blast" # Store the flag to pass to worker
            echo "Force BLAST option enabled. Worker scripts will re-run all steps."
            shift # consume argument
            ;;
        *) # Unrecognized argument, typically an error for a dispatcher unless it's for something else
            echo "Warning: Unrecognized argument '$1'. Ignoring."
            shift # consume argument
            ;;
    esac
done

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
    if [ "$folder_name" == "F20043_results" ]; then
        continue
    fi
    echo "Submitting job for folder: $folder_name ($folder)"

    # Submit the worker script for each folder
    # Pass the full path to the folder AND the --force-blast option if it was set
    sbatch "$WORKER_SCRIPT" "$force_blast_option" "$folder" \
        --job-name="ART_$folder_name"

    echo "Job submitted for: $folder_name"
done

echo "All jobs submitted!"

# Wait for all jobs to finish
echo "Waiting for all jobs to finish..."
while squeue -u "$USER" | grep -q "ART_"; do
    echo "Waiting for all jobs to finish..."
    sleep 3600
done

pixi run python /lustre/USER/analyzeRagtag/global_plot.py
echo "All jobs completed. Global plot generated."
