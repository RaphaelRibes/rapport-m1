#!/bin/bash

OVERWRITE=false
while getopts "o" flag; do
  case "$flag" in
    o) OVERWRITE=true ;;
    *) echo "Usage: $0 [-o]" ; exit 1 ;;
  esac
done

# For each folders in /lustre/USER/GenomAsm4pg/results
for folder in /storage/replicated/cirad/projects/project/study/01_raw_data/01_preliminary_data/RAW_FASTQS/*; do
    # Check if the folder is a directory
    if [ -d "$folder" ]; then
        # Extract the base name of the folder
        base_name=$(basename "$folder")

        # If the name is stats, skip it
        if [ "$base_name" == "stats" ]; then
            echo "Skipping folder: $base_name"
            continue
        fi

        # Clear analysis folder if it exists
        if [ -d "$folder/analysis" ]; then
            echo "Clearing existing analysis folder for $base_name"
            rm -rf "$folder/analysis"
        fi

        # Create a new directory for the analysis results
        mkdir -p "$folder/analysis"

        # Run the analysis script with the folder as an argument
        echo "Running analysis for $base_name"

        sbatch --job-name="analyzeFASTQ_$base_name" \
            --output="$folder/analysis/${base_name}_analysis.log" \
            --error="$folder/analysis/${base_name}_analysis.err" \
            --cpus-per-task=20 \
            --mem=100G \
            --job-name="$base_name" \
            /lustre/USER/analyzeFASTQ/analyzeFASTQ.sh "$folder" "$OVERWRITE"
    fi
done