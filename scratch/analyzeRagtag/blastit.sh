#!/bin/bash
#SBATCH --job-name=blastit
#SBATCH --output=blastit.out
#SBATCH --error=blastit.err

RESULTS_FOLDER=/lustre/USER/genom-asm-4-pg-haploid/results
SEARCH_FOLDER=/02_final_assembly/hap/ragtag_scafold/sorted/Unknown

for folder in "$RESULTS_FOLDER"/*; do
    pop_name="$(basename "$folder")"
    echo "#Processing folder: $pop_name"

    for sample_path in "$folder$SEARCH_FOLDER"/*; do # Renamed 'sample' to 'sample_path' for clarity
        sample_name="$(basename "$sample_path")"
        # Construct a unique output filename
        # Example: blast_results_PopName_SampleName.tsv
        output_file="${pop_name}_${sample_name%.gz}.tsv" # Remove .gz extension if present

        # Run the python script with the unique output file name
        pixi run python blastit.py "$sample_path" --output "$output_file"

        echo "##BLAST completed for: $sample_name. Results in: $output_file"
    done

    echo "#BLAST completed for: $pop_name"
    echo ""
done