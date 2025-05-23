#!/bin/bash
#SBATCH --job-name=sortRagtag
#SBATCH --output=sortRagtag.out
#SBATCH --error=sortRagtag.err

RESULTS_FOLDER=/lustre/USER/genom-asm-4-pg-haploid/results
SCAFOLD_FOLDER=/02_final_assembly/hap/ragtag_scafold


for folder in "$RESULTS_FOLDER"/*; do
    echo "Processing folder: $folder"
    # Extraire uniquement le nom du dossier sans le chemin
    folder_name="$(basename "$folder")"

    # Extraire la partie avant le premier "_"
    sample_name="${folder_name%%_*}"

    fasta_file="$folder$SCAFOLD_FOLDER/$sample_name"_scafold_hap.fasta.gz

    gunzip "$fasta_file"
    if [ $? -ne 0 ]; then
        echo "Failed to unzip $fasta_file"
        exit 1
    fi

    ~/RagatagSorter "$folder$SCAFOLD_FOLDER" < "$folder"/02_final_assembly/hap/ragtag_scafold/"$sample_name"_scafold_hap.fasta
    if [ $? -ne 0 ]; then
        echo "Failed to sort $folder$SCAFOLD_FOLDER"
        exit 1
    fi

    gzip "$folder"/02_final_assembly/hap/ragtag_scafold/"$sample_name"_scafold_hap.fasta
    if [ $? -ne 0 ]; then
        echo "Failed to gzip $folder$SCAFOLD_FOLDER"
        exit 1
    fi

    echo "Sorted and compressed: $folder"
done


# gunzip ESP099_scafold_hap.fasta.gz && cat ESP099_scafold_hap.fasta | ~/RagatagSorter && gzip ESP099_scafold_hap.fasta