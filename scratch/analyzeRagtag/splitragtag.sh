#!/bin/bash
#SBATCH --job-name=sortRagtag_worker
#SBATCH --output=logs/%x_%j.out # Redirige la sortie standard vers le dossier logs
#SBATCH --error=logs/%x_%j.err # Redirige les erreurs vers le dossier logs
#SBATCH --partition=agap_bigmem
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=20
#SBATCH --mem=200G

# --- Slurm specific environment setup ---
set -e
set -u

# --- Process Command Line Arguments ---
force_blast=false # Default to false

# Get the folder path from the first argument initially
folder=""

# Parse arguments
while [[ "$#" -gt 0 ]]; do
    case "$1" in
        --force-blast|-f)
            force_blast=true
            echo "Force BLAST option enabled. All steps will be re-run."
            shift # consume argument
            ;;
        *) # Positional argument (folder path)
            if [ -z "$folder" ]; then
                folder="$1"
            else
                echo "Error: Too many arguments. Only one folder path is expected."
                exit 1
            fi
            shift # consume argument
            ;;
    esac
done

# If no folder argument is provided, exit with an error
if [ -z "$folder" ]; then
    echo "Error: No folder path provided."
    echo "Usage: $0 [--force-blast|-f] <folder_path>"
    exit 1
fi

# --- Configuration Variables ---
RELATIVE_SCAFOLD_PATH=/02_final_assembly/hap/ragtag_scafold

# --- Load necessary modules ---
module purge
module load ncbi-blast/2.6.0+-bin
echo "BLAST module loaded successfully."

echo "----------------------------------------------------"
echo "Processing directory: $folder"

# Extract only the directory name (e.g., 'sample_A')
folder_name="$(basename "$folder")"

# Extract the part before the first "_" (e.g., 'ESP099' from 'ESP099_assembly')
sample_name="${folder_name%%_*}"

# Define common paths for this iteration
CURRENT_SCAFOLD_DIR="${folder}${RELATIVE_SCAFOLD_PATH}"
SORTED_FILES_DIR="${CURRENT_SCAFOLD_DIR}/sorted"

# Define the BLAST results file path early
BLAST_RESULTS_FILE="${SORTED_FILES_DIR}/${sample_name}_blast_results.tsv"

# --- Conditional Execution for BLAST Steps ---
# A flag to control whether to run the BLAST steps
run_blast_steps=true

# If force_blast is true, we always run the steps.
# Otherwise, check if the BLAST results file exists.
if [ "$force_blast" = true ]; then
    echo "Force BLAST option enabled. Re-running all steps including BLAST."
    run_blast_steps=true # Explicitly set to true to ensure re-run
elif [ -f "$BLAST_RESULTS_FILE" ]; then
    echo "BLAST results file already exists: $BLAST_RESULTS_FILE"
    echo "Skipping RagtagSorter, BLAST DB creation, and BLASTN."
    run_blast_steps=false # Set the flag to false if file exists and no force option
fi

if "$run_blast_steps"; then
    # If the directory exists, remove it to ensure a fresh start
    if [ -d "$SORTED_FILES_DIR" ]; then
        echo "Removing existing sorted directory: $SORTED_FILES_DIR"
        rm -rf "$SORTED_FILES_DIR"
    fi
    # Create the sorted directory
    mkdir -p "$SORTED_FILES_DIR"

    INPUT_GENOME_GZ="${CURRENT_SCAFOLD_DIR}/${sample_name}_scafold_hap.fasta.gz"
    SORTED_REFERENCE_FA="${SORTED_FILES_DIR}/M.truncatula.fa"
    SORTED_UNKNOWN_FA="${SORTED_FILES_DIR}/Unknown.fa"


    # --- Step 1: Run RagatagSorter ---
    echo "Running RagatagSorter for: $INPUT_GENOME_GZ"
    ~/RagatagSorter "$INPUT_GENOME_GZ" "$CURRENT_SCAFOLD_DIR" -u -s
    echo "RagatagSorter completed for: $folder_name"

    # --- Step 2: Prepare and Make BLAST Database ---
    echo "Preparing BLAST database for reference: $SORTED_REFERENCE_FA"

    DB_BASE_NAME="${SORTED_FILES_DIR}/M.truncatula"

    echo "Creating BLAST database: $DB_BASE_NAME from $SORTED_REFERENCE_FA"
    makeblastdb -in "$SORTED_REFERENCE_FA" -dbtype nucl -out "$DB_BASE_NAME" -title "${folder_name} reference genome" -parse_seqids
    echo "BLAST database created successfully for: $folder_name"

    # --- Step 3: Run BLASTN ---
    echo "Starting BLAST for query: $SORTED_UNKNOWN_FA against DB: $DB_BASE_NAME"

    blastn -query "$SORTED_UNKNOWN_FA" -db "$DB_BASE_NAME" -out "$BLAST_RESULTS_FILE" -num_threads "$SLURM_CPUS_PER_TASK" -max_target_seqs 20 -outfmt "6 qseqid qlen sseqid slen pident length mismatch gapopen gaps qstart qend sstart send evalue bitscore"
    echo "BLAST completed successfully. Results saved to: $BLAST_RESULTS_FILE"
fi

# --- Step 4: Analyze BLAST Results ---
echo "Analyzing BLAST results for: $BLAST_RESULTS_FILE"
pixi run python analyzeBlast.py --name "$BLAST_RESULTS_FILE"
echo "BLAST results analysis completed for: $folder_name"

echo "Finished processing directory: $folder"
echo "----------------------------------------------------"