#!/bin/bash
#SBATCH --job-name=sortRagtag_worker
#SBATCH --output=logs/%x_%j.out # Redirige la sortie standard vers le dossier logs
#SBATCH --error=logs/%x_%j.err # Redirige les erreurs vers le dossier logs
#SBATCH --partition=agap_long
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G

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
module load seqkit/2.8.1
echo "Modules loaded: ncbi-blast/2.6.0+-bin, seqkit/2.8.1"

echo "----------------------------------------------------"
echo "Processing directory: $folder"

# Extract only the directory name (e.g., 'sample_A')
folder_name="$(basename "$folder")"

# Extract the part before the first "_" (e.g., 'ESP099' from 'ESP099_assembly')
sample_name="${folder_name%%_*}"

# Define common paths for this iteration
TRUNCAT_NAME="M.truncatula.fa"
UNKNOWN_NAME="Unknown.fa"
CURRENT_SCAFOLD_DIR="${folder}${RELATIVE_SCAFOLD_PATH}"
SORTED_FILES_DIR="${CURRENT_SCAFOLD_DIR}/sorted"
INPUT_GENOME_GZ="${CURRENT_SCAFOLD_DIR}/${sample_name}_scafold_hap.fasta.gz"
SORTED_REFERENCE_FA="${SORTED_FILES_DIR}/${TRUNCAT_NAME}"
SORTED_UNKNOWN_FA="${SORTED_FILES_DIR}/${UNKNOWN_NAME}"
SPLITED_FILES_DIR="${SORTED_UNKNOWN_FA}.split"
UNKNOWN_FASTA_LIST=${SORTED_FILES_DIR}/fasta_list.txt
DB_BASE_NAME="${SORTED_FILES_DIR}/M.truncatula"
BLAST_RESULTS_DIR="${SORTED_FILES_DIR}/blast_results"
BLAST_RESULTS_FILE="${BLAST_RESULTS_DIR}/blast_results.tsv"

# --- Conditional Execution for BLAST Steps ---
# A flag to control whether to run the BLAST steps
run_blast_steps=true

# If force_blast is true, we always run the steps.
# Otherwise, check if the BLAST results directory exists.
if [ "$force_blast" = true ]; then
    echo "Force BLAST option enabled. Re-running all steps including BLAST."
    run_blast_steps=true # Explicitly set to true to ensure re-run
elif [ -d "$BLAST_RESULTS_DIR" ]; then
    echo "BLAST results directory already exists in: $BLAST_RESULTS_DIR"
    echo "Skipping RagtagSorter, BLAST DB creation, and BLASTN."
    run_blast_steps=false # Set the flag to false if directory exists and no force option
fi

if "$run_blast_steps"; then
    # --- Step 1: Run RagatagSorter ---
    echo "Running RagatagSorter for: $INPUT_GENOME_GZ"
    ~/RagatagSorter "$INPUT_GENOME_GZ" "$CURRENT_SCAFOLD_DIR" -u -s
    echo "RagatagSorter completed for: $folder_name"

    # --- Step 1.1: Split Unknown.fa.gz ---
    echo "Splitting Unknown.fa.gz"
    seqkit split -p 100 --quiet "$SORTED_UNKNOWN_FA"
    # Fait une liste des chemins des fichiers créés et les stocke dans un tableau .txt
    SPLITED_UNKNOWN_FILES=("${SPLITED_FILES_DIR}"/*.fa)
    printf "%s\n" "${SPLITED_UNKNOWN_FILES[@]}" > "$UNKNOWN_FASTA_LIST"

    # --- Step 2: Prepare and Make BLAST Database ---
    echo "Preparing BLAST database for reference: $SORTED_REFERENCE_FA"

    echo "Creating BLAST database: $DB_BASE_NAME from $SORTED_REFERENCE_FA"
    makeblastdb -in "$SORTED_REFERENCE_FA" -dbtype nucl -out "$DB_BASE_NAME" -title "${folder_name} reference genome" -parse_seqids
    echo "BLAST database created successfully for: $folder_name"

    # --- Step 3: Run BLASTN ---
    echo "Starting BLAST for query: $SORTED_UNKNOWN_FA against DB: $DB_BASE_NAME"
    mkdir -p "$BLAST_RESULTS_DIR" # This line will create the directory if run_blast_steps is true
    num_files=$(($(wc -l < "$UNKNOWN_FASTA_LIST") - 1))
    echo "Number of files to process: $num_files"
    sbatch --job-name="${sample_name}" \
        --partition=agap_long \
        --cpus-per-task=2 \
        --array=0-$num_files \
        --output=logs/blast_%A_%a.out \
        --error=logs/blast_%A_%a.err \
        blastit.sh "$UNKNOWN_FASTA_LIST" "$DB_BASE_NAME" "$BLAST_RESULTS_DIR"
    echo "BLASTN submitted for: $folder_name. Results will be saved to: $BLAST_RESULTS_DIR"
    # Wait for the BLAST job to complete
    while squeue -u "$USER" | grep -q "${sample_name}"; do
        echo "Waiting for BLAST job to complete..."
        # Show how many jobs are completed / running
        squeue -u "$USER" | grep -c "${sample_name}" | xargs echo "Current BLAST jobs running:"
        sleep 3600 # Wait for 1 hour before checking again
    done
    echo "BLAST completed successfully. Results saved to: $BLAST_RESULTS_DIR"
fi

# --- Step 4: Analyze BLAST Results ---
echo "Analyzing BLAST results for: $BLAST_RESULTS_DIR"
# Combine all the .tsv files into one if it does not already exist
if [ ! -f "$BLAST_RESULTS_FILE" ]; then
    echo "Combining BLAST results into: $BLAST_RESULTS_FILE"
    cat "${BLAST_RESULTS_DIR}"/*.tsv > "$BLAST_RESULTS_FILE"
else
    echo "BLAST results file already exists: $BLAST_RESULTS_FILE. Skipping combination."
fi

pixi run python analyzeBlast.py --name "$BLAST_RESULTS_FILE"
echo "BLAST results analysis completed for: $folder_name"

echo "Finished processing directory: $folder"
echo "----------------------------------------------------"