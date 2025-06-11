#!/bin/bash
#SBATCH --job-name=blast_array
#SBATCH --partition=agap_long
#SBATCH --cpus-per-task=1
#SBATCH --array=0-79
#SBATCH --output=logs/blast_%A_%a.out
#SBATCH --error=logs/blast_%A_%a.err

module purge
module load ncbi-blast/2.12.0+

FASTA_LIST_FILE=$1
DB_NAME=$2
OUTPUT_FILE=$3

# Liste des fichiers
FILE=$(sed -n "$((SLURM_ARRAY_TASK_ID + 1))p" "$FASTA_LIST_FILE")
echo "Processing file: $FILE"

blastn -query "$FILE" \
  -db "$DB_NAME" \
  -out "$OUTPUT_FILE" -outfmt "6 qseqid qlen sseqid slen pident length mismatch gapopen gaps qstart qend sstart send evalue bitscore" \
  -num_threads "$SLURM_CPUS_PER_TASK" \
  -max_hsps 5 -evalue "1e-6"
