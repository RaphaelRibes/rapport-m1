import gzip
from Bio import SeqIO
import argparse
from Bio.Blast import NCBIWWW
from Bio.Blast import NCBIXML
import csv  # Import the csv module
import time # Import time for adding delays

# Set up argument parser for file path and output CSV name
parser = argparse.ArgumentParser(
    description="Process a gzipped FASTA file, perform BLAST, and export results to a tab-separated CSV file (blastn -outfmt 6 like)."
)
parser.add_argument("file", type=str, help="Path to the gzipped FASTA file.")
parser.add_argument(
    "--output",
    type=str,
    default="blast_results.csv",
    help="Output CSV file name (default: blast_results.csv). The format will be tab-separated.",
)
args = parser.parse_args()
file_path = args.file
output_csv_file = args.output

# Read sequences from the gzipped FASTA file
seq_records = []
try:
    with gzip.open(file_path, "rt") as handle:
        for record in SeqIO.parse(handle, "fasta"):
            seq_records.append(record)
except Exception as e:
    print(f"Error reading gzipped FASTA file '{file_path}': {e}")
    exit()

# Check if any sequences were found
if not seq_records:
    print(f"Error: No sequences found in the file '{file_path}'. Exiting.")
    exit()

# ---
## Perform BLAST for each sequence and write results
# ---

print(
    f"Submitting BLASTN search against 'nr' database (core nucleotide) for {len(seq_records)} sequence(s)... "
    "Optimizing for somewhat dissimilar sequences with max 50 target sequences per query. This may take some time."
)

with open(output_csv_file, "w", newline="") as csvfile:
    # Use tab as the delimiter to mimic blastn -outfmt 6
    csv_writer = csv.writer(csvfile, delimiter='\t')

    # Define the header row for the CSV, matching blastn -outfmt 6 fields
    header = [
        "qseqid",  # Query sequence ID
        "sseqid",  # Subject sequence ID (accession)
        "pident",  # Percentage of identical matches
        "length",  # Alignment length
        "mismatch",  # Number of mismatches
        "gapopen",  # Number of gap openings
        "qstart",  # Start of alignment in query
        "qend",  # End of alignment in query
        "sstart",  # Start of alignment in subject
        "send",  # End of alignment in subject
        "evalue",  # Expect value
        "bitscore"  # Bit score
    ]
    csv_writer.writerow(header)

    total_matches_written = 0

    for i, record in enumerate(seq_records):
        query_id = record.id # Use the actual sequence ID from the FASTA record
        query_sequence = str(record.seq)

        print(f"\nProcessing query {i + 1}/{len(seq_records)}: {query_id}")

        if not query_sequence:
            print(f"Warning: Query sequence '{query_id}' is empty. Skipping BLAST for this sequence.")
            continue

        try:
            # Perform the BLAST search for the individual sequence
            result_handle = NCBIWWW.qblast(
                "blastn",
                "nr",  # Database to 'nr' for core nucleotide
                query_sequence,
                expect=1e-3,  # Adjusted E-value for "somewhat dissimilar" results
                hitlist_size=50,  # Set max target sequences to 50
            )

            # Parse BLAST results
            blast_record = NCBIXML.read(result_handle)
            result_handle.close() # Close the handle after reading

        except Exception as e:
            print(f"An error occurred during BLAST submission or parsing for query '{query_id}': {e}")
            print("Skipping this query. Please check internet connection or sequence data if this persists.")
            continue

        # Iterate through alignments and High-scoring Segment Pairs (HSPs)
        # The hitlist_size parameter already limits the number of alignments
        for alignment in blast_record.alignments:
            for hsp in alignment.hsps:
                # Calculate percentage identity
                pident = (hsp.identities / hsp.align_length) * 100 if hsp.align_length > 0 else 0.0

                # Calculate mismatches
                mismatch = hsp.align_length - hsp.identities - hsp.gaps

                # Prepare the row data
                row_data = [
                    query_id,
                    alignment.accession,
                    f"{pident:.2f}",
                    hsp.align_length,
                    mismatch,
                    hsp.gaps,
                    hsp.query_start,
                    hsp.query_end,
                    hsp.sbjct_start,
                    hsp.sbjct_end,
                    hsp.expect,
                    hsp.bits
                ]
                csv_writer.writerow(row_data)
                total_matches_written += 1

        # NCBI guidelines recommend adding a delay between queries to avoid overwhelming their servers
        time.sleep(1) # Sleep for 1 second between each query

print(f"\nBLAST process completed. Results successfully exported to '{output_csv_file}' with {total_matches_written} total matches.")