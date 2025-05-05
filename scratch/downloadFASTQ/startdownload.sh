#!/bin/bash
#SBATCH --job-name=fastq_download
#SBATCH --output=fastq_download.out
#SBATCH --error=fastq_download.err

module load bioinfo-cirad
module load python/3.9.13
python3.9 -m venv .venv
echo "Virtual environment created."
source .venv/bin/activate
pip install pandas
echo "Dependencies installed."

# Set the skip_if_exists variable
skip_if_exists="y" # Or "n"

# Create directories if they don't exist
mkdir -p fastq
mkdir -p fastq/stats
mkdir -p fastq/temp

# Define the Python script path
python_script="downloadfastq.py" # Change this to the actual name of your Python script

# Function to handle errors and exit
handle_error() {
  echo "An error occurred. Exiting."
  exit 1
}

# Run the Python script and check for errors
python "$python_script" "$skip_if_exists" || handle_error

# delete the temp folder
rm -r fastq/temp

echo "Fastq download and processing complete."

rm -rf .venv
