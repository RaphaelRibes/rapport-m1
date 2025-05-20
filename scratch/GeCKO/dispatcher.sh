#!/bin/bash

# -i: input directory
# -c: data cleaning
# -m: read mapping
# -v: variant calling
# -f: variant filtering
# -j: number of jobs

SOURCE_DIR="/storage/replicated/cirad/projects/project/study/01_raw_data/01_preliminary_data/RAW_FASTQS"
dirname=""
data_cleaning=false
read_mapping=false
variant_calling=false
variant_filtering=false
jobs=100

while getopts "i:cmvfj:" opt; do
  case $opt in
    i) dirname="$OPTARG" ;;
    c) data_cleaning=true ;;
    m) read_mapping=true ;;
    v) variant_calling=true ;;
    f) variant_filtering=true ;;
    j) jobs="$OPTARG" ;;
    *) echo "Usage: $0 [-i input_dir] [-c] [-m] [-v] [-f] [-j jobs]"
       exit 1 ;;
  esac
done

input_dir="$SOURCE_DIR/$dirname"

if [ "$data_cleaning" = "true" ]; then
  echo "Running variant calling..."
  # Change the dir of DEMULT_DIR in .config/DATA_CLEANING/config.yml to the input directory
  sed -i "s|DEMULT_DIR: .*|DEMULT_DIR: $input_dir|" .config/DATA_CLEANING/config.yml
  cd .config/DATA_CLEANING/ && ./makeadapters.sh "$input_dir" && cd ../..
  ./runGeCKO.sh --workflow DataCleaning --config-file .config/DATA_CLEANING/config.yml --cluster-profile .config/DATA_CLEANING/SLURM/ --jobs $jobs
fi

assembly_dir=/storage/simple/users/USER/replicated/asm4pg-hap/results/"$dirname"_results/02_final_assembly/hap
reference="$dirname"_final_hap.fasta.gz

if [ "$read_mapping" = "true" ]; then
  echo "Running read mapping..."
  # Change the dir of DEMULT_DIR in .config/READ_MAPPING/config.yml to the input directory
  sed -i "s|REFERENCE: .*|REFERENCE: $assembly_dir/$reference|" .config/READ_MAPPING/config.yml
  ./runGeCKO.sh --workflow ReadMapping --config-file .config/READ_MAPPING/config.yml --cluster-profile .config/READ_MAPPING/SLURM/ --jobs $jobs
fi