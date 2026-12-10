#!/bin/bash

# Check if a filename is provided as an argument
if [ -z "$1" ]; then
  echo "Usage: $0 <filename>"
  exit 1
fi

# Extract base name (without extension)
base_name=$(basename "$1" .csv)

# Use awk to process the input CSV file and generate the .fas file
awk -F , '{print ">"$1"\n"$2}' "$1" > "${base_name}.fas"

# Confirm completion
echo "Fasta file saved as ${base_name}.fas"
