#!/bin/bash

# Check if a filename is provided as an argument
if [ -z "$1" ]; then
  echo "Usage: $0 <filename>"
  exit 1
fi

# Read each line from the CSV and save as individual .fas file using the first column as filename
awk -F , '{print ">"$1"\n"$2}' "$1" | while read -r line1 && read -r line2; do
  # Extract filename from the first part of the header (removing the '>' character)
  file_name=$(echo "$line1" | sed 's/>//').fa
  
  # Save the lines to a file with the name from the first column
  echo -e "$line1\n$line2" > "$file_name"
  echo "Saved $file_name"
do

# Confirm completion
echo "All sequences have been saved as individual .fa files."
