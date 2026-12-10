#!/bin/bash

# Function to display usage
usage() {
    echo "Usage: $0 <filename> [-d|--directory <output_directory>]"
    exit 1
}

# Parse command line arguments
FILENAME=""
OUTPUT_DIR=""

while [[ $# -gt 0 ]]; do
    case $1 in
        -d|--directory)
            OUTPUT_DIR="$2"
            shift 2
            ;;
        *)
            FILENAME="$1"
            shift
            ;;
    esac
done

# Check if filename is provided
if [ -z "$FILENAME" ]; then
    usage
fi

# Set default output directory if not provided
if [ -z "$OUTPUT_DIR" ]; then
    OUTPUT_DIR="${FILENAME%.*}_fas"
fi

# Create output directory
mkdir -p "$OUTPUT_DIR"

# Read each line from the CSV and save as individual .fas file using the first column as filename
awk -F , '{print ">"$1"\n"$2}' "$FILENAME" | while read -r line1 && read -r line2; do
    # Extract filename from the first part of the header (removing the '>' character)
    file_name=$(echo "$line1" | sed 's/>//')".fa"
    
    # Save the lines to a file with the name from the first column in the specified directory
    echo -e "$line1\n$line2" > "$OUTPUT_DIR/$file_name"
    echo "Saved $OUTPUT_DIR/$file_name"
done

# Confirm completion
echo "All sequences have been saved as individual .fa files in $OUTPUT_DIR."
