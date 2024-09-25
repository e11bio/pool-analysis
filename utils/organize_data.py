import os
import shutil
import argparse

"""
This script reorganizes files from one folder structure to another.
It assumes the source directory has a specific format where each subdirectory is named <id>_<datatype>.
The script then moves the files to a new location based on the <id> and <datatype> information. This facilitates processing each dataset separately using different fasta files and keeping information organized.

Usage:
python organize_data.py <source_dir> <destination_dir>

The input directory structure should look like this (this is the default output from the Plasmidsaurus sequencing):
<source_dir>/
    <id1>/
        <id1_datatype1>/
            <id1_datatype1_file1>
            <id1_datatype1_file2>
        <id1_datatype2>/
            <id1_datatype2_file1>

The output directory structure will look like this:
<destination_dir>/
    <id1>/
        <id1_datatype1>/
            <id1_datatype1_file1>
            <id1_datatype1_file2>
        <id1_datatype2>/
            <id1_datatype2_file1>
            
            
"""

def reorganize_files(source_dir, destination_dir):
    # Traverse the source directory
    for root, dirs, files in os.walk(source_dir):
        for file in files:
            # Split the root path to get the id and datatype information
            path_parts = root.split(os.sep)
            
            # Make sure we are at the level where <id>/<id_datatype> is available
            if len(path_parts) >= 2:
                id_ = path_parts[-2]  # Extract <id>
                id_datatype = path_parts[-1]  # Extract <id>_<datatype>
                
                # Check if the folder has the correct <id>_<datatype> format
                if '_' in id_datatype:
                    # Separate id_ and datatype from <id>_<datatype>
                    id_split, datatype = id_datatype.split('_', 1)

                    # Ensure file matches the pattern <id>_<serially increasing #>.<file_ending>
                    if file.startswith(id_split):
                        # Extract <id> and <serial #> from file name
                        file_base, file_ext = os.path.splitext(file)

                        # Ensure the file name contains at least one underscore to split correctly
                        if '_' in file_base:
                            id_file, serial_number = file_base.split('_', 1)
                        else:
                            # Skip files that don't have the expected format
                            print(f"Skipping file {file}, doesn't match <id>_<serial>.<file_ext> format")
                            continue

                        # New path for the file
                        new_folder = os.path.join(destination_dir, f"{id_}_{serial_number}", datatype)
                        new_file_path = os.path.join(new_folder, f"{id_}_{serial_number}{file_ext}")

                        # Create new directories if they don't exist
                        os.makedirs(new_folder, exist_ok=True)

                        # Move the file to the new location
                        old_file_path = os.path.join(root, file)
                        shutil.move(old_file_path, new_file_path)
                        print(f"Moved {old_file_path} to {new_file_path}")
                else:
                    print(f"Skipping folder {root}, doesn't match <id>_<datatype> format")

if __name__ == '__main__':
    # Initialize argparse
    parser = argparse.ArgumentParser(description="Reorganize files from one folder structure to another.")
    
    # Add arguments
    parser.add_argument('source_dir', type=str, help="Source directory where the original files are located.")
    parser.add_argument('destination_dir', type=str, help="Destination directory where the files will be reorganized.")
    
    # Parse arguments
    args = parser.parse_args()
    
    print(args.source_dir, args.destination_dir)
    # Call the function with parsed arguments
    reorganize_files(args.source_dir, args.destination_dir)
