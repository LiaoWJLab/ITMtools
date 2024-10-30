import os
import sys
import argparse

def rename_files(path, patterns, sufix=".fastq.gz"):
    """
    Rename files in the specified directory by removing the specified patterns from the filename.

    Args:
        path (str): The directory containing the files to be renamed.
        patterns (list): A list of patterns to be removed from the filenames.
        sufix (str): The suffix used to identify files. Default is '.fastq.gz'.
    """
    # Get all files in the specified directory
    files = os.listdir(path)
    
    # Iterate over the files in the directory
    for file in files:
        if file.endswith(sufix):
            new_filename = file
            # Remove specified patterns from the filename
            for pattern in patterns:
                new_filename = new_filename.replace(pattern, "")
            
            # Build the full file paths
            old_filepath = os.path.join(path, file)
            new_filepath = os.path.join(path, new_filename)
            
            # Rename the file
            os.rename(old_filepath, new_filepath)
            
            print(f"Renamed: {file} -> {new_filename}")

if __name__ == "__main__":
    # Create an argument parser
    parser = argparse.ArgumentParser(description="Rename files by removing specified patterns from the filename.")
    parser.add_argument("--path", type=str, help="The directory containing the files to be renamed.")
    parser.add_argument("--patterns", nargs="+", type=str, help="A list of patterns to be removed from the filenames.")
    parser.add_argument("--sufix", type=str, default=".fastq.gz", help="The suffix used to identify files. Default is '.fastq.gz'")
    args = parser.parse_args()
    
    # Call the function to rename files
    rename_files(args.path, args.patterns, args.sufix)
