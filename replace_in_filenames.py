import os
import argparse

def replace_in_filenames(path='.', pattern='.sra', replacement='_sra', suffix='.fastq.gz'):
    """
    Replace the specified pattern in filenames with the replacement string.

    Args:
    path (str): The path to the directory containing the files. Default is the current directory.
    pattern (str): The pattern to be replaced in filenames. Default is '.sra'.
    replacement (str): The string to replace the pattern with. Default is '_sra'.
    suffix (str): The suffix of the filenames. Default is '.fastq.gz'.
    """
    # Get all filenames in the specified directory
    files = os.listdir(path)
    
    for file in files:
        # If the filename contains the specified pattern and ends with the specified suffix
        if pattern in file and file.endswith(suffix):
            # Replace the pattern with the replacement string
            new_filename = file.replace(pattern, replacement)
            # Construct the full paths of the old and new filenames
            old_path = os.path.join(path, file)
            new_path = os.path.join(path, new_filename)
            # Rename the file
            os.rename(old_path, new_path)
            print(f"Renamed {file} to {new_filename}")

if __name__ == "__main__":
    # Set up argparse for handling command line arguments
    parser = argparse.ArgumentParser(description="Replace specified pattern in filenames with replacement string.")
    parser.add_argument("--path", type=str, default=".", help="Path to the directory containing the files. Default is the current directory.")
    parser.add_argument("--pattern", type=str, default=".sra", help="Pattern to be replaced in filenames. Default is '.sra'.")
    parser.add_argument("--replacement", type=str, default="_sra", help="String to replace the pattern with. Default is '_sra'.")
    parser.add_argument("--suffix", type=str, default=".fastq.gz", help="Suffix of the filenames. Default is '.fastq.gz'.")
    
    # Parse the command line arguments
    args = parser.parse_args()

    # Call the function with the provided arguments
    replace_in_filenames(args.path, args.pattern, args.replacement, args.suffix)
