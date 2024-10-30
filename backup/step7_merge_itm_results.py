import os
import subprocess
import pandas as pd

def print_colorful_message(message, color):
    """
    Print a colorful message to the console.

    Args:
        message (str): The message to be printed.
        color (str): The color code to be applied. 
                     'red', 'green', 'yellow', 'blue', 'magenta', 'cyan', 'white'
    """
    colors = {
        'red': '\033[91m',
        'green': '\033[92m',
        'yellow': '\033[93m',
        'blue': '\033[94m',
        'magenta': '\033[95m',
        'cyan': '\033[96m',
        'white': '\033[97m',
    }
    end_color = '\033[0m'
    if color not in colors:
        print("Invalid color. Please choose from 'red', 'green', 'yellow', 'blue', 'magenta', 'cyan', 'white'.")
        return
    colored_message = f"{colors[color]}{message}{end_color}"
    print(colored_message)


def step7_merge_itm_results(path7_ku2, path9_mpa, itm_path, mpa_suffix=".kraken.mpa.std.txt", report_suffix="kraken.report.txt", output_file="1-combine_mpa_std.txt"):
    """
    Merge data to OTU and MPA formats.

    This function combines Kraken2 MPA outputs, sorts and removes duplicates from sample IDs, and generates
    OTU tables at different taxonomic levels.

    Args:
        path7_ku2 (str): Path to Kraken2 outputs for report.
        path9_mpa (str): Path to OTU and MPA output.
        itm_path (str): Path to ITMfinder.
        mpa_suffix (str): Suffix for MPA files. Default is '.kraken.mpa.std.txt'.
        report_suffix (str): Suffix for report files. Default is 'kraken.report.txt'.
        output_file (str): Name of the output file. Default is '1-combine_mpa_std.txt'.
    """
    # Create output directories if they do not exist
    os.makedirs(path9_mpa, exist_ok=True)

    print("   ")
    print_colorful_message("#########################################################", "blue")
    print_colorful_message(" ITMfinder: Identifing Intratumoral Microbiome pipeline ", "cyan")
    print_colorful_message(" If you encounter any issues, please report them at ", "cyan")
    print_colorful_message(" https://github.com/LiaoWJLab/ITMfinder/issues ", "cyan")
    print_colorful_message("#########################################################", "blue")
    print(" Author: Dongqiang Zeng, Qianqian Mao ")
    print(" Email: interlaken@smu.edu.cn ")
    print_colorful_message("#########################################################", "blue")
    print("   ")

    # Combine standard MPA files
    mpa_std_files = [file for file in os.listdir(path7_ku2) if file.lower().endswith(mpa_suffix) and os.path.getsize(os.path.join(path7_ku2, file)) > 0]
    if mpa_std_files:
        subprocess.run(["python", os.path.join(itm_path, "itm_helper", "combine_mpa.py"), "-i"] + [os.path.join(path7_ku2, file) for file in mpa_std_files] +
                       ["-o", os.path.join(path9_mpa, output_file)])

        # Update column names
        update_mpa_column_names(os.path.join(path9_mpa, output_file), mpa_std_files, mpa_suffix)


    # Process sample IDs
    sample_ids = [file.replace(f"{mpa_suffix}", "") for file in mpa_std_files]

    # Generate OTU tables
    levels = ["p", "f", "g", "s"]
    for level in levels:
        empty_files = check_empty_files(path7_ku2)
        if empty_files:
            print_colorful_message(f"Warning: The following files are empty and will be deleted: {empty_files}", "yellow")
            for empty_file in empty_files:
                os.remove(empty_file)
        subprocess.run(["python3", os.path.join(itm_path, "itm_helper", "kraken2otu.py"), "--extension", report_suffix, "--inputfolder", path7_ku2, "--level", level, "--outdir", path9_mpa], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)

def update_mpa_column_names(file_path, mpa_files, mpa_suffix):
    """
    Update column names in MPA files with sample IDs.

    Args:
        file_path (str): Path to the MPA file.
        mpa_files (list): List of MPA files used for column names.
        mpa_suffix (str): Suffix for MPA files.
    """
    # Read the MPA file
    df = pd.read_csv(file_path, sep='\t')

    # Update column names
    sample_ids = [file.replace(f"{mpa_suffix}", "") for file in mpa_files]
    updated_column_names = ["TaxonID"] + sample_ids

    # Check if the number of new columns matches the number of existing columns
    if len(updated_column_names) != len(df.columns):
        print("Number of new columns does not match the number of existing columns.")
        return

    # Write updated column names back to the file
    df.columns = updated_column_names
    df.to_csv(file_path, sep='\t', index=False)
    # Print the head of the dataframe
    print(df.head())

def check_empty_files(path):
    """
    Check for empty files with the suffix 'kraken.report.txt' in a directory.

    Args:
        path (str): Path to the directory.

    Returns:
        List of empty files.
    """
    empty_files = []
    for file in os.listdir(path):
        file_path = os.path.join(path, file)
        if file.endswith("kraken.report.txt") and os.path.getsize(file_path) == 0:
            print(f">>>== Empty file found: {file_path}. This file will be deleted.")
            empty_files.append(file_path)
    return empty_files

if __name__ == "__main__":
    import argparse
    
    parser = argparse.ArgumentParser(description="Step 7: Merge data to OTU and MPA formats")
    parser.add_argument("--path7_ku2", type=str, help="Path to Kraken2 outputs for report")
    parser.add_argument("--path9_mpa", type=str, help="Path to merged OTU and MPA data")
    parser.add_argument("--itm_path", type=str, help="Path to ITMfinder")
    parser.add_argument("--mpa_suffix", type=str, default=".kraken.mpa.std.txt", help="Suffix for MPA files. Default is '.kraken.mpa.std.txt'.")
    parser.add_argument("--report_suffix", type=str, default="kraken.report.txt", help="Suffix for report files. Default is 'kraken.report.txt'.")
    parser.add_argument("--output_file", type=str, default="1-combine_mpa_std.txt", help="Name of the output file. Default is '1-combine_mpa_std.txt'.")
    args = parser.parse_args()

    step7_merge_itm_results(args.path7_ku2, args.path9_mpa, args.itm_path, args.mpa_suffix, args.report_suffix, args.output_file)
