import os
import pandas as pd
import argparse
import gzip

def merge_abundance_files(path, project, path_out):
    """
    Merge abundance.tsv files from all folders in the given path and generate two merged files based on the project name.

    Args:
        path (str): Path containing all sample folders.
        project (str): Project name used to generate output file names.
        path_out (str): Path for the output files.

    Outputs:
        Generates two files:
        - project_est_count.tsv: Merged est_counts data.
        - project_tpm.tsv: Merged tpm data.
    """

    # Check if path exists
    if not os.path.exists(path):
        print("Error: The specified path does not exist.")
        return

    # Check if path is a directory
    if not os.path.isdir(path):
        print("Error: The specified path is not a directory.")
        return

    # Get all folders in the current path
    folders = [f for f in os.listdir(path) if os.path.isdir(os.path.join(path, f))]

    # Create empty DataFrames to store merged data
    merged_est_counts = pd.DataFrame(columns=['target_id'])
    merged_tpm = pd.DataFrame(columns=['target_id'])

    # Iterate over each folder
    for folder in folders:
        print(f"Merging folder: {folder}")  # Print the current folder being merged
        # Construct the file path
        file_path = os.path.join(path, folder, 'abundance.tsv')

        # Check if the file exists
        if os.path.exists(file_path):
            # Read the file
            data = pd.read_csv(file_path, sep='\t')

            # Print the head of the data
            print(data.head())

            # Check if 'target_id' column exists in the data
            if 'target_id' not in data.columns:
                print(f"Warning: 'target_id' column not found in abundance.tsv file in folder {folder}. Skipping.")
                continue

            # Extract the required columns
            est_counts = data[['target_id', 'est_counts']].rename(columns={'est_counts': folder})
            tpm = data[['target_id', 'tpm']].rename(columns={'tpm': folder})

            # Merge the data into the respective DataFrames
            merged_est_counts = pd.merge(merged_est_counts, est_counts, on='target_id', how='outer')
            merged_tpm = pd.merge(merged_tpm, tpm, on='target_id', how='outer')

    # Construct the output file paths
    est_count_out_path = os.path.join(path_out, f'{project}_est_count.tsv')
    tpm_out_path = os.path.join(path_out, f'{project}_tpm.tsv')

    # Write the merged data to files
    merged_est_counts.to_csv(est_count_out_path, sep='\t', index=False)
    merged_tpm.to_csv(tpm_out_path, sep='\t', index=False)

    # Compress the output files to gz format
    with open(est_count_out_path, 'rb') as f_in, gzip.open(est_count_out_path + '.gz', 'wb') as f_out:
        shutil.copyfileobj(f_in, f_out)
    with open(tpm_out_path, 'rb') as f_in, gzip.open(tpm_out_path + '.gz', 'wb') as f_out:
        shutil.copyfileobj(f_in, f_out)

    print(">>>== Merge completed!")  # Print merge completion message

def parse_arguments_and_run():
    """
    Parse command line arguments and call the main function.
    """
    parser = argparse.ArgumentParser(description="Merge abundance files.")
    parser.add_argument("--path", type=str, help="Path containing all sample folders.")
    parser.add_argument("--project", type=str, help="Project name for output file.")
    parser.add_argument("--path_out", type=str, help="Output directory for merged files.")
    args = parser.parse_args()

    # Call the main function
    merge_abundance_files(args.path, args.project, args.path_out)

if __name__ == "__main__":
    parse_arguments_and_run()
