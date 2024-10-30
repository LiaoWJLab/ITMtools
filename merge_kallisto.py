import os
import pandas as pd
import argparse
from joblib import Parallel, delayed
import gzip
import shutil

def process_folder(folder_path, path):
    """
    Process the abundance.tsv file in a single folder.

    Args:
        folder_path (str): Full path to the folder.
        path (str): Base path for constructing full file paths.

    Returns:
        est_counts (DataFrame): est_counts data for the folder.
        tpm (DataFrame): tpm data for the folder.
    """
    folder = os.path.basename(folder_path)
    file_path = os.path.join(folder_path, 'abundance.tsv')

    est_counts, tpm = pd.DataFrame(), pd.DataFrame()

    if os.path.exists(file_path):
        data = pd.read_csv(file_path, sep='\t')
        if 'target_id' not in data.columns:
            print(f"Warning: 'target_id' column not found in abundance.tsv file in folder {folder}. Skipping.")
            return est_counts, tpm
        est_counts = data[['target_id', 'est_counts']].rename(columns={'est_counts': folder})
        tpm = data[['target_id', 'tpm']].rename(columns={'tpm': folder})

    return est_counts, tpm

def merge_abundance_files(path, project, path_out, num_jobs=3):
    """
    Merge the abundance.tsv files in all folders in the given path and generate two merged files based on the project name.

    Args:
        path (str): Path containing all sample folders.
        project (str): Project name for output files.
        path_out (str): Output directory for merged files.
        num_jobs (int): Number of jobs to use for processing.

    Outputs:
        Two files are generated:
        - project_est_count.tsv: Merged est_counts data.
        - project_tpm.tsv: Merged tpm data.
    """
    if not os.path.exists(path) or not os.path.isdir(path):
        print("Error: The specified path does not exist or is not a directory.")
        return

    folders = [os.path.join(path, f) for f in os.listdir(path) if os.path.isdir(os.path.join(path, f))]
    merged_est_counts = pd.DataFrame(columns=['target_id'])
    merged_tpm = pd.DataFrame(columns=['target_id'])

    results = Parallel(n_jobs=num_jobs)(delayed(process_folder)(folder, path) for folder in folders)

    for est_counts, tpm in results:
        if not est_counts.empty and not tpm.empty:
            merged_est_counts = pd.merge(merged_est_counts, est_counts, on='target_id', how='outer')
            merged_tpm = pd.merge(merged_tpm, tpm, on='target_id', how='outer')

    est_count_out_path = os.path.join(path_out, f'{project}_est_count.tsv')
    tpm_out_path = os.path.join(path_out, f'{project}_tpm.tsv')
    merged_est_counts.to_csv(est_count_out_path, sep='\t', index=False)
    merged_tpm.to_csv(tpm_out_path, sep='\t', index=False)

    print("Merge completed!")

    # Compress the output files into gz format and remove the original files
    with open(est_count_out_path, 'rb') as f_in, gzip.open(est_count_out_path + '.gz', 'wb') as f_out:
         shutil.copyfileobj(f_in, f_out)
    os.remove(est_count_out_path)

    with open(tpm_out_path, 'rb') as f_in, gzip.open(tpm_out_path + '.gz', 'wb') as f_out:
         shutil.copyfileobj(f_in, f_out)
    os.remove(tpm_out_path)

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Merge abundance files.")
    parser.add_argument("--path", type=str, help="Path containing all sample folders.")
    parser.add_argument("--project", type=str, help="Project name for output file.")
    parser.add_argument("--path_out", type=str, help="Output directory for merged files.")
    parser.add_argument("--num_jobs", type=int, default=3, help="Number of jobs to use for processing.")
    args = parser.parse_args()

    merge_abundance_files(args.path, args.project, args.path_out, args.num_jobs)
