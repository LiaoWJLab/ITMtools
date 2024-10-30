#!/usr/bin/env python
# -*- coding: utf-8 -*-

"""
Author: Dongqiang Zeng
Email： interlaken@smu.edu.cn
Created Date: 2024-05-06
"""

import argparse
import os
import pandas as pd
import gzip
import shutil
from tqdm import tqdm

def merge_and_compress_quant_sf(path_salmon, project):
    """Merge quant.sf files from Salmon outputs and compress the results into TSV files."""
    merged_tpm = pd.DataFrame()
    merged_count = pd.DataFrame()
    
    # List all directories containing quant.sf
    quant_files = [os.path.join(dp, f) for dp, dn, filenames in os.walk(path_salmon) for f in filenames if f == 'quant.sf']
    total_files = len(quant_files)

    # Process each quant.sf file with progress bar
    for file_path in tqdm(quant_files, total=total_files, desc="Merging files"):
        df = pd.read_csv(file_path, sep='\t', usecols=['Name', 'TPM', 'NumReads'])
        sample_name = os.path.basename(os.path.dirname(file_path))
        df_tpm = df[['Name', 'TPM']].rename(columns={'TPM': sample_name})
        df_count = df[['Name', 'NumReads']].rename(columns={'NumReads': sample_name})

        # Merge TPM into the main DataFrame
        if merged_tpm.empty:
            merged_tpm = df_tpm
        else:
            merged_tpm = pd.merge(merged_tpm, df_tpm, on='Name', how='outer')

        # Merge NumReads into the main DataFrame
        if merged_count.empty:
            merged_count = df_count
        else:
            merged_count = pd.merge(merged_count, df_count, on='Name', how='outer')

    # Output files
    tpm_output_file = os.path.join(path_salmon, f"{project}_salmon_tpm.tsv")
    count_output_file = os.path.join(path_salmon, f"{project}_salmon_count.tsv")
    merged_tpm.to_csv(tpm_output_file, sep='\t', index=False)
    merged_count.to_csv(count_output_file, sep='\t', index=False)

    # Compress the TPM output file
    compress_file(tpm_output_file)
    compress_file(count_output_file)  # Compress the count file as well
    
    # Print the head of the counts file
    print(">>>== Head of the merged TPM file:")
    print(merged_tpm.head())

    # Print the head of the counts file
    print(">>>== Head of the merged counts file:")
    print(merged_count.head())

def compress_file(file_path):
    """Compress the specified file into gzip format and delete the original."""
    with open(file_path, 'rb') as f_in, gzip.open(file_path + '.gz', 'wb') as f_out:
        shutil.copyfileobj(f_in, f_out)
    os.remove(file_path)

def main():
    parser = argparse.ArgumentParser(description="Merge quant.sf files from Salmon outputs and compress the results.")
    parser.add_argument("--path_salmon", type=str, help="Path to the directory containing Salmon output directories.")
    parser.add_argument("--project", type=str, help="Project name, used as prefix for the output file.")

    args = parser.parse_args()
    merge_and_compress_quant_sf(args.path_salmon, args.project)

if __name__ == "__main__":
    main()
