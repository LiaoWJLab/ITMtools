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
from multiprocessing import Pool, cpu_count

def read_and_prepare_dataframe(file_path):
    """Read quant.sf file and prepare dataframes for TPM and NumReads."""
    df = pd.read_csv(file_path, sep='\t', usecols=['Name', 'TPM', 'NumReads'])
    sample_name = os.path.basename(os.path.dirname(file_path))
    df_tpm = df[['Name', 'TPM']].rename(columns={'TPM': sample_name})
    df_count = df[['Name', 'NumReads']].rename(columns={'NumReads': sample_name})
    return (df_tpm, df_count)

def merge_dataframes(quant_files, num_processes):
    """Use multiple processes to read and initially prepare dataframes."""
    with Pool(processes=num_processes) as pool:
        results = list(tqdm(pool.imap(read_and_prepare_dataframe, quant_files), total=len(quant_files), desc="Reading and preparing data"))

    merged_tpm = pd.DataFrame()
    merged_count = pd.DataFrame()
    
    for df_tpm, df_count in tqdm(results, desc="Merging dataframes"):
        if merged_tpm.empty:
            merged_tpm = df_tpm
        else:
            merged_tpm = pd.merge(merged_tpm, df_tpm, on='Name', how='outer')

        if merged_count.empty:
            merged_count = df_count
        else:
            merged_count = pd.merge(merged_count, df_count, on='Name', how='outer')
    
    return merged_tpm, merged_count

def compress_file(file_path):
    """Compress the specified file into gzip format and delete the original."""
    with open(file_path, 'rb') as f_in, gzip.open(file_path + '.gz', 'wb') as f_out:
        shutil.copyfileobj(f_in, f_out)
    os.remove(file_path)

def merge_and_compress_quant_sf(path_salmon, project, num_processes):
    """Merge quant.sf files from Salmon outputs using multiple processes and compress the results into TSV files."""
    quant_files = [os.path.join(dp, f) for dp, dn, filenames in os.walk(path_salmon) for f in filenames if f == 'quant.sf']

    merged_tpm, merged_count = merge_dataframes(quant_files, num_processes)

    tpm_output_file = os.path.join(path_salmon, f"{project}_salmon_tpm.tsv")
    count_output_file = os.path.join(path_salmon, f"{project}_salmon_count.tsv")

    # Assuming df is your DataFrame
    merged_tpm.columns = merged_tpm.columns.str.replace('\r', '')
    merged_count.columns = merged_count.columns.str.replace('\r', '')

    merged_tpm.to_csv(tpm_output_file, sep='\t', index=False)
    merged_count.to_csv(count_output_file, sep='\t', index=False)

    compress_file(tpm_output_file)
    compress_file(count_output_file)
    
    print(">>>== Head of the merged TPM file:")
    print(merged_tpm.head())
    print(">>>== Head of the merged counts file:")
    print(merged_count.head())

def main():
    parser = argparse.ArgumentParser(description="Merge quant.sf files from Salmon outputs and compress the results.")
    parser.add_argument("--path_salmon", type=str, help="Path to the directory containing Salmon output directories.")
    parser.add_argument("--project", type=str, help="Project name, used as prefix for the output file.")
    parser.add_argument("--num_processes", type=int, default=cpu_count(), help="Number of processes to use for parallel processing.")
    args = parser.parse_args()
    merge_and_compress_quant_sf(args.path_salmon, args.project, args.num_processes)

if __name__ == "__main__":
    main()
