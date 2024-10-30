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

def merge_and_compress_quant_sf(path_salmon, project):
    merged_df = pd.DataFrame()
    
    for subdir, dirs, files in os.walk(path_salmon):
        for file in files:
            if file == 'quant.sf':
                # 构建完整的文件路径
                file_path = os.path.join(subdir, file)
                # 读取 quant.sf 文件
                df = pd.read_csv(file_path, sep='\t', usecols=['Name', 'TPM'])
                # 以子目录名（通常是样本名）作为列名
                sample_name = os.path.basename(subdir)
                df = df.rename(columns={'TPM': sample_name})
                # 合并数据到主 DataFrame
                if merged_df.empty:
                    merged_df = df
                else:
                    merged_df = pd.merge(merged_df, df, on='Name')

    output_file = os.path.join(path_salmon, f"{project}_salmon_tpm.tsv")
    merged_df.to_csv(output_file, sep='\t', index=False)

    with open(output_file, 'rb') as f_in, gzip.open(output_file + '.gz', 'wb') as f_out:
        shutil.copyfileobj(f_in, f_out)
    
    os.remove(output_file)

def main():
    parser = argparse.ArgumentParser(description="Merge quant.sf files from Salmon outputs and compress the results.")
    parser.add_argument("--path_salmon", type=str, help="Path to the directory containing Salmon output directories.")
    parser.add_argument("--project", type=str, help="Project name, used as prefix for the output file.")

    args = parser.parse_args()
    merge_and_compress_quant_sf(args.path_salmon, args.project)

if __name__ == "__main__":
    main()
