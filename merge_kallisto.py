import os
import pandas as pd
import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed

def process_folder(folder_path, path):
    """
    处理单个文件夹中的abundance.tsv文件。

    参数:
        folder_path (str): 文件夹的完整路径。
        path (str): 基础路径，用于构造完整的文件路径。

    返回:
        est_counts (DataFrame): 该文件夹的est_counts数据。
        tpm (DataFrame): 该文件夹的tpm数据。
    """
    folder = os.path.basename(folder_path)
    # print(f"Processing folder: {folder}")  # 打印当前处理的文件夹名称
    file_path = os.path.join(folder_path, 'abundance.tsv')

    # 初始化返回值
    est_counts, tpm = pd.DataFrame(), pd.DataFrame()

    if os.path.exists(file_path):
        data = pd.read_csv(file_path, sep='\t')
        if 'target_id' not in data.columns:
            print(f"Warning: 'target_id' column not found in abundance.tsv file in folder {folder}. Skipping.")
            return est_counts, tpm
        est_counts = data[['target_id', 'est_counts']].rename(columns={'est_counts': folder})
        tpm = data[['target_id', 'tpm']].rename(columns={'tpm': folder})

    return est_counts, tpm

def merge_abundance_files(path, project, path_out):
    if not os.path.exists(path) or not os.path.isdir(path):
        print("Error: The specified path does not exist or is not a directory.")
        return

    folders = [os.path.join(path, f) for f in os.listdir(path) if os.path.isdir(os.path.join(path, f))]
    merged_est_counts = pd.DataFrame(columns=['target_id'])
    merged_tpm = pd.DataFrame(columns=['target_id'])

    with ThreadPoolExecutor() as executor:
        futures = [executor.submit(process_folder, folder, path) for folder in folders]
        for future in as_completed(futures):
            est_counts, tpm = future.result()
            if not est_counts.empty and not tpm.empty:
                merged_est_counts = pd.merge(merged_est_counts, est_counts, on='target_id', how='outer')
                merged_tpm = pd.merge(merged_tpm, tpm, on='target_id', how='outer')

    est_count_out_path = os.path.join(path_out, f'{project}_est_count.tsv')
    tpm_out_path = os.path.join(path_out, f'{project}_tpm.tsv')
    merged_est_counts.to_csv(est_count_out_path, sep='\t', index=False)
    merged_tpm.to_csv(tpm_out_path, sep='\t', index=False)

    # 打印矩阵的头部、行数和列数
    print("Merged est_counts head:")
    print(merged_est_counts.head())
    print("\nMerged tpm head:")
    print(merged_tpm.head())
    print(f"\nRows: {merged_est_counts.shape[0]}, Columns: {merged_est_counts.shape[1]} (est_counts)")
    print(f"Rows: {merged_tpm.shape[0]}, Columns: {merged_tpm.shape[1]} (tpm)")

    print("Merge completed!")

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Merge abundance files.")
    parser.add_argument("--path", type=str, help="Path containing all sample folders.")
    parser.add_argument("--project", type=str, help="Project name for output file.")
    parser.add_argument("--path_out", type=str, help="Output directory for merged files.")
    args = parser.parse_args()

    merge_abundance_files(args.path, args.project, args.path_out)
