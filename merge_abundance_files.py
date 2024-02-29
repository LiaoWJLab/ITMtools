import os
import pandas as pd
import argparse

def merge_abundance_files(path, project, path_out):
    """
    合并给定路径下所有文件夹中的abundance.tsv文件，并根据项目名称生成两个合并后的文件。

    参数:
        path (str): 包含所有样本文件夹的路径。
        project (str): 项目名称，用于生成输出文件的名称。
        path_out (str): 输出文件的路径。

    输出:
        生成两个文件:
        - project_est_count.tsv: 合并后的est_counts数据。
        - project_tpm.tsv: 合并后的tpm数据。
    """

        # 检查路径是否存在
    if not os.path.exists(path):
        print("Error: The specified path does not exist.")
        return

    # 检查路径是否为目录
    if not os.path.isdir(path):
        print("Error: The specified path is not a directory.")
        return

    # 获取当前路径下的所有文件夹
    folders = [f for f in os.listdir(path) if os.path.isdir(os.path.join(path, f))]

    # 创建空的DataFrame用于存储合并后的数据
    merged_est_counts = pd.DataFrame(columns=['target_id'])
    merged_tpm = pd.DataFrame(columns=['target_id'])

    # 遍历每个文件夹
    for folder in folders:
        print(f"Merging folder: {folder}")  # 打印当前合并的文件夹名称
        # 构造文件路径
        file_path = os.path.join(path, folder, 'abundance.tsv')
        
        # 检查文件是否存在
        if os.path.exists(file_path):
            # 读取文件
            data = pd.read_csv(file_path, sep='\t')

            # 打印头部内容
            print(data.head())

            # 检查数据中是否存在 'target_id' 列
            if 'target_id' not in data.columns:
                print(f"Warning: 'target_id' column not found in abundance.tsv file in folder {folder}. Skipping.")
                continue
            
            # 提取所需的列
            est_counts = data[['target_id', 'est_counts']].rename(columns={'est_counts': folder})
            tpm = data[['target_id', 'tpm']].rename(columns={'tpm': folder})

            # 合并数据到相应的DataFrame
            merged_est_counts = pd.merge(merged_est_counts, est_counts, on='target_id', how='outer')
            merged_tpm = pd.merge(merged_tpm, tpm, on='target_id', how='outer')

    # 构造输出文件的路径
    est_count_out_path = os.path.join(path_out, f'{project}_est_count.tsv')
    tpm_out_path = os.path.join(path_out, f'{project}_tpm.tsv')

    # 将合并后的数据写入文件
    merged_est_counts.to_csv(est_count_out_path, sep='\t', index=False)
    merged_tpm.to_csv(tpm_out_path, sep='\t', index=False)

    print("Merge completed!")  # 打印合并完成信息

def parse_arguments_and_run():
    """
    解析命令行参数并调用主函数。
    """
    parser = argparse.ArgumentParser(description="Merge abundance files.")
    parser.add_argument("--path", type=str, help="Path containing all sample folders.")
    parser.add_argument("--project", type=str, help="Project name for output file.")
    parser.add_argument("--path_out", type=str, help="Output directory for merged files.")
    args = parser.parse_args()

    # 调用主函数
    merge_abundance_files(args.path, args.project, args.path_out)

if __name__ == "__main__":
    parse_arguments_and_run()
