import os
import argparse
import pandas as pd
from tqdm import tqdm
import gzip

def merge_files_to_tsv(path, project):
    # 初始化一个空的 DataFrame
    merged_df = pd.DataFrame()

    # 获取文件列表
    files = [f for f in os.listdir(path) if f.endswith('_ReadsPerGene.out.tab')]
    # 设置进度条
    with tqdm(total=len(files), desc='Merging files') as pbar:
        # 遍历文件夹下的所有文件
        for file_name in files:
            # 提取样本名字并去掉后缀
            sample_name = file_name.replace('_ReadsPerGene.out.tab', '')
            # 读取文件的第一列和第二列
            file_path = os.path.join(path, file_name)
            data = pd.read_csv(file_path, sep='\t', usecols=[0, 1], header=None, names=['ID', sample_name])
            # 合并到主 DataFrame 中
            merged_df = pd.concat([merged_df, data.set_index('ID')], axis=1)
            # 更新进度条
            pbar.update(1)

    # 写入到指定的文件，并压缩成 .gz 格式
    output_file = os.path.join(path, project + '.STAR.count.tsv.gz')
    with gzip.open(output_file, 'wt', compresslevel=5) as f:
        merged_df.to_csv(f, sep='\t')

    # 打印合并后文件的头部
    print("Head of merged file:")
    print(merged_df.head())

    # 打印合并后数据框的行数和列数
    print("Number of rows:", merged_df.shape[0])
    print("Number of columns:", merged_df.shape[1])

def main():
    parser = argparse.ArgumentParser(description='Merge files ending with "_ReadsPerGene.out.tab" suffix into a single TSV file.')
    parser.add_argument('--path', metavar='PATH', type=str, help='The directory path containing the files to merge', required=True)
    parser.add_argument('--project', metavar='PROJECT', type=str, help='The name of the TSV file to be created', required=True)

    args = parser.parse_args()
    merge_files_to_tsv(args.path, args.project)

if __name__ == "__main__":
    main()
