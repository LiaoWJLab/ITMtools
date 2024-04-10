


import subprocess
import argparse

def process_files():
    """
    Process quant.sf files for a given project.
    """
    parser = argparse.ArgumentParser(description="Process quant.sf files for a given project.")
    parser.add_argument("--project", help="The name of the project.")
    parser.add_argument("--path_res", help="The output path where processed files will be saved.")
    parser.add_argument("--path_itmtools", help="The absolute path to multipleFieldSelection.py.")
    parser.add_argument("--pattern", help="The pattern to match for salmon.files*.")
    args = parser.parse_args()

    path_tpm = f"{args.path_res}/{args.project}/_tpm.txt"
    path_tpm2 = f"{args.path_res}/{args.project}/_tpm_formatted.txt"

    # 使用绝对路径调用 Python 脚本
    subprocess.run([
        "python",
        f"{args.path_itmtools}/multipleFieldSelection.py",
        "-i", f"{args.pattern}/quant.sf",  # 使用参数控制 EA* 部分
        "-k", "1",
        "-f", "4",
        "-o", path_tpm
    ])

    # 各自的 quant.sf 文件里的 ID 是 gencode.v44.transcripts.fa 里的转录本 ID，需要简化以与 gencode.v44.annotation.gtf 里的转录本 ID 保持一致。
    # 提取 TPM 数据
    with open(path_tpm, 'r') as infile:
        with open(path_tpm2, 'w') as outfile:
            for line in infile:
                fields = line.strip().split('\t')
                if fields[0] != 'Name':
                    fields[0] = fields[0].split('|')[0]  # 简化 ID
                    outfile.write('\t'.join(fields) + '\n')

if __name__ == "__main__":
    process_files()


