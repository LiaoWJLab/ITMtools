

import os
import subprocess
import random
import argparse
from multiprocessing import Pool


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


def process_sample(file, path1_fastq, path2_fastp, num_threads, suffix1, se):
    if file.endswith(suffix1):
        forward_file = os.path.join(path1_fastq, file)
        sample_id = file.replace(suffix1, "")
        output_forward = os.path.join(path2_fastp, f"{sample_id}_1.fastq.gz")
        task_file = os.path.join(path2_fastp, f"{sample_id}.task.complete")

        if os.path.exists(output_forward) and os.path.exists(task_file):
            print(f"Skipped: {forward_file}")
            return

        print("   ")
        print(f">>>== Processing: {sample_id}")

        if se:
            subprocess.run(["fastp", "-i", forward_file, "-o", output_forward, "-Q", "--thread", str(num_threads), "--length_required", "50", "--n_base_limit", "6", "--compression", "6", "--html", f"{path2_fastp}/{sample_id}_fastp.html"])
        else:
            reverse_file = os.path.join(path1_fastq, file.replace(suffix1, "_2.fastq.gz"))
            output_reverse = os.path.join(path2_fastp, f"{sample_id}_2.fastq.gz")
            subprocess.run(["fastp", "-i", forward_file, "-o", output_forward, "-I", reverse_file, "-O", output_reverse, "-Q", "--thread", str(num_threads), "--length_required", "50", "--n_base_limit", "6", "--compression", "6", "--html", f"{path2_fastp}/{sample_id}_fastp.html"])

        # Create the task complete file
        with open(task_file, 'w') as f:
            f.write("Processing complete for " + sample_id)

        print(f"Task complete file created for {sample_id}")


def step1_fastq_qc(path1_fastq, path2_fastp, num_threads=8, suffix1="_1.fastq.gz", batch_size=5, se=False):
    """
    Preprocess FASTQ files using fastp.

    Args:
        path1_fastq (str): Path to raw FASTQ files.
        path2_fastp (str): Path to preprocessed FASTQ files.
        num_threads (int): Number of threads for fastp. Default is 8.
        suffix1 (str): Suffix of the forward reads file. Default is "_1.fastq.gz".
        batch_size (int): Number of samples to process simultaneously. Default is 5.
        se (bool): Whether the data is single-end sequencing. Default is False.
    """

    print("   ")
    print_colorful_message("#########################################################", "blue")
    print_colorful_message(" ITMtools: Identifing Intratumoral Microbiome pipeline ", "cyan")
    print_colorful_message(" If you encounter any issues, please report them at ", "cyan")
    print_colorful_message(" https://github.com/LiaoWJLab/ITMtools/issues ", "cyan")
    print_colorful_message("#########################################################", "blue")
    print(" Author: Dongqiang Zeng, Qianqian Mao ")
    print(" Email: interlaken@smu.edu.cn ")
    print_colorful_message("#########################################################", "blue")
    print("   ")

    print("   ")
    print("### FASTQ files quality control using fastp ###")

    # Create the output directory if it does not exist
    os.makedirs(path2_fastp, exist_ok=True)
    fastq_files = os.listdir(path1_fastq)
    random.shuffle(fastq_files)
    total_files = len(fastq_files)

    with Pool(processes=batch_size) as pool:
        pool.starmap(process_sample, [(file, path1_fastq, path2_fastp, num_threads, suffix1, se) for file in fastq_files])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Step 1: Preprocess FASTQ files using fastp")
    parser.add_argument("--path1_fastq", type=str, help="Path to raw FASTQ files")
    parser.add_argument("--path2_fastp", type=str, help="Path to preprocessed FASTQ files")
    parser.add_argument("--num_threads", type=int, default=8, help="Number of threads")
    parser.add_argument("--suffix1", type=str, default="_1.fastq.gz", help="Suffix of the forward reads file")
    parser.add_argument("--batch_size", type=int, default=5, help="Number of samples to process simultaneously")
    parser.add_argument("--se", action='store_true', help="Single-end sequencing data")
    args = parser.parse_args()

    step1_fastq_qc(args.path1_fastq, args.path2_fastp, args.num_threads, args.suffix1, args.batch_size, args.se)
