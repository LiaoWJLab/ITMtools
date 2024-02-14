import os
import subprocess
import random
import argparse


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


def step1_fastq_qc(path1_fastq, path2_fastp, num_threads=8, suffix1="_1.fastq.gz", parallel=False, parallel_processes=3):
    """
    Preprocess FASTQ files using fastp.

    Args:
        path1_fastq (str): Path to raw FASTQ files.
        path2_fastp (str): Path to preprocessed FASTQ files.
        num_threads (int): Number of threads for fastp. Default is 8.
        suffix1 (str): Suffix of the forward reads file. Default is "_1.fastq.gz".
        parallel (bool): Whether to execute preprocessing in parallel. Default is False.
        parallel_processes (int): Number of fastp processes to run in parallel. Default is 1.
    """

    print("   ")
    print_colorful_message("#########################################################", "blue")
    print_colorful_message("## Identifing Intratumoral Microbiome usging ITMtools  ##", "cyan")
    print_colorful_message("If you encounter any issues, please report them at ", "cyan")
    print_colorful_message(" https://github.com/LiaoWJLab/ITMtools/issues ", "cyan")
    print_colorful_message("#########################################################", "blue")
    print("   ")

    # Create the output directory if it does not exist
    os.makedirs(path2_fastp, exist_ok=True)
    fastq_files = os.listdir(path1_fastq)
    total_files = len(fastq_files)
    processed_count = 0
    
    if parallel:
        random.shuffle(fastq_files)
        processes = []
        for file in fastq_files:
            if file.endswith(suffix1):
                forward_file = os.path.join(path1_fastq, file)
                reverse_file = os.path.join(path1_fastq, file.replace(suffix1, "_2.fastq.gz"))
                sample_id = file.replace(suffix1, "")
                output_forward = os.path.join(path2_fastp, f"{sample_id}_1.fastq.gz")
                output_reverse = os.path.join(path2_fastp, f"{sample_id}_2.fastq.gz")
                task_file = os.path.join(path2_fastp, f"{sample_id}.task.complete")
                
                if os.path.exists(output_forward) and os.path.exists(task_file):
                    print(f"Skipped: {forward_file}")
                    print(f"Skipped: {reverse_file}")
                    continue
                
                processes.append(subprocess.Popen(["fastp", "-i", forward_file, "-o", output_forward, "-I", reverse_file, "-O", output_reverse,
                                                   "-Q", "--thread", str(num_threads), "--length_required", "50", "--n_base_limit", "6", "--compression", "6",
                                                   "--html", f"{path2_fastp}/{sample_id}_fastp.html"]))
                
                processed_count += 1
                print(f"Processing {processed_count}/{total_files}: {sample_id}")
                if len(processes) >= parallel_processes:
                    for process in processes:
                        process.wait()
                    processes.clear()
        
        # Wait for remaining processes to finish
        for process in processes:
            process.wait()
    
    else:
        for file in fastq_files:
            if file.endswith(suffix1):
                forward_file = os.path.join(path1_fastq, file)
                reverse_file = os.path.join(path1_fastq, file.replace(suffix1, "_2.fastq.gz"))
                sample_id = file.replace(suffix1, "")
                output_forward = os.path.join(path2_fastp, f"{sample_id}_1.fastq.gz")
                output_reverse = os.path.join(path2_fastp, f"{sample_id}_2.fastq.gz")
                task_file = os.path.join(path2_fastp, f"{sample_id}.task.complete")
                
                if os.path.exists(output_forward) and os.path.exists(task_file):
                    print(f"Skipped: {forward_file}")
                    print(f"Skipped: {reverse_file}")
                    continue
                
                subprocess.run(["fastp", "-i", forward_file, "-o", output_forward, "-I", reverse_file, "-O", output_reverse,
                                "-Q", "--thread", str(num_threads), "--length_required", "50", "--n_base_limit", "6", "--compression", "6",
                                "--html", f"{path2_fastp}/{sample_id}_fastp.html"])
                
                processed_count += 1
                print(f"Processing {processed_count}/{total_files}: {sample_id}")

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Step 1: Preprocess FASTQ files using fastp")
    parser.add_argument("--path1_fastq", type=str, help="Path to raw FASTQ files")
    parser.add_argument("--path2_fastp", type=str, help="Path to preprocessed FASTQ files")
    parser.add_argument("--num_threads", type=int, default=8, help="Number of threads")
    parser.add_argument("--suffix1", type=str, default="_1.fastq.gz", help="Suffix of the forward reads file")
    parser.add_argument("--parallel", action="store_true", help="Execute preprocessing in parallel")
    parser.add_argument("--parallel_processes", type=int, default=1, help="Number of fastp processes to run in parallel")
    args = parser.parse_args()

    step1_fastq_qc(args.path1_fastq, args.path2_fastp, args.num_threads, args.suffix1, args.parallel, args.parallel_processes)
