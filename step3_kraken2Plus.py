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

def process_sample_batch(args):
    """
    Process a batch of samples with Kraken2 and other necessary steps.
    """
    samples, path3_hr, path4_ku1, db_ku, itm_path, num_threads, se = args

    for sample in samples:
        sample_id = sample[:-len("_host_remove_R1.fastq.gz")]
        input_fq1 = os.path.join(path3_hr, f"{sample_id}_host_remove_R1.fastq.gz")
        input_fq2 = os.path.join(path3_hr, f"{sample_id}_host_remove_R2.fastq.gz")
        output_file = os.path.join(path4_ku1, f"{sample_id}.kraken.output.txt")
        report = os.path.join(path4_ku1, f"{sample_id}.kraken.report.txt")
        report_std = os.path.join(path4_ku1, f"{sample_id}.kraken.report.std.txt")
        mpa_output = os.path.join(path4_ku1, f"{sample_id}.kraken.mpa.txt")
        task_complete = os.path.join(path4_ku1, f"{sample_id}.task.complete")

        if os.path.exists(task_complete) and os.path.getsize(report_std) > 0:
            print(f"{report_std} already exists, skipping...")
            continue

        print(f">>>-- Running Kraken2 for taxonomic classification on sample {sample_id}...")
        if se:
            subprocess.run(["kraken2", "--db", db_ku, "--threads", str(num_threads), "--report-minimizer-data", "--report", report,
                            "--use-names", "--output", output_file, input_fq1])
        else:
            subprocess.run(["kraken2", "--db", db_ku, "--threads", str(num_threads), "--report-minimizer-data", "--report", report,
                            "--use-names", "--output", output_file, "--paired", input_fq1, input_fq2])
        
        print("      Processing Kraken report...")
        subprocess.run(f"cut -f1-3,6-8 {report} > {report_std}", shell=True)
        
        print("      Converting Kraken report to MPA format...")
        subprocess.run(["python", os.path.join(itm_path, "itm_helper", "kreport2mpa.py"), "-r", report_std, "-o", mpa_output])
        
        open(task_complete, "w").close()
        print("   ")

def step3_kraken2(path3_hr, path4_ku1, db_ku, itm_path, num_threads=8, se=False, batch_size=1):
    """
    Perform taxonomic classification using Kraken2.

    Args:
        path3_hr (str): Path to host-removed FASTQ files.
        path4_ku1 (str): Path to Kraken2 outputs.
        db_ku (str): Path to Kraken2 database.
        itm_path (str): Path to ITMfinder.
        num_threads (int): Number of threads for Kraken2 analysis. Default is 8.
        se (bool): Whether the data is single-end sequencing. Default is False.
        batch_size (int): Number of samples to process concurrently. Default is 1.
    """
    print("   ")
    print_colorful_message("#########################################################", "blue")
    print_colorful_message(" ITMfinder: Identifing Intratumoral Microbiome pipeline ", "cyan")
    print_colorful_message(" If you encounter any issues, please report them at ", "cyan")
    print_colorful_message(" https://github.com/LiaoWJLab/ITMfinder/issues ", "cyan")
    print_colorful_message("#########################################################", "blue")
    print(" Author: Dongqiang Zeng, Qianqian Mao ")
    print(" Email: interlaken@smu.edu.cn ")
    print_colorful_message("#########################################################", "blue")
    print("   ")

    os.makedirs(path4_ku1, exist_ok=True)

    files = os.listdir(path3_hr)
    files = [file for file in files if file.endswith("_host_remove_R1.fastq.gz")]
    random.shuffle(files)

    # Split the files into batches
    batches = [files[i:i + batch_size] for i in range(0, len(files), batch_size)]
    args_list = [(batch, path3_hr, path4_ku1, db_ku, itm_path, num_threads, se) for batch in batches]
    
    with Pool(processes=batch_size) as pool:
        pool.map(process_sample_batch, args_list)

    print("Kraken2 taxonomic classification completed.")

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Step 3: Taxonomic classification using Kraken2")
    parser.add_argument("-p3", "--path3_hr", type=str, help="Path to host removed FASTQ files")
    parser.add_argument("-p4", "--path4_ku1", type=str, help="Path to Kraken2 outputs")
    parser.add_argument("-d", "--db_ku", type=str, help="Path to Kraken2 database")
    parser.add_argument("-i", "--itm_path", type=str, help="Path to ITMfinder")
    parser.add_argument("-t", "--num_threads", type=int, default=8, help="Number of threads")
    parser.add_argument("-s", "--se", action='store_true', help="Single-end sequencing data")
    parser.add_argument("-b", "--batch_size", type=int, default=1, help="Number of samples to process concurrently")
    args = parser.parse_args()

    step3_kraken2(args.path3_hr, args.path4_ku1, args.db_ku, args.itm_path, args.num_threads, args.se, args.batch_size)
