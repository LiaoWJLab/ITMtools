import os
import subprocess
import argparse
from multiprocessing import Pool
import random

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

def extract_microbiome_reads(sample_info):
    """
    Extract microbiome reads for a given sample.

    Args:
        sample_info (tuple): A tuple containing sample information:
                             (sample_id, fastq_r1, fastq_r2, kraken_output, output_r1, output_r2, report_file, itm_path, path5_mr)
    """
    sample_id, fastq_r1, fastq_r2, kraken_output, output_r1, output_r2, itm_path, path4_ku1, path5_mr = sample_info
    report_file = os.path.join(path4_ku1, f"{sample_id}.kraken.report.txt")
    task_complete_file = os.path.join(path5_mr, f"{sample_id}.task_complete")

    # Check if output files and task_complete file already exist
    if os.path.exists(output_r1) and os.path.exists(output_r2) and os.path.exists(task_complete_file):
        print(f"Sample {sample_id} already processed. Skipping...")
        return

    # Taxonomic IDs for Bacteria, Virus, and Fungi
    TID1 = 2  # Bacteria
    TID2 = 10239  # Virus
    TID3 = 4751  # Fungi
    TID4 = 5794 # Protozoa
    TID5 = 2157 # Archaea
    TID6 = 9606 # Homo

    print(f"Running extract_kraken_reads.py for sample {sample_id}...")

    # process = subprocess.Popen([
    # "python", os.path.join(itm_path, "itm_helper", "extract_kraken_reads.py"),
    # "-o", output_r1,
    # "-o2", output_r2,
    # "-k", kraken_output,
    # "-s1", fastq_r1,
    # "-s2", fastq_r2,
    # "-t", str(TID1), str(TID2), str(TID3), str(TID4), str(TID5),
    # "--include-children",
    # "--include-parents",
    # "-r", report_file,
    # "--exclude", 9606  # exclude human
    # ])

    process = subprocess.Popen(["python", os.path.join(itm_path, "itm_helper", "extract_kraken_reads.py"),
                                "-k", kraken_output, "-s1", fastq_r1, "-s2", fastq_r2, "-o", output_r1, "-o2", output_r2,
                                "-t", str(TID1), str(TID2), str(TID3), str(TID4), str(TID5), "--include-children", "-r", report_file,
                                "--include-parents"])
    
    process.wait()
    if process.returncode == 0:
        with open(task_complete_file, "w") as f:
            f.write("Task completed.")
    else:
        print(f"Error occurred while processing sample {sample_id}.")

def step4_extract_microbiome_reads(path3_hr, path4_ku1, path5_mr, itm_path, batch_size=1):
    """
    Extract microbiome reads from Kraken2 output.

    Args:
        path3_hr (str): Path to host removed FASTQ files.
        path4_ku1 (str): Path to Kraken2 outputs.
        path5_mr (str): Path to extracted microbiome reads.
        itm_path (str): Path to ITMtools.
        batch_size (int): Number of samples to process simultaneously. Default is 1.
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

    # Notify the user about using extract_kraken_reads.py from KrakenTools
    print(" Extracting microbiome reads using extract_kraken_reads.py from KrakenTools: ")
    print(" https://github.com/jenniferlu717/KrakenTools")

    # Create the output directory if it does not exist
    os.makedirs(path5_mr, exist_ok=True)

    # Get list of forward reads files
    fastq_files = [file for file in os.listdir(path3_hr) if file.endswith("_host_remove_R1.fastq.gz")]
    random.shuffle(fastq_files)  # Shuffle the list

    # Construct sample information tuples
    samples = []
    for fastq_r1 in fastq_files:
        sample_id = fastq_r1.replace("_host_remove_R1.fastq.gz", "")
        fastq_r1_path = os.path.join(path3_hr, f"{sample_id}_host_remove_R1.fastq.gz")
        fastq_r2_path = os.path.join(path3_hr, f"{sample_id}_host_remove_R2.fastq.gz")
        kraken_output = os.path.join(path4_ku1, f"{sample_id}.kraken.output.txt")
        output_r1 = os.path.join(path5_mr, f"{sample_id}_mr_1.fastq")
        output_r2 = os.path.join(path5_mr, f"{sample_id}_mr_2.fastq")
        samples.append((sample_id, fastq_r1_path, fastq_r2_path, kraken_output, output_r1, output_r2, itm_path, path4_ku1, path5_mr))

    # Process samples in parallel using multiprocessing Pool
    with Pool() as pool:
        for i in range(0, len(samples), batch_size):
            pool.map(extract_microbiome_reads, samples[i:i+batch_size])

    print(">>>=== Microbiome reads extraction completed.")

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Step 4: Extract microbiome reads from Kraken2 output")
    parser.add_argument("--path3_hr", type=str, help="Path to host removed FASTQ files")
    parser.add_argument("--path4_ku1", type=str, help="Path to Kraken2 outputs")
    parser.add_argument("--path5_mr", type=str, help="Path to extracted microbiome reads")
    parser.add_argument("--itm_path", type=str, help="Path to ITMtools")
    parser.add_argument("--batch_size", type=int, default=1, help="Number of samples to process simultaneously")
    args = parser.parse_args()

    step4_extract_microbiome_reads(args.path3_hr, args.path4_ku1, args.path5_mr, args.itm_path, args.batch_size)
