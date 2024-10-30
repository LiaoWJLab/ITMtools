import os
import subprocess
import argparse
from multiprocessing import Pool
import random
import gzip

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


def compress_to_gz(file_path):
    if os.path.exists(file_path):
        with open(file_path, 'rb') as f_in:
            with gzip.open(file_path + '.gz', 'wb') as f_out:
                f_out.writelines(f_in)
        # After compression, delete the original file
        os.remove(file_path)
    else:
        print(f"File {file_path} not found. Compression skipped.")

def extract_microbiome_reads(sample_info, is_single_end=False, output_r2=None, TID=None):
    """
    Extract microbiome reads for a given sample.

    Args:
        sample_info (tuple): A tuple containing sample information.
        is_single_end (bool): Whether to process single-end data. Default is False.
        output_r2 (str): Path to output file for second read in paired-end processing. Default is None.
        TID (tuple): Taxonomic IDs for Bacteria, Virus, Fungi, Protozoa, Archaea. Default is None.
    """
    sample_id, fastq_r1, kraken_output, output_r1, itm_path, path4_ku1, path5_mr, *_ = sample_info
    report_file = os.path.join(path4_ku1, f"{sample_id}.kraken.report.txt")
    task_complete_file = os.path.join(path5_mr, f"{sample_id}.task.complete")
    # log_file = os.path.join(path5_mr, f"{sample_id}_extract_kraken_reads.log")

    # Check if output files and task_complete file already exist
    if os.path.exists(report_file) and os.path.exists(task_complete_file):
        print(f">>> Sample {sample_id} already processed. Skipping...")
        return

    if TID is None:
        TID = (2, 10239, 4751, 2157)  # Default Taxonomic IDs
    TID_str = [str(tid) for tid in TID]

    print(f">>>--- Running extract_kraken_reads for sample {sample_id}...")

    if is_single_end:
        process = subprocess.Popen(["python", os.path.join(itm_path, "itm_helper", "extract_kraken_reads.py"),
                                    "-k", kraken_output, "-U", fastq_r1, "-o", output_r1,
                                    "-t", *TID_str, "--include-children", "-r", report_file,
                                    "--include-parents"])

    else:
        fastq_r2 = fastq_r1.replace("_host_remove_R1.fastq.gz", "_host_remove_R2.fastq.gz")
        process = subprocess.Popen(["python", os.path.join(itm_path, "itm_helper", "extract_kraken_reads.py"),
                                    "-k", kraken_output, "-s1", fastq_r1, "-s2", fastq_r2, "-o", output_r1, "-o2", output_r2,
                                    "-t", *TID_str, "--include-children", "-r", report_file,
                                    "--include-parents"])
  
    process.wait()
    if process.returncode == 0:
       with open(task_complete_file, "w") as f:
           f.write("Task completed.")
       print(f">>>--- Sample {sample_id} processed successfully.")
       print("   ")
    
       # compress output_r1
       compress_to_gz(output_r1)
       if not is_single_end:
          # compress output_r2
          compress_to_gz(output_r2)
    else:
       print(f"Error occurred while processing sample {sample_id}.")


    # Read the output of extract_kraken_reads.py from stdout and save it to the log file
    # with open(log_file, "w") as f:
       # output, _ = process.communicate()
        # f.write(output.decode())

def step4_extract_microbiome_reads(path3_hr, path4_ku1, path5_mr, itm_path, batch_size=1, is_single_end=False, TID=None):
    """
    Extract microbiome reads from Kraken2 output.

    Args:
        path3_hr (str): Path to host removed FASTQ files.
        path4_ku1 (str): Path to Kraken2 outputs.
        path5_mr (str): Path to extracted microbiome reads.
        itm_path (str): Path to ITMfinder.
        batch_size (int): Number of samples to process simultaneously. Default is 1.
        is_single_end (bool): Whether to process single-end data. Default is False.
        TID (tuple): Taxonomic IDs for Bacteria, Virus, Fungi, Protozoa, Archaea. Default is None.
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

    # Notify the user about using extract_kraken_reads.py from KrakenTools
    print("  Extracting microbiome reads using extract_kraken_reads.py from KrakenTools:")
    print("  https://github.com/jenniferlu717/KrakenTools")

    print("   ")
    print("   ")

    # Create the output directory if it does not exist
    os.makedirs(path5_mr, exist_ok=True)

    # Get list of forward reads files
    if is_single_end:
        fastq_files = [file for file in os.listdir(path3_hr) if file.endswith("_host_remove.fastq.gz")]
    else:
        fastq_files = [file for file in os.listdir(path3_hr) if file.endswith("_host_remove_R1.fastq.gz")]

    # Construct sample information tuples
    samples = []
    for fastq_r1 in fastq_files:
        if is_single_end:
            sample_id = fastq_r1.replace("_host_remove.fastq.gz", "")
            fastq_r1_path = os.path.join(path3_hr, f"{sample_id}_host_remove.fastq.gz")
            samples.append((sample_id, fastq_r1_path, os.path.join(path4_ku1, f"{sample_id}.kraken.output.txt"),
                            os.path.join(path5_mr, f"{sample_id}_mr.fastq"), itm_path, path4_ku1, path5_mr, None))
        else:
            sample_id = fastq_r1.replace("_host_remove_R1.fastq.gz", "")
            fastq_r1_path = os.path.join(path3_hr, f"{sample_id}_host_remove_R1.fastq.gz")
            fastq_r2_path = os.path.join(path3_hr, f"{sample_id}_host_remove_R2.fastq.gz")
            samples.append((sample_id, fastq_r1_path, os.path.join(path4_ku1, f"{sample_id}.kraken.output.txt"),
                            os.path.join(path5_mr, f"{sample_id}_mr_1.fastq"), itm_path, path4_ku1, path5_mr,
                            os.path.join(path5_mr, f"{sample_id}_mr_2.fastq")))

    # Process samples in parallel using multiprocessing Pool
    with Pool() as pool:
        for i in range(0, len(samples), batch_size):
            if is_single_end:
                pool.starmap(extract_microbiome_reads, [(sample, is_single_end, None, TID) for sample in samples[i:i + batch_size]])
            else:
                pool.starmap(extract_microbiome_reads, [(sample, is_single_end, sample[7], TID) for sample in samples[i:i + batch_size]])
    print("   ")
    print(">>>=== Microbiome reads extraction completed.")

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Step 4: Extract microbiome reads from Kraken2 output")
    parser.add_argument("--path3_hr", type=str, help="Path to host removed FASTQ files")
    parser.add_argument("--path4_ku1", type=str, help="Path to Kraken2 outputs")
    parser.add_argument("--path5_mr", type=str, help="Path to extracted microbiome reads")
    parser.add_argument("--itm_path", type=str, help="Path to ITMfinder")
    parser.add_argument("--batch_size", type=int, default=1, help="Number of samples to process simultaneously")
    parser.add_argument("--se", action="store_true", help="Use single-end processing. Default is paired-end.")
    parser.add_argument("--TID", nargs="*", type=int, help="Taxonomic IDs for Bacteria, Virus, Fungi, Protozoa, Archaea. Use integers to specify the IDs, e.g., 2 for Bacteria, 10239 for Virus, 4751 for Fungi, 2157 for Archaea, etc. (e.g., --TID 2 10239 4751 2157)")
    args = parser.parse_args()

    if args.TID is not None and len(args.TID) == 0:
        args.TID = None

    step4_extract_microbiome_reads(args.path3_hr, args.path4_ku1, args.path5_mr, args.itm_path, args.batch_size, args.se, args.TID)
