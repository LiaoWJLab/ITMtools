import os
import random
import shutil
import subprocess
from multiprocessing import Pool

def process_file(file_1, db_kallisto, path_fastq, out_kallisto, num_threads):
    """
    Process a single FASTQ file using Kallisto for quantification.

    Args:
        file_1 (str): Path to the first FASTQ file.
        db_kallisto (str): Path to Kallisto index file.
        path_fastq (str): Path to directory containing FASTQ files.
        out_kallisto (str): Output directory for Kallisto results.
        num_threads (int): Number of threads to use for Kallisto processing.
    """
    # Build corresponding _2.fastq.gz filename
    file_2 = file_1.replace("_1.fastq.gz", "_2.fastq.gz")

    # Extract sample name assuming no other underscores in the filename
    sample = os.path.basename(file_1).replace("_1.fastq.gz", "")

    # Check if task.complete or abundance.tsv files already exist
    if not (os.path.exists(os.path.join(out_kallisto, sample, "task.complete")) and
            os.path.exists(os.path.join(out_kallisto, sample, "abundance.tsv"))):
        # Output progress message
        print(f">>>== Processing {sample}...")

        # Run Kallisto command using subprocess
        command = f"kallisto quant -i {db_kallisto} -o {os.path.join(out_kallisto, sample)} " \
                  f"-t {num_threads} -b 100 {os.path.join(path_fastq, file_1)} {os.path.join(path_fastq, file_2)}"
        subprocess.run(command, shell=True, check=True)

        # Check if abundance.tsv file is generated
        if os.path.exists(os.path.join(out_kallisto, sample, "abundance.tsv")):
            # Create task.complete file
            open(os.path.join(out_kallisto, sample, "task.complete"), 'w').close()
    else:
        # Skip sample if files already exist
        print(f">>>== Skipping {sample} - task.complete or abundance.tsv file already exists.")

def process_fastq(db_kallisto, path_fastq, out_kallisto, num_threads=8, batch_size=1):
    """
    Process FASTQ files using Kallisto for quantification.

    Args:
        db_kallisto (str): Path to Kallisto index file.
        path_fastq (str): Path to directory containing FASTQ files.
        out_kallisto (str): Output directory for Kallisto results.
        num_threads (int): Number of threads to use for Kallisto processing.
        batch_size (int): Number of samples to process concurrently.
    """
    # Get all _1.fastq.gz files and shuffle them
    files_1 = sorted([file for file in os.listdir(path_fastq) if file.endswith("_1.fastq.gz")])
    random.shuffle(files_1)

    # Get the number of files
    num_files = len(files_1)

    # Create output directory if it does not exist
    os.makedirs(out_kallisto, exist_ok=True)

    # Initialize counter and batch index
    count = 1
    batch_index = 0

    # Process each file using multiprocessing
    with Pool(processes=num_threads) as pool:
        while batch_index < num_files:
            # Get batch of files
            batch_files = files_1[batch_index:batch_index+batch_size]

            # Process batch of files
            pool.starmap(process_file, [(file_1, db_kallisto, path_fastq, out_kallisto, num_threads) for file_1 in batch_files])

            # Update batch index
            batch_index += batch_size

if __name__ == "__main__":
    import argparse

    # Create argument parser
    parser = argparse.ArgumentParser(description="Process FASTQ files using Kallisto for quantification.")
    parser.add_argument("--db_kallisto", type=str, help="Path to Kallisto index file.")
    parser.add_argument("--path_fastq", type=str, help="Path to directory containing FASTQ files.")
    parser.add_argument("--out_kallisto", type=str, help="Output directory for Kallisto results.")
    parser.add_argument("--num_threads", type=int, default=8, help="Number of threads to use for Kallisto processing.")
    parser.add_argument("--batch_size", type=int, default=1, help="Number of samples to process concurrently.")
    args = parser.parse_args()

    # Call the function to process FASTQ files
    process_fastq(args.db_kallisto, args.path_fastq, args.out_kallisto, args.num_threads, args.batch_size)
