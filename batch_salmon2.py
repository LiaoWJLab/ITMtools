
import os
import random
import subprocess
from multiprocessing import Pool

def process_sample(f1, path_out, index, suffix1, num_threads, gtf=None):
    """
    Process a single sample using Salmon for quantification.

    Args:
        f1 (str): Path to the first FASTQ file.
        path_out (str): Output directory for Salmon results.
        index (str): Path to Salmon index file.
        suffix1 (str): Suffix for the first FASTQ file.
        num_threads (int): Number of threads to use for Salmon processing.
        gtf (str): Path to GTF file (optional).
    """

    # Build corresponding second FASTQ filename by replacing '1' with '2' in the suffix
    suffix2 = suffix1.replace("1", "2")
    f2 = f1.replace(suffix1, suffix2)

    # Extract sample ID assuming no other underscores in the filename
    sample_id = os.path.basename(f1).replace(suffix1, "")

    # Check if task.complete and quant.sf files already exist and are not empty
    if os.path.exists(os.path.join(path_out, sample_id, "task.complete")) and \
            os.path.exists(os.path.join(path_out, sample_id, "quant.sf")) and \
            os.path.getsize(os.path.join(path_out, sample_id, "quant.sf")) > 0:
        # Output progress message
        print(f"Skipping {sample_id} - task.complete and quant.sf files exist and are not empty.")
    else:
        # Output progress message
        print(f"Processing {sample_id}...")

        # Construct Salmon command
        command = f"salmon quant -i {index} -l ISF --gcBias -1 {f1} -2 {f2} -p {num_threads} -o {os.path.join(path_out, sample_id)} --validateMappings"
        
        # Add -g parameter if gtf file is provided
        if gtf:
            command += f" -g {gtf}"

        # Run Salmon command using subprocess
        subprocess.run(command, shell=True, check=True)

        # Create task.complete file
        open(os.path.join(path_out, sample_id, "task.complete"), 'w').close()

def process_samples(path_fq, path_out, index, suffix1="_1.fastq.gz", batch_size=1, num_threads=8, gtf=None):
    """
    Process FASTQ files using Salmon for quantification.

    Args:
        path_fq (str): Path to directory containing FASTQ files.
        path_out (str): Output directory for Salmon results.
        index (str): Path to Salmon index file.
        suffix1 (str): Suffix for the first FASTQ file.
        batch_size (int): Number of samples to process concurrently.
        num_threads (int): Number of threads to use for Salmon processing.
        gtf (str): Path to GTF file (optional).
    """
    # Create output directory if it does not exist
    os.makedirs(path_out, exist_ok=True)

    # Get all _1.fastq.gz files and shuffle them
    files_1 = sorted([os.path.join(path_fq, file) for file in os.listdir(path_fq) if file.endswith(suffix1)])
    random.shuffle(files_1)

    # Initialize batch index
    batch_index = 0

    # Process samples in batches
    while batch_index < len(files_1):
        # Get batch of files
        batch_files = files_1[batch_index:batch_index + batch_size]

        # Process batch of files using multiprocessing
        with Pool(processes=batch_size) as pool:
            pool.starmap(process_sample, [(f1, path_out, index, suffix1, num_threads, gtf) for f1 in batch_files])

        # Increment batch index
        batch_index += batch_size

if __name__ == "__main__":
    import argparse

    # Create argument parser
    parser = argparse.ArgumentParser(description="Process FASTQ files using Salmon for quantification.")
    parser.add_argument("--index", type=str, help="Path to Salmon index file.")
    parser.add_argument("--path_fq", type=str, help="Path to directory containing FASTQ files.")
    parser.add_argument("--path_out", type=str, help="Output directory for Salmon results.")
    parser.add_argument("--suffix1", type=str, default="_1.fastq.gz", help="Suffix for the first FASTQ file.")
    parser.add_argument("--batch_size", type=int, default=1, help="Number of samples to process concurrently.")
    parser.add_argument("--num_threads", type=int, default=8, help="Number of threads to use for Salmon processing.")
    parser.add_argument("--gtf", type=str, default=None, help="Path to GTF file for Salmon -g option.")
    args = parser.parse_args()

    # Call the function to process FASTQ files
    process_samples(args.path_fq, args.path_out, args.index, args.suffix1, args.batch_size, args.num_threads, args.gtf)
