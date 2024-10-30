import os
import random
import subprocess
from multiprocessing import Pool

def process_file(file, db_kallisto, path_fastq, out_kallisto, num_threads):
    """
    Process a single FASTQ file using Kallisto for quantification in single-end mode.

    Args:
        file (str): Path to the FASTQ file.
        db_kallisto (str): Path to Kallisto index file.
        path_fastq (str): Path to directory containing FASTQ files.
        out_kallisto (str): Output directory for Kallisto results.
        num_threads (int): Number of threads to use for Kallisto processing.
    """


    sample = os.path.basename(file).replace(".fastq.gz", "").replace("_1", "").replace("_2", "")
    if not (os.path.exists(os.path.join(out_kallisto, sample, "task.complete")) and
            os.path.exists(os.path.join(out_kallisto, sample, "abundance.tsv"))):
        print(f">>>== Processing {sample}...")
        command = f"kallisto quant -i {db_kallisto} -o {os.path.join(out_kallisto, sample)} " \
                  f"--single -l 200 -s 20 -t {num_threads} {os.path.join(path_fastq, file)}"
        try:
            subprocess.run(command, shell=True, check=True)
            if os.path.exists(os.path.join(out_kallisto, sample, "abundance.tsv")):
                open(os.path.join(out_kallisto, sample, "task.complete"), 'w').close()
        except subprocess.CalledProcessError as e:
            print(f"Error running command: {e.cmd}")
            print(f"Exit code: {e.returncode}")
    else:
        print(f">>>== Skipping {sample} - task.complete or abundance.tsv file already exists.")

def process_fastq(db_kallisto, path_fastq, out_kallisto, num_threads=8, batch_size=1):
    files = sorted([file for file in os.listdir(path_fastq) if file.endswith(".fastq.gz")])
    random.shuffle(files)
    num_files = len(files)
    os.makedirs(out_kallisto, exist_ok=True)
    with Pool(processes=num_threads) as pool:
        for batch_index in range(0, num_files, batch_size):
            batch_files = files[batch_index:batch_index+batch_size]
            pool.starmap(process_file, [(file, db_kallisto, path_fastq, out_kallisto, num_threads) for file in batch_files])

if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser(description="Process FASTQ files using Kallisto for single-end quantification.")
    parser.add_argument("--db_kallisto", type=str, help="Path to Kallisto index file.")
    parser.add_argument("--path_fastq", type=str, help="Path to directory containing FASTQ files.")
    parser.add_argument("--out_kallisto", type=str, help="Output directory for Kallisto results.")
    parser.add_argument("--num_threads", type=int, default=8, help="Number of threads to use for Kallisto processing.")
    parser.add_argument("--batch_size", type=int, default=1, help="Number of samples to process concurrently.")
    args = parser.parse_args()

    process_fastq(args.db_kallisto, args.path_fastq, args.out_kallisto, args.num_threads, args.batch_size)
