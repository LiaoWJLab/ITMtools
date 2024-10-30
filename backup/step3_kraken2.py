import os
import subprocess
import argparse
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


def step3_kraken2(path3_hr, path4_ku1, db_ku, itm_path, num_threads=8, batch_size=1):

    if not all([path3_hr, path4_ku1, db_ku, itm_path]):
          print_colorful_message("Error: All path arguments must be provided and valid.", "red")
          return
    """
    Perform taxonomic classification using Kraken2.

    Args:
        path3_hr (str): Path to host-removed FASTQ files.
        path4_ku1 (str): Path to Kraken2 outputs.
        db_ku (str): Path to Kraken2 database.
        itm_path (str): Path to ITMtools.
        num_threads (int): Number of threads for Kraken2 analysis. Default is 8.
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

    # Create the output directory if it does not exist
    os.makedirs(path4_ku1, exist_ok=True)
    
    # List files in the host-removed FASTQ directory
    files = os.listdir(path3_hr)
    files = [file for file in files if file.endswith("_host_remove_R1.fastq.gz")]
    random.shuffle(files)  # Shuffle the files randomly
    total_files = len(files)
    current_file = 0
    
    # Group files into batches based on batch_size
    file_batches = [files[i:i + batch_size] for i in range(0, total_files, batch_size)]
    
    for batch_index, batch_files in enumerate(file_batches, start=1):
        # Print batch information
        print(f"Processing batch {batch_index} of {len(file_batches)}:")
        for file in batch_files:
            current_file += 1
            print(f"\tFile {current_file} of {total_files}: {file}")
        
        # Run Kraken2 for taxonomic classification on all files in the batch
        for file in batch_files:
            # Extract sample ID from the filename
            sample_id = file[:-len("_host_remove_R1.fastq.gz")]
            # Construct paths to input and output files
            input_fq1 = os.path.join(path3_hr, f"{sample_id}_host_remove_R1.fastq.gz")
            input_fq2 = os.path.join(path3_hr, f"{sample_id}_host_remove_R2.fastq.gz")
            output_file = os.path.join(path4_ku1, f"{sample_id}.kraken.output.txt")
            report = os.path.join(path4_ku1, f"{sample_id}.kraken.report.txt")
            report_std = os.path.join(path4_ku1, f"{sample_id}.kraken.report.std.txt")
            mpa_output = os.path.join(path4_ku1, f"{sample_id}.kraken.mpa.txt")
            task_complete = os.path.join(path4_ku1, f"{sample_id}.task_complete")
            # Check if the task is already completed
            if os.path.exists(task_complete) and os.path.getsize(report_std) > 0:
                print(f"{report_std} already exists, skipping...")
            else:
                # Run Kraken2 for taxonomic classification
                print(f"Running Kraken2 for taxonomic classification on sample {sample_id}...")
                subprocess.run(["kraken2", "--db", db_ku, "--threads", str(num_threads), "--report-minimizer-data", "--report", report,
                                "--use-names", "--output", output_file, "--paired", input_fq1, input_fq2])
                # Process Kraken report to a more readable format
                print("Processing Kraken report...")
                subprocess.run(f"cut -f1-3,6-8 {report} > {report_std}", shell=True)
                # subprocess.run(["cut", "-f1-3,6-8", report, "-d", "\t"], stdout=open(report_std, "w"), shell=True)
                # Convert Kraken report to MPA format
                print("Converting Kraken report to MPA format...")
                subprocess.run(["python", os.path.join(itm_path, "itm_helper", "kreport2mpa.py"), "-r", report_std, "-o", mpa_output])
                # Create a task complete file
                open(task_complete, "w").close()
    
    print("Kraken2 taxonomic classification completed.")

if __name__ == "__main__":
    import argparse
    
    parser = argparse.ArgumentParser(description="Step 3: Taxonomic classification using Kraken2")
    parser.add_argument("--path3_hr", type=str, help="Path to host removed FASTQ files")
    parser.add_argument("--path4_ku1", type=str, help="Path to Kraken2 outputs")
    parser.add_argument("--db_ku", type=str, help="Path to Kraken2 database")
    parser.add_argument("--itm_path", type=str, help="Path to ITMtools")
    parser.add_argument("--num_threads", type=int, default=8, help="Number of threads")
    parser.add_argument("--batch_size", type=int, default=1, help="Number of samples to process simultaneously")
    args = parser.parse_args()

    step3_kraken2(args.path3_hr, args.path4_ku1, args.db_ku, args.itm_path, args.num_threads, args.batch_size)
