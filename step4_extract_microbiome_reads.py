import os
import subprocess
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

def step4_extract_microbiome_reads(path3_hr, path4_ku1, path5_mr, itm_path, batch_size=1):
    """
    Extract microbiome reads from Kraken2 output.

    Args:
        path3_hr (str): Path to host-removed FASTQ files.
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

    # Create the output directory if it does not exist
    os.makedirs(path5_mr, exist_ok=True)

    # Taxonomic IDs for Bacteria, Virus, and Fungi
    TID1 = 2  # Bacteria
    TID2 = 10239  # Virus
    TID3 = 4751  # Fungi

    # Notify the user about using extract_kraken_reads.py from KrakenTools
    print("Extracting microbiome reads using extract_kraken_reads.py from KrakenTools: ")
    print("https://github.com/jenniferlu717/KrakenTools")

    # Get list of forward reads files
    fastq_files = [file for file in os.listdir(path3_hr) if file.endswith("_host_remove_R1.fastq.gz")]
    # print(fastq_files)
    total_files = len(fastq_files)
    current_file = 0
    
    # Group files into batches based on batch_size
    file_batches = [fastq_files[i:i + batch_size] for i in range(0, total_files, batch_size)]
    
    for batch_index, batch_files in enumerate(file_batches, start=1):
        # Print batch information
        print(f"Processing batch {batch_index} of {len(file_batches)}:")
        for fastq_r1 in batch_files:
            current_file += 1
            print(f"\tProcessing file {current_file} of {total_files}: {fastq_r1}")
        
        # Run script to extract microbiome reads for all files in the batch
        for fastq_r1 in batch_files:
            # Extract sample ID from the filename
            sample_id = fastq_r1.replace("_host_remove_R1.fastq.gz", "")

            # Construct paths to necessary files
            fastq_r1 = os.path.join(path3_hr, f"{sample_id}_host_remove_R1.fastq.gz")
            fastq_r2 = os.path.join(path3_hr, f"{sample_id}_host_remove_R2.fastq.gz")
            report_file = os.path.join(path4_ku1, f"{sample_id}.kraken.report.txt")
            kraken_output = os.path.join(path4_ku1, f"{sample_id}.kraken.output.txt")
            output_r1 = os.path.join(path5_mr, f"{sample_id}_mr_1.fastq")
            output_r2 = os.path.join(path5_mr, f"{sample_id}_mr_2.fastq")
            task_complete = os.path.join(path5_mr, f"{sample_id}.task_complete")
            # Check if output files already exist
            if os.path.exists(output_r1) and os.path.exists(task_complete):
                print(f"Skipping sample {sample_id} as result files already exist.")
            else:
                # Run script to extract microbiome reads
                print(f"Running extract_kraken_reads.py for sample {sample_id}...")
                subprocess.run(["python", os.path.join(itm_path, "itm_helper", "extract_kraken_reads.py"),
                                "-k", kraken_output, "-s1", fastq_r1, "-s2", fastq_r2, "-o", output_r1, "-o2", output_r2,
                                "-t", str(TID1), str(TID2), str(TID3), "--include-children", "-r", report_file,
                                "--include-parents"])
                # Create a task complete file
                open(task_complete, "w").close()

    print(">>>=== Microbiome reads extraction completed ")

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Step 4: Extract microbiome reads from Kraken2 output")
    parser.add_argument("--path3_hr", type=str, help="Path to host removed FASTQ files")
    parser.add_argument("--path4_ku1", type=str, help="Path to Kraken2 outputs")
    parser.add_argument("--path5_mr", type=str, help="Path to extracted microbiome reads")
    parser.add_argument("--itm_path", type=str, help="Path to ITMtools")
    parser.add_argument("--batch_size", type=int, default=1, help="Number of samples to process simultaneously")
    args = parser.parse_args()

    step4_extract_microbiome_reads(args.path3_hr, args.path4_ku1, args.path5_mr, args.itm_path, args.batch_size)
