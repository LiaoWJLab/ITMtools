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
    
def step2_remove_host_reads(path2_fastp, path3_hr, db_bowtie2, suffix1="_1.fastq.gz", num_threads=8):
    """
    Remove host reads from preprocessed FASTQ files using Bowtie2.

    Args:
        path2_fastp (str): Path to preprocessed FASTQ files.
        path3_hr (str): Path to host removed FASTQ files.
        db_bowtie2 (str): Path to Bowtie2 database.
        suffix1 (str): Suffix of the forward reads file. Default is "_1.fastq.gz".
        num_threads (int): Number of threads to use for Bowtie2 alignment. Default is 8.
    """


    print("   ")
    print_colorful_message("#########################################################", "blue")
    print_colorful_message("## Identifing Intratumoral Microbiome usging ITMtools  ##", "cyan")
    print_colorful_message("If you encounter any issues, please report them at ", "cyan")
    print_colorful_message(" https://github.com/LiaoWJLab/ITMtools/issues ", "cyan")
    print_colorful_message("#########################################################", "blue")
    print("   ")

    # Create the output directory if it does not exist
    os.makedirs(path3_hr, exist_ok=True)
    
    # Get the list of files in the input directory
    files = sorted([file for file in os.listdir(path2_fastp) if file.endswith(suffix1)], reverse=True)
    random.shuffle(files)  # Shuffle the files randomly
    total_files = len(files)
    
    # Iterate through the files in the input directory
    for index, file in enumerate(files, start=1):
        # Print progress
        print(f"Processing file {index} of {total_files}: {file}")
        
        # Extract sample ID from the filename
        filename_no_extension = file[:-len(suffix1)]
        sample_id = filename_no_extension.split("_")[0]
        output = f"{sample_id}_host_remove"
        output_R1 = f"{output}_R1.fastq.gz"
        output_R2 = f"{output}_R2.fastq.gz"
        
        # Check if the output files already exist
        if os.path.exists(os.path.join(path3_hr, output_R1)) and os.path.exists(os.path.join(path3_hr, output_R2)):
            print(f"Skipped: {output_R1} and {output_R2} as they already exist.")
            continue
        
        # Construct the path to the reverse reads file
        input_R2 = os.path.join(path2_fastp, f"{filename_no_extension}_2.fastq.gz")
        
        # Run Bowtie2 to remove host reads
        # subprocess.run(["bowtie2", "-p", str(num_threads), "-x", db_bowtie2, "-1", os.path.join(path2_fastp, file), "-2", input_R2,
        #                "--un-conc-gz", os.path.join(path3_hr, output), "--no-unal"])
        
        subprocess.run(["bowtie2", "-p", str(num_threads), "-x", db_bowtie2, "-1", os.path.join(path2_fastp, file), "-2", input_R2,
                "--un-conc-gz", os.path.join(path3_hr, output), "--no-unal"], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)

        # Rename the output files
        os.rename(os.path.join(path3_hr, f"{output}.1"), os.path.join(path3_hr, output_R1))
        os.rename(os.path.join(path3_hr, f"{output}.2"), os.path.join(path3_hr, output_R2))

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Step 2: Remove host reads using Bowtie2")
    parser.add_argument("--path2_fastp", type=str, help="Path to preprocessed FASTQ files")
    parser.add_argument("--path3_hr", type=str, help="Path to host removed FASTQ files")
    parser.add_argument("--db_bowtie2", type=str, help="Path to Bowtie2 database")
    parser.add_argument("--num_threads", type=int, default=8, help="Number of threads")
    parser.add_argument("--suffix1", type=str, default="_1.fastq.gz", help="Suffix of the forward reads file")
    args = parser.parse_args()

    step2_remove_host_reads(args.path2_fastp, args.path3_hr, args.db_bowtie2, args.suffix1, args.num_threads)


# This script removes host reads from preprocessed FASTQ files using Bowtie2. Users can specify the paths to the preprocessed FASTQ files (--path2_fastp), the output directory for host-removed FASTQ files (--path3_hr), and the Bowtie2 database (--db_bowtie2). The --suffix1 argument allows users to define the suffix of the forward reads file, with the default value being "_1.fastq.gz". The --num_threads argument specifies the number of threads to use for Bowtie2 alignment, with a default value of 8.
