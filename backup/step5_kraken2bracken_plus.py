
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

def step5_kraken2_bvf(path5_mr, path6_ku2, path7_bracken, db_ku, itm_path, num_threads=8, batch_size=1, force=False, se=False):
    """
    Perform taxonomic classification using Kraken2 for report.
    
    This function takes microbiome reads extracted from the host-removed reads, performs taxonomic classification
    using Kraken2, and generates reports in various formats.

    Args:
        path5_mr (str): Path to extracted microbiome reads.
        path6_ku2 (str): Path to Kraken2 outputs for report.
        path7_bracken (str): Path for Bracken outputs.
        db_ku (str): Path to Kraken2 database.
        itm_path (str): Path to ITMtools.
        num_threads (int): Number of threads.
        batch_size (int): Number of samples to process simultaneously. Default is 1.
        force (bool): When True, forces the execution of the downstream Kraken2 process even if output files already exist.
        se (bool): When True, indicates single-end reads.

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

    print(" >>> Perform taxonomic classification using Kraken2...")
    # Create output directories if they do not exist
    os.makedirs(path6_ku2, exist_ok=True)
    os.makedirs(path7_bracken, exist_ok=True)
    
    # Get list of microbiome reads files
    if se:
        mr_files = [file for file in os.listdir(path5_mr) if file.endswith("_mr.fastq")]
    else:
        mr_files = [file for file in os.listdir(path5_mr) if file.endswith("_mr_1.fastq")]
    total_files = len(mr_files)
    random.shuffle(mr_files)  # Shuffle the list of files
    current_file = 0
    
    # Group files into batches based on batch_size
    file_batches = [mr_files[i:i + batch_size] for i in range(0, total_files, batch_size)]
    
    for batch_index, batch_files in enumerate(file_batches, start=1):
        # Print batch information
        print(f"Processing batch {batch_index} of {len(file_batches)}:")
        for mr_file in batch_files:
            current_file += 1
            print(f"\tProcessing file {current_file} of {total_files}: {mr_file}")
        
        # Run Kraken2 for taxonomic classification for all files in the batch
        for mr_file in batch_files:
            sample_id = mr_file.replace("_mr_1.fastq", "").replace("_mr.fastq", "")
            if se:
                faq_mr1 = os.path.join(path5_mr, f"{sample_id}_mr.fastq")
                kraken_report = os.path.join(path6_ku2, f"{sample_id}.kraken.report.txt")
                kraken_out = os.path.join(path6_ku2, f"{sample_id}.kraken.output.txt")
                if os.path.exists(kraken_out) and not force:
                    print(f" >>>=== Skipping sample {sample_id} as Kraken2 output already exists.")
                    continue
                # Run Kraken2
                subprocess.run(["kraken2", "--db", db_ku, "--threads", str(num_threads), "--report-minimizer-data", "--report",
                                kraken_report, "--use-names", "--output", kraken_out, faq_mr1])
            else:
                faq_mr1 = os.path.join(path5_mr, f"{sample_id}_mr_1.fastq")
                faq_mr2 = os.path.join(path5_mr, f"{sample_id}_mr_2.fastq")
                kraken_report = os.path.join(path6_ku2, f"{sample_id}.kraken.report.txt")
                kraken_out = os.path.join(path6_ku2, f"{sample_id}.kraken.output.txt")
                if os.path.exists(kraken_out) and not force:
                    print(f" >>>=== Skipping sample {sample_id} as Kraken2 output already exists.")
                    continue
                # Run Kraken2
                subprocess.run(["kraken2", "--db", db_ku, "--threads", str(num_threads), "--paired", "--report-minimizer-data", "--report",
                                kraken_report, "--use-names", "--output", kraken_out, faq_mr1, faq_mr2])

            # Convert Kraken report to MPA format
            kraken_report_std = os.path.join(path6_ku2, f"{sample_id}.kraken.report.std.txt")
            with open(kraken_report_std, "w") as f:
                subprocess.run(["cut", "-f1-3,6-8", kraken_report], stdout=f)
            mpa_output_std = os.path.join(path6_ku2, f"{sample_id}.kraken.mpa.std.txt")
            with open(mpa_output_std, "w") as f:
                subprocess.run(["python", os.path.join(itm_path, "itm_helper", "kreport2mpa.py"), "-r", kraken_report_std, "-o", mpa_output_std], stdout=f)
            
            # Run Bracken for abundance estimation
            bracken_output_g = os.path.join(path7_bracken, f"{sample_id}.g.bracken")
            bracken_output_s = os.path.join(path7_bracken, f"{sample_id}.s.bracken")
            bracken_output_f = os.path.join(path7_bracken, f"{sample_id}.f.bracken")
            bracken_output_o = os.path.join(path7_bracken, f"{sample_id}.o.bracken")
            subprocess.run(["bracken", "-d", db_ku, "-i", kraken_report, "-o", bracken_output_g, "-r", "100", "-l", "G", "-t", "2"])
            subprocess.run(["bracken", "-d", db_ku, "-i", kraken_report, "-o", bracken_output_s, "-r", "100", "-l", "S", "-t", "2"])
            subprocess.run(["bracken", "-d", db_ku, "-i", kraken_report, "-o", bracken_output_f, "-r", "100", "-l", "F", "-t", "2"])
            subprocess.run(["bracken", "-d", db_ku, "-i", kraken_report, "-o", bracken_output_o, "-r", "100", "-l", "O", "-t", "2"])
            
            # Calculate alpha diversity
            diversity_output_g = os.path.join(path7_bracken, f"{sample_id}.diversity.g.txt")
            diversity_output_s = os.path.join(path7_bracken, f"{sample_id}.diversity.s.txt")
            itm_path2 = os.path.join(itm_path, "itm_helper")

            with open(diversity_output_g, "a") as f:
                subprocess.run(["python", os.path.join(itm_path2, "alpha_diversity.py"), "-f", bracken_output_g, "-a", "Sh"], stdout=f)
                subprocess.run(["python", os.path.join(itm_path2, "alpha_diversity.py"), "-f", bracken_output_g, "-a", "BP"], stdout=f)
                subprocess.run(["python", os.path.join(itm_path2, "alpha_diversity.py"), "-f", bracken_output_g, "-a", "Si"], stdout=f)
                subprocess.run(["python", os.path.join(itm_path2, "alpha_diversity.py"), "-f", bracken_output_g, "-a", "ISi"], stdout=f)
                subprocess.run(["python", os.path.join(itm_path2, "alpha_diversity.py"), "-f", bracken_output_g, "-a", "F"], stdout=f)
            with open(diversity_output_s, "a") as f:
                subprocess.run(["python", os.path.join(itm_path2, "alpha_diversity.py"), "-f", bracken_output_s, "-a", "Sh"], stdout=f)
                subprocess.run(["python", os.path.join(itm_path2, "alpha_diversity.py"), "-f", bracken_output_s, "-a", "BP"], stdout=f)
                subprocess.run(["python", os.path.join(itm_path2, "alpha_diversity.py"), "-f", bracken_output_s, "-a", "Si"], stdout=f)
                subprocess.run(["python", os.path.join(itm_path2, "alpha_diversity.py"), "-f", bracken_output_s, "-a", "ISi"], stdout=f)
                subprocess.run(["python", os.path.join(itm_path2, "alpha_diversity.py"), "-f", bracken_output_s, "-a", "F"], stdout=f)

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Step 5: Taxonomic classification using Kraken2 for report")
    parser.add_argument("--path5_mr", type=str, help="Path to extracted microbiome reads")
    parser.add_argument("--path6_ku2", type=str, help="Path to Kraken2 outputs for report")
    parser.add_argument("--path7_bracken", type=str, help="Path for Bracken outputs")
    parser.add_argument("--db_ku", type=str, help="Path to Kraken2 database")
    parser.add_argument("--itm_path", type=str, help="Path to ITMtools")
    parser.add_argument("--num_threads", type=int, default=8, help="Number of threads")
    parser.add_argument("--batch_size", type=int, default=1, help="Number of samples to process simultaneously")
    parser.add_argument("--force", action="store_true", help="Force execution of downstream Kraken2 process")
    parser.add_argument("--se", action="store_true", help="Indicate single-end reads")
    args = parser.parse_args()

    # Call the function with provided arguments
    step5_kraken2_bvf(args.path5_mr, args.path6_ku2, args.path7_bracken, args.db_ku, args.itm_path, args.num_threads, args.batch_size, args.force, args.se)
