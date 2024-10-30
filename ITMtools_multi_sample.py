import os
import subprocess
import argparse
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

def step1_fastq_qc(sample_id, path1_fastq, path2_fastp, num_threads=8, suffix1="_1.fastq.gz", force=False):
    """
    Preprocess FASTQ files using fastp.
    """
    # Create the output directory if it does not exist
    os.makedirs(path2_fastp, exist_ok=True)
    forward_file = os.path.join(path1_fastq, f"{sample_id}{suffix1}")
    reverse_file = os.path.join(path1_fastq, f"{forward_file.replace(suffix1, '_2.fastq.gz')}")
    output_forward = os.path.join(path2_fastp, f"{sample_id}_1.fastq.gz")
    output_reverse = os.path.join(path2_fastp, f"{sample_id}_2.fastq.gz")
    task_file = os.path.join(path2_fastp, f"{sample_id}.task.complete")

    if not force and os.path.exists(output_forward) and os.path.exists(output_reverse) and os.path.exists(task_file):
        print(f"Skipped: {forward_file}")
        print(f"Skipped: {reverse_file}")
        return

    subprocess.run(["fastp", "-i", forward_file, "-o", output_forward, "-I", reverse_file, "-O", output_reverse,
                    "-Q", "--thread", str(num_threads), "--length_required", "50", "--n_base_limit", "6", "--compression", "6",
                    "--html", f"{path2_fastp}/{sample_id}_fastp.html"])
    print(f"Processed: {forward_file}")
    print(f"Processed: {reverse_file}")
    open(task_file, "w").close()

def step2_remove_host_reads(sample_id, path2_fastp, path3_hr, db_bowtie2, num_threads=8, suffix1="_1.fastq.gz", force=False):
    """
    Remove host reads from preprocessed FASTQ files using Bowtie2.
    """
    # Create the output directory if it does not exist
    os.makedirs(path3_hr, exist_ok=True)

    print(f" >>>== Processing sample: {sample_id}")
    forward_file = os.path.join(path2_fastp, f"{sample_id}{suffix1}")
    reverse_file = os.path.join(path2_fastp, f"{forward_file.replace(suffix1, '_2.fastq.gz')}")
    output = os.path.join(path3_hr, f"{sample_id}_host_remove")
    output_R1 = f"{output}_R1.fastq.gz"
    output_R2 = f"{output}_R2.fastq.gz"
    task_file = os.path.join(path3_hr, f"{sample_id}.task.complete")

    if not force and os.path.exists(output_R1) and os.path.exists(task_file):

        print(f"Skipped: {output_R1}  and  {output_R2} , as they already exist.")
        print(f"Skipped: {sample_id} , as task already complete.")

        return

    subprocess.run(["bowtie2", "-p", str(num_threads), "-x", db_bowtie2, "-1", forward_file, "-2", reverse_file,
                "--un-conc-gz", output, "--no-unal"], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)

    os.rename(os.path.join(path3_hr, f"{output}.1"), os.path.join(path3_hr, output_R1))
    os.rename(os.path.join(path3_hr, f"{output}.2"), os.path.join(path3_hr, output_R2))
    open(task_file, "w").close()

def step3_kraken2(sample_id, path3_hr, path4_ku1, db_ku, itm_path, num_threads=8, force=False):
    """
    Perform taxonomic classification using Kraken2.

    Args:
        sample_id (str): Identifier for the sample.
        path3_hr (str): Path to host removed FASTQ files.
        path4_ku1 (str): Path to Kraken2 outputs.
        db_ku (str): Path to Kraken2 database.
        itm_path (str): Path to ITMtools.
        num_threads (int): Number of threads for Kraken2 analysis. Default is 8.
        force (bool): Whether to force execution of the step even if the output files exist. Default is False.
    """
    os.makedirs(path4_ku1, exist_ok=True)
    input_fq1 = os.path.join(path3_hr, f"{sample_id}_host_remove_R1.fastq.gz")
    input_fq2 = os.path.join(path3_hr, f"{sample_id}_host_remove_R2.fastq.gz")
    output_file = os.path.join(path4_ku1, f"{sample_id}.kraken.output.txt")
    report = os.path.join(path4_ku1, f"{sample_id}.kraken.report.txt")

    report_std = os.path.join(path4_ku1, f"{sample_id}.kraken.report.std.txt")

    mpa_output = os.path.join(path4_ku1, f"{sample_id}.kraken.mpa.txt")
    task_complete = os.path.join(path4_ku1, f"{sample_id}.task.complete")

    if not force and os.path.exists(task_complete) and os.path.getsize(report_std) > 0:
        print(f"{report_std} already exists, skipping...")
        return

    subprocess.run(["kraken2", "--db", db_ku, "--threads", str(num_threads), "--report-minimizer-data", "--report", report,
                    "--use-names", "--output", output_file, "--paired", input_fq1, input_fq2])

    subprocess.run(f"cut -f1-3,6-8 {report} > {report_std}", shell=True)

    subprocess.run(["python", os.path.join(itm_path, "itm_helper", "kreport2mpa.py"), "-r", report_std, "-o", mpa_output])
    open(task_complete, "w").close()


def step4_extract_microbiome_reads(sample_id, path3_hr, path4_ku1, path5_mr, itm_path, force=False):
    """
    Extract microbiome reads from Kraken2 output.

    Args:
        sample_id (str): Identifier for the sample.
        path3_hr (str): Path to host-removed FASTQ files.
        path4_ku1 (str): Path to Kraken2 outputs.
        path5_mr (str): Path to extracted microbiome reads.
        itm_path (str): Path to ITMtools.
        force (bool): Whether to force execution of the step even if the output files exist. Default is False.
    """
    # Create the output directory if it does not exist
    os.makedirs(path5_mr, exist_ok=True)
    TID1 = 2  # Bacteria
    TID2 = 10239  # Virus
    TID3 = 4751  # Fungi
    TID4 = 5794 # Protozoa
    TID5 = 2157 # Archaea
    TID6 = 9606 # Homo

    fastq_r1 = os.path.join(path3_hr, f"{sample_id}_host_remove_R1.fastq.gz")
    fastq_r2 = os.path.join(path3_hr, f"{sample_id}_host_remove_R2.fastq.gz")
    report_file = os.path.join(path4_ku1, f"{sample_id}.kraken.report.txt")
    kraken_output = os.path.join(path4_ku1, f"{sample_id}.kraken.output.txt")
    output_r1 = os.path.join(path5_mr, f"{sample_id}_mr_1.fastq")
    output_r2 = os.path.join(path5_mr, f"{sample_id}_mr_2.fastq")
    task_complete = os.path.join(path5_mr, f"{sample_id}.task.complete")

    if not force and os.path.exists(output_r1) and os.path.exists(task_complete):
        print(f"Skipping sample {sample_id} as result files already exist.")
        return

    subprocess.run(["python", os.path.join(itm_path, "itm_helper", "extract_kraken_reads.py"),
                    "-k", kraken_output, "-s1", fastq_r1, "-s2", fastq_r2, "-o", output_r1, "-o2", output_r2,
                    "-t", str(TID1), str(TID2), str(TID3), str(TID4), str(TID5), "--include-children", "-r", report_file,
                    "--include-parents"])

    # Compress the extracted microbiome reads
    with open(output_r1, 'rb') as f_in:
        with gzip.open(output_r1 + '.gz', 'wb') as f_out:
            f_out.writelines(f_in)
    os.remove(output_r1)  # Remove original file
    with open(output_r2, 'rb') as f_in:
        with gzip.open(output_r2 + '.gz', 'wb') as f_out:
            f_out.writelines(f_in)
    os.remove(output_r2)  # Remove original file

    open(task_complete, "w").close()


def step5_kraken2Bracken(sample_id, path5_mr, path6_ku2, path7_bracken, db_ku, itm_path, num_threads=8, force=False):
    """
    Perform taxonomic classification using Kraken2 for report.

    Args:
        sample_id (str): Identifier for the sample.
        path5_mr (str): Path to extracted microbiome reads.
        path6_ku2 (str): Path to Kraken2 outputs for report.
        path7_bracken (str): Path to Bracken results.
        db_ku (str): Path to Kraken2 database.
        itm_path (str): Path to ITMtools.
        num_threads (int): Number of threads.
        force (bool): Whether to force execution of the step even if the output files exist. Default is False.
    """
    os.makedirs(path6_ku2, exist_ok=True)
    os.makedirs(path7_bracken, exist_ok=True)
    faq_mr1 = os.path.join(path5_mr, f"{sample_id}_mr_1.fastq.gz")
    faq_mr2 = os.path.join(path5_mr, f"{sample_id}_mr_2.fastq.gz")
    kraken_report = os.path.join(path6_ku2, f"{sample_id}.kraken.report.txt")
    kraken_out = os.path.join(path6_ku2, f"{sample_id}.kraken.output.txt")

    report_std = os.path.join(path6_ku2, f"{sample_id}.kraken.report.std.txt")

    if not force and os.path.exists(kraken_out):
        print(f"Skipping sample {sample_id} as Kraken2 output already exists.")
        return

    subprocess.run(["kraken2", "--db", db_ku, "--threads", str(num_threads), "--paired", "--report-minimizer-data", "--report",
                    kraken_report, "--use-names", "--output", kraken_out, "--paired", faq_mr1, faq_mr2])

    subprocess.run(f"cut -f1-3,6-8 {kraken_report} > {report_std}", shell=True)

    mpa_output_std = os.path.join(path6_ku2, f"{sample_id}.kraken.mpa.std.txt")
    # mpa_output = os.path.join(path6_ku2, f"{sample_id}.kraken.mpa.txt")
    subprocess.run(["python", os.path.join(itm_path, "itm_helper", "kreport2mpa.py"), "-r", kraken_report, "-o", mpa_output_std])
    
    krona_output = os.path.join(path6_ku2, f"{sample_id}.krona.txt")
    
    subprocess.run(["python", os.path.join(itm_path, "itm_helper", "kreport2krona.py"), "-r", kraken_report, "-o", krona_output])

    # Run Bracken for abundance estimation
    bracken_output_s = os.path.join(path7_bracken, f"{sample_id}.s.bracken")
    bracken_output_g = os.path.join(path7_bracken, f"{sample_id}.g.bracken")
    bracken_output_f = os.path.join(path7_bracken, f"{sample_id}.f.bracken")
    bracken_output_o = os.path.join(path7_bracken, f"{sample_id}.o.bracken")
    subprocess.run(["bracken", "-d", db_ku, "-i", kraken_report, "-o", bracken_output_s, "-r", "100", "-l", "S", "-t", "2"])
    subprocess.run(["bracken", "-d", db_ku, "-i", kraken_report, "-o", bracken_output_g, "-r", "100", "-l", "G", "-t", "2"])
    subprocess.run(["bracken", "-d", db_ku, "-i", kraken_report, "-o", bracken_output_f, "-r", "100", "-l", "F", "-t", "2"])
    subprocess.run(["bracken", "-d", db_ku, "-i", kraken_report, "-o", bracken_output_o, "-r", "100", "-l", "O", "-t", "2"])
    
   
    # Calculate alpha diversity
    diversity_output_s = os.path.join(path7_bracken, f"{sample_id}.diversity.s.txt")
    with open(diversity_output_s, "w") as f:
     subprocess.run(["python", os.path.join(itm_path, "itm_helper", "alpha_diversity.py"), "-f", bracken_output_s, "-a", "Sh"], stdout=f)

    with open(diversity_output_s, "a") as f:
      subprocess.run(["python", os.path.join(itm_path, "itm_helper", "alpha_diversity.py"), "-f", bracken_output_s, "-a", "BP"], stdout=f)

    with open(diversity_output_s, "a") as f:
      subprocess.run(["python", os.path.join(itm_path, "itm_helper", "alpha_diversity.py"), "-f", bracken_output_s, "-a", "Si"], stdout=f)

    with open(diversity_output_s, "a") as f:
      subprocess.run(["python", os.path.join(itm_path, "itm_helper", "alpha_diversity.py"), "-f", bracken_output_s, "-a", "ISi"], stdout=f)

    with open(diversity_output_s, "a") as f:
      subprocess.run(["python", os.path.join(itm_path, "itm_helper", "alpha_diversity.py"), "-f", bracken_output_s, "-a", "F"], stdout=f)

    # Calculate alpha diversity
    diversity_output_g = os.path.join(path7_bracken, f"{sample_id}.diversity.g.txt")
    with open(diversity_output_g, "w") as f:
      subprocess.run(["python", os.path.join(itm_path, "itm_helper", "alpha_diversity.py"), "-f", bracken_output_g, "-a", "Sh"], stdout=f)

    with open(diversity_output_g, "a") as f:
      subprocess.run(["python", os.path.join(itm_path, "itm_helper", "alpha_diversity.py"), "-f", bracken_output_g, "-a", "BP"], stdout=f)

    with open(diversity_output_g, "a") as f:
      subprocess.run(["python", os.path.join(itm_path, "itm_helper", "alpha_diversity.py"), "-f", bracken_output_g, "-a", "Si"], stdout=f)

    with open(diversity_output_g, "a") as f:
      subprocess.run(["python", os.path.join(itm_path, "itm_helper", "alpha_diversity.py"), "-f", bracken_output_g, "-a", "ISi"], stdout=f)

    with open(diversity_output_g, "a") as f:
      subprocess.run(["python", os.path.join(itm_path, "itm_helper", "alpha_diversity.py"), "-f", bracken_output_g, "-a", "F"], stdout=f)


    # Mark task as complete
    open(os.path.join(path6_ku2, f"{sample_id}.task.complete"), "w").close()

def ITMtools_multiple_samples(db_bowtie2, db_ku, itm_path, path1_fastq, path2_fastp="./02-fastp", path3_hr="./03-hr", path4_ku1="./04-ku", path5_mr="./05-mr", path6_ku2="./06-ku2", path7_bracken="./07-bracken", num_threads=8, suffix1="_1.fastq.gz", force=False, batch=False):
    """
    Process all samples in a folder.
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

    sample_list = []

    for filename in os.listdir(path1_fastq):
        if filename.endswith(suffix1):
            sample_id = filename[:-len(suffix1)]  # Remove suffix to get sample_id

            # print_colorful_message(f">>>=== Processing sample {sample_id}", "red")

            forward_file = os.path.join(path1_fastq, f"{sample_id}{suffix1}")
            reverse_file = os.path.join(path1_fastq, f"{forward_file.replace(suffix1, '_2.fastq.gz')}")

            # Check if both forward and reverse files exist
            if not os.path.exists(forward_file) or not os.path.exists(reverse_file):
                print_colorful_message(f"  Skipping sample {sample_id} due to missing data.", "yellow")
                continue

                # Check if any files were found and added to the list
            if not sample_list:
               print_colorful_message("No valid sample files found. Please check the directory and file suffix.", "red")
               return  # Optionally return or raise an exception if the workflow should not continue

            sample_list.append((sample_id, forward_file, reverse_file))
            random.shuffle(sample_list)
            # print(sample_list)
    if batch:
        # Process all samples together
        # Step 1: Preprocess FASTQ files
        print_colorful_message(f">>> Step-1 Preprocessing FASTQ files...", "white")
        for sample_id, forward_file, reverse_file in sample_list:
            step1_fastq_qc(sample_id, path1_fastq, path2_fastp, num_threads, suffix1, force=force)
        print("  ")

        # Step 2: Remove host reads
        print_colorful_message(f">>> Step-2 Removing host reads...", "white")
        for sample_id, _, _ in sample_list:
            step2_remove_host_reads(sample_id, path2_fastp, path3_hr, db_bowtie2, num_threads, suffix1, force=force)
        print("  ")

        # Step 3: Perform taxonomic classification using Kraken2
        print_colorful_message(f">>> Step-3 Performing taxonomic classification using Kraken2...", "white")
        for sample_id, _, _ in sample_list:
            print(f" >>>== Processing sample: {sample_id}")
            print(" ")
            step3_kraken2(sample_id, path3_hr, path4_ku1, db_ku, itm_path, num_threads, force=force)
        print("  ")

        # Step 4: Extract microbiome reads
        print_colorful_message(f">>> Step-4 Extracting microbiome reads...", "white")
        for sample_id, _, _ in sample_list:
            print(f" >>>== Processing sample: {sample_id}")
            print(" ")
            step4_extract_microbiome_reads(sample_id, path3_hr, path4_ku1, path5_mr, itm_path, force=force)
        print("  ")

        # Step 5: Perform taxonomic classification using Kraken2 for report
        print_colorful_message(f">>> Step-5 Performing taxonomic classification using Kraken2 for bacterial, virus, and fungi...", "white")
        for sample_id, _, _ in sample_list:
            print(f" >>>== Processing sample: {sample_id}")
            print(" ")
            step5_kraken2Bracken(sample_id, path5_mr, path6_ku2, path7_bracken, db_ku, itm_path, num_threads, force=force)
        print("  ")
    else:
        # Process each sample individually
        for sample_id, forward_file, reverse_file in sample_list:
            
            print("  ")
            print_colorful_message(f">>>>>>>  Processing sample {sample_id}  <<<<<<<", "red")
            print("  ")
            # Step 1: Preprocess FASTQ files
            print_colorful_message(f">>> Step-1 Preprocessing FASTQ files for sample {sample_id}...", "white")
            step1_fastq_qc(sample_id, path1_fastq, path2_fastp, num_threads, suffix1, force=force)
            print("  ")

            # Step 2: Remove host reads
            print_colorful_message(f">>> Step-2 Removing host reads for sample {sample_id}...", "white")
            step2_remove_host_reads(sample_id, path2_fastp, path3_hr, db_bowtie2, num_threads, suffix1, force=force)
            print("  ")

            # Step 3: Perform taxonomic classification using Kraken2
            print_colorful_message(f">>> Step-3 Performing taxonomic classification using Kraken2 for sample {sample_id}...", "white")
            step3_kraken2(sample_id, path3_hr, path4_ku1, db_ku, itm_path, num_threads, force=force)
            print("  ")

            # Step 4: Extract microbiome reads
            print_colorful_message(f">>> Step-4 Extracting microbiome reads for sample {sample_id}...", "white")
            step4_extract_microbiome_reads(sample_id, path3_hr, path4_ku1, path5_mr, itm_path, force=force)
            print("  ")

            # Step 5: Perform taxonomic classification using Kraken2 for report
            print_colorful_message(f">>> Step-5 Performing taxonomic classification of microbiome using Kraken2 for sample {sample_id}...", "white")
            step5_kraken2Bracken(sample_id, path5_mr, path6_ku2, path7_bracken, db_ku, itm_path, num_threads, force=force)
            print("  ")
            
            print_colorful_message(f"======= Finished processing sample {sample_id} =======", "white")
            print("  ")
            print("  ")
            print("  ")

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Intratumoral Microbiome Analysis Pipeline")
    parser.add_argument("--db_bowtie2", help="Path to Bowtie2 database.")
    parser.add_argument("--db_ku", help="Path to Kraken2 database.")
    parser.add_argument("--itm_path", help="Path to the Intratumoral Microbiome Analysis Toolkit.")
    parser.add_argument("--path1_fastq", help="Path to the folder containing raw FASTQ files.")
    parser.add_argument("--path2_fastp", default="./02-fastp", help="Path to preprocessed FASTQ files. Default is './02-fastp'.")
    parser.add_argument("--path3_hr", default="./03-hr", help="Path to host removed FASTQ files. Default is './03-hr'.")
    parser.add_argument("--path4_ku1", default="./04-ku", help="Path to Kraken2 output. Default is './04-ku'.")
    parser.add_argument("--path5_mr", default="./05-mr", help="Path to microbiome reads extracted from Kraken2 output. Default is './05-mr'.")
    parser.add_argument("--path6_ku2", default="./06-ku2", help="Path to Kraken2 output for report. Default is './06-ku2'.")
    parser.add_argument("--path7_bracken", default="./07-bracken", help="Path to Bracken output. Default is './07-bracken'.")
    parser.add_argument("--num_threads", type=int, default=8, help="Number of threads to run all steps. Default is 8.")
    parser.add_argument("--suffix1", default="_1.fastq.gz", help="Suffix of the forward reads file. Default is '_1.fastq.gz'.")
    parser.add_argument("--force", action="store_true", help="Force execution of all steps even if the output files exist. Default is False.")
    parser.add_argument("--batch", action="store_true", help="Process all samples together.")
    args = parser.parse_args()


    ITMtools_multiple_samples(args.db_bowtie2, args.db_ku, args.itm_path, args.path1_fastq, args.path2_fastp, args.path3_hr, args.path4_ku1, args.path5_mr, args.path6_ku2, args.path7_bracken,  args.num_threads, args.suffix1, args.force, args.batch)
