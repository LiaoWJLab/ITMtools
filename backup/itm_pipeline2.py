import os
import subprocess

def step1_fastq_qc(path1_fastq, path2_fastp, num_threads=8, suffix1="_1.fastq.gz"):
    """
    Preprocess FASTQ files using fastp.

    Args:
        path1_fastq (str): Path to raw FASTQ files.
        path2_fastp (str): Path to preprocessed FASTQ files.
        num_threads (int): Number of threads for fastp. Default is 8.
        suffix1 (str): Suffix of the forward reads file. Default is "_1.fastq.gz".
    """
    # Create the output directory if it does not exist
    os.makedirs(path2_fastp, exist_ok=True)
    fastq_files = os.listdir(path1_fastq)
    total_files = len(fastq_files)
    processed_count = 0

    for file in fastq_files:
        if file.endswith(suffix1):
            forward_file = os.path.join(path1_fastq, file)
            reverse_file = os.path.join(path1_fastq, file.replace(suffix1, "_2.fastq.gz"))
            sample_id = file.replace(suffix1, "")
            output_forward = os.path.join(path2_fastp, f"{sample_id}_1.fastq.gz")
            output_reverse = os.path.join(path2_fastp, f"{sample_id}_2.fastq.gz")
            task_file = os.path.join(path2_fastp, f"{sample_id}.task.complete")

            if os.path.exists(output_forward) and os.path.exists(task_file):
                print(f"Skipped: {forward_file}")
                print(f"Skipped: {reverse_file}")
                continue

            subprocess.run(["fastp", "-i", forward_file, "-o", output_forward, "-I", reverse_file, "-O", output_reverse,
                            "-Q", "--thread", str(num_threads), "--length_required", "50", "--n_base_limit", "6", "--compression", "6",
                            "--html", f"{path2_fastp}/{sample_id}_fastp.html"])
            print(f"Processing {processed_count}/{total_files}: {sample_id}")
            open(task_file, "w").close()
            processed_count += 1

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
    # Create the output directory if it does not exist
    os.makedirs(path3_hr, exist_ok=True)

    files = sorted(os.listdir(path2_fastp), reverse=True)
    total_files = len(files)

    for index, file in enumerate(files, start=1):
        if not file.endswith(suffix1):
            print(f"Skipping file {file}: Incorrect suffix. Please provide files with suffix '{suffix1}'.")
            continue

        print(f"Processing file {index} of {total_files}: {file}")

        filename_no_extension = file[:-len(suffix1)]
        sample_id = filename_no_extension.split("_")[0]
        output = f"{sample_id}_host_remove"
        output_R1 = f"{output}_R1.fastq.gz"
        output_R2 = f"{output}_R2.fastq.gz"

        if os.path.exists(os.path.join(path3_hr, output_R1)) and os.path.exists(os.path.join(path3_hr, output_R2)):
            print(f"Skipped: {output_R1} and {output_R2} as they already exist.")
            continue

        input_R2 = os.path.join(path2_fastp, f"{filename_no_extension}_2.fastq.gz")

        subprocess.run(["bowtie2", "-p", str(num_threads), "-x", db_bowtie2, "-1", os.path.join(path2_fastp, file), "-2", input_R2,
                        "--un-conc-gz", os.path.join(path3_hr, output), "--no-unal"])

        os.rename(os.path.join(path3_hr, f"{output}.1"), os.path.join(path3_hr, output_R1))
        os.rename(os.path.join(path3_hr, f"{output}.2"), os.path.join(path3_hr, output_R2))

def step3_kraken2(path3_hr, path4_ku1, db_ku, itm_path, num_threads=8):
    """
    Perform taxonomic classification using Kraken2.

    Args:
        path3_hr (str): Path to host removed FASTQ files.
        path4_ku1 (str): Path to Kraken2 outputs.
        db_ku (str): Path to Kraken2 database.
        itm_path (str): Path to ITMtools.
        num_threads (int): Number of threads for Kraken2 analysis. Default is 8.

    """
    os.makedirs(path4_ku1, exist_ok=True)

    files = os.listdir(path3_hr)
    total_files = len(files)
    current_file = 0

    for file in files:
        if not file.endswith("_host_remove_R1.fastq.gz"):
            continue

        current_file += 1
        print(f"Processing file {current_file} of {total_files}: {file}")

        sample_id = file[:-len("_host_remove_R1.fastq.gz")]
        input_fq1 = os.path.join(path3_hr, f"{sample_id}_host_remove_R1.fastq.gz")
        input_fq2 = os.path.join(path3_hr, f"{sample_id}_host_remove_R2.fastq.gz")
        output_file = os.path.join(path4_ku1, f"{sample_id}.kraken.output.txt")
        report = os.path.join(path4_ku1, f"{sample_id}.kraken.report.txt")
        report_std = os.path.join(path4_ku1, f"{sample_id}.kraken.report.std.txt")
        mpa_output = os.path.join(path4_ku1, f"{sample_id}.kraken.mpa.txt")
        task_complete = os.path.join(path4_ku1, f"{sample_id}.task_complete")

        if os.path.exists(task_complete) and os.path.getsize(report_std) > 0:
            print(f"{report_std} already exists, skipping...")
        else:
            print(f"Running Kraken2 for taxonomic classification on sample {sample_id}...")
            subprocess.run(["kraken2", "--db", db_ku, "--threads", str(num_threads), "--report-minimizer-data", "--report", report,
                            "--use-names", "--output", output_file, "--paired", input_fq1, input_fq2])
            print("Processing Kraken report...")
            subprocess.run(["cut", "-f1-3,6-8", report, ">", report_std])
            print("Converting Kraken report to MPA format...")
            subprocess.run(["python", os.path.join(itm_path, "itm_helper", "kreport2mpa.py"), "-r", report_std, "-o", mpa_output])
            open(task_complete, "w").close()

    print("Kraken2 taxonomic classification completed.")

def step4_extract_microbiome_reads(path3_hr, path4_ku1, path5_mr, itm_path):
    """
    Extract microbiome reads from Kraken2 output.

    Args:
        path3_hr (str): Path to host-removed FASTQ files.
        path4_ku1 (str): Path to Kraken2 outputs.
        path5_mr (str): Path to extracted microbiome reads.
        itm_path (str): Path to ITMtools.

    """
    TID1 = 2  # Bacteria
    TID2 = 10239  # Virus
    TID3 = 4751  # Fungi

    print("Extracting microbiome reads using extract_kraken_reads.py from KrakenTools: https://github.com/jenniferlu717/KrakenTools")

    fastq_files = [file for file in os.listdir(path3_hr) if file.endswith("_host_remove_R1.fastq.gz")]

    for fastq_r1 in fastq_files:
        sample_id = fastq_r1.replace("_host_remove_R1.fastq.gz", "")
        fastq_r2 = os.path.join(path3_hr, f"{sample_id}_host_remove_R2.fastq.gz")
        report_file = os.path.join(path4_ku1, f"{sample_id}.kraken.report.txt")
        kraken_output = os.path.join(path4_ku1, f"{sample_id}.kraken.output.txt")
        output_r1 = os.path.join(path5_mr, f"{sample_id}_mr_1.fastq")
        output_r2 = os.path.join(path5_mr, f"{sample_id}_mr_2.fastq")
        task_complete = os.path.join(path5_mr, f"{sample_id}.task_complete")

        if os.path.exists(output_r1) and os.path.exists(task_complete):
            print(f"Skipping sample {sample_id} as result files already exist.")
        else:
            subprocess.run(["python", os.path.join(itm_path, "itm_helper", "extract_kraken_reads.py"),
                            "-k", kraken_output, "-s1", fastq_r1, "-s2", fastq_r2, "-o", output_r1, "-o2", output_r2,
                            "-t", str(TID1), str(TID2), str(TID3), "--include-children", "-r", report_file,
                            "--include-parents"])
            open(task_complete, "w").close()

def step5_kraken2_bvf(path5_mr, path6_ku2, db_ku, itm_path, num_threads=8):
    """
    Perform taxonomic classification using Kraken2 for report.
    
    This function takes microbiome reads extracted from the host-removed reads, performs taxonomic classification
    using Kraken2, and generates reports in various formats.

    Args:
        path5_mr (str): Path to extracted microbiome reads.
        path6_ku2 (str): Path to Kraken2 outputs for report.
        db_ku (str): Path to Kraken2 database.
        itm_path (str): Path to ITMtools.
        num_threads (int): Number of threads.

    """
    os.makedirs(path6_ku2, exist_ok=True)
    for filepath in os.listdir(path5_mr):
        if not filepath.endswith("_mr_1.fastq"):
            continue
        sample_id = filepath.replace("_mr_1.fastq", "")
        faq_mr1 = os.path.join(path5_mr, f"{sample_id}_mr_1.fastq")
        faq_mr2 = os.path.join(path5_mr, f"{sample_id}_mr_2.fastq")
        kraken_report = os.path.join(path6_ku2, f"{sample_id}.kraken.report.txt")
        kraken_out = os.path.join(path6_ku2, f"{sample_id}.kraken.output.txt")
        if os.path.exists(kraken_out):
            print(f"Skipping sample {sample_id} as Kraken2 output already exists.")
            continue
        subprocess.run(["kraken2", "--db", db_ku, "--threads", str(num_threads), "--paired", "--report-minimizer-data", "--report",
                        kraken_report, "--use-names", "--output", kraken_out, "--paired", faq_mr1, faq_mr2])
        mpa_output = os.path.join(path6_ku2, f"{sample_id}.kraken.mpa.txt")
        subprocess.run(["python", os.path.join(itm_path, "itm_helper", "kreport2mpa.py"), "-r", kraken_report, "-o", mpa_output])
        krona_output = os.path.join(path6_ku2, f"{sample_id}.krona.txt")
        subprocess.run(["python", os.path.join(itm_path, "itm_helper", "kreport2krona.py"), "-r", kraken_report, "-o", krona_output])

def step6_generate_report(path4_ku1, path6_ku2, path7_r, itm_path):
    """
    Generate final report from Kraken2 outputs.

    Args:
        path4_ku1 (str): Path to Kraken2 outputs.
        path6_ku2 (str): Path to Kraken2 outputs for report.
        path7_r (str): Path to save final reports.
        itm_path (str): Path to ITMtools.

    """
    os.makedirs(path7_r, exist_ok=True)
    samples = set()
    samples.update([f.split(".")[0] for f in os.listdir(path4_ku1)])
    samples.update([f.split(".")[0] for f in os.listdir(path6_ku2)])

    for sample_id in samples:
        k1_report = os.path.join(path4_ku1, f"{sample_id}.kraken.report.std.txt")
        k2_report = os.path.join(path6_ku2, f"{sample_id}.kraken.report.txt")
        mpa_report = os.path.join(path6_ku2, f"{sample_id}.kraken.mpa.txt")
        krona_report = os.path.join(path6_ku2, f"{sample_id}.krona.txt")
        summary_report = os.path.join(path7_r, f"{sample_id}.summary.txt")

        if not os.path.exists(k1_report):
            print(f"Kraken2 report for sample {sample_id} missing.")
            continue

        subprocess.run(["python", os.path.join(itm_path, "itm_helper", "merge_kraken_reports.py"), "-k1", k1_report, "-k2", k2_report,
                        "-m", mpa_report, "-o", summary_report, "-o2", krona_report])

def main():
    # Define paths and parameters
    path1_fastq = "path_to_raw_fastq_files"
    path2_fastp = "path_to_preprocessed_fastq_files"
    path3_hr = "path_to_host_removed_fastq_files"
    path4_ku1 = "path_to_kraken2_outputs"
    path5_mr = "path_to_microbiome_reads"
    path6_ku2 = "path_to_kraken2_outputs_for_report"
    path7_r = "path_to_save_final_reports"
    db_bowtie2 = "path_to_bowtie2_database"
    db_ku = "path_to_kraken2_database"
    itm_path = "path_to_ITMtools"
    num_threads = 8

    # Step 1: Preprocess FASTQ files
    step1_fastq_qc(path1_fastq, path2_fastp, num_threads)

    # Step 2: Remove host reads
    step2_remove_host_reads(path2_fastp, path3_hr, db_bowtie2, num_threads)

    # Step 3: Perform taxonomic classification using Kraken2
    step3_kraken2(path3_hr, path4_ku1, db_ku, itm_path, num_threads)

    # Step 4: Extract microbiome reads
    step4_extract_microbiome_reads(path3_hr, path4_ku1, path5_mr, itm_path)

    # Step 5: Perform taxonomic classification using Kraken2 for report
    step5_kraken2_bvf(path5_mr, path6_ku2, db_ku, itm_path, num_threads)

    # Step 6: Generate final report
    step6_generate_report(path4_ku1, path6_ku2, path7_r, itm_path)

# Run the main function
if __name__ == "__main__":
    main()
