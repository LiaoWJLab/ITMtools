

import os
import subprocess

def itm_pipeline(path1_fastq, path2_fastp, path3_hr, path4_ku1, path5_mr, path6_ku2, db_bowtie2, db_ku, itm_path, num_threads=8):
    """
    Integrated pipeline (ITMtools) for processing FASTQ files.

    Args:
        path1_fastq (str): Path to raw FASTQ files.
        path2_fastp (str): Path to preprocessed FASTQ files.
        path3_hr (str): Path to host-removed FASTQ files.
        path4_ku1 (str): Path to Kraken2 outputs for host-removed FASTQ files.
        path5_mr (str): Path to extracted microbiome reads.
        path6_ku2 (str): Path to Kraken2 outputs for microbiome reads.
        db_bowtie2 (str): Path to Bowtie2 database.
        db_ku (str): Path to Kraken2 database.
        itm_path (str): Path to ITMtools.
        num_threads (int): Number of threads. Default is 8.
    """
    # Step 1: Preprocess FASTQ files using fastp
    print("Step 1: Preprocessing FASTQ files using fastp...")
    step1_fastq_qc(path1_fastq, path2_fastp, num_threads=num_threads)
    print("Step 1 completed.")
    
    # Step 2: Remove host reads using Bowtie2
    print("Step 2: Removing host reads using Bowtie2...")
    step2_remove_host_reads(path2_fastp, path3_hr, db_bowtie2, num_threads=num_threads)
    print("Step 2 completed.")
    
    # Step 3: Perform taxonomic classification using Kraken2 on host-removed reads
    print("Step 3: Performing taxonomic classification using Kraken2...")
    step3_kraken2(path3_hr, path4_ku1, db_ku, itm_path, num_threads=num_threads)
    print("Step 3 completed.")
    
    # Step 4: Extract microbiome reads from Kraken2 output
    print("Step 4: Extracting microbiome reads from Kraken2 output...")
    step4_extract_microbiome_reads(path3_hr, path4_ku1, path5_mr, itm_path)
    print("Step 4 completed.")
    
    # Step 5: Perform taxonomic classification using Kraken2 on microbiome reads for report
    print("Step 5: Performing taxonomic classification using Kraken2 for report...")
    step5_kraken2_bvf(path5_mr, path6_ku2, db_ku, itm_path, num_threads=num_threads)
    print("Step 5 completed.")

if __name__ == "__main__":
    import argparse
    
    parser = argparse.ArgumentParser(description="Integrated Pipeline for Processing FASTQ files")
    parser.add_argument("--path1_fastq", type=str, help="Path to raw FASTQ files")
    parser.add_argument("--path2_fastp", type=str, help="Path to preprocessed FASTQ files")
    parser.add_argument("--path3_hr", type=str, help="Path to host-removed FASTQ files")
    parser.add_argument("--path4_ku1", type=str, help="Path to Kraken2 outputs for host-removed FASTQ files")
    parser.add_argument("--path5_mr", type=str, help="Path to extracted microbiome reads")
    parser.add_argument("--path6_ku2", type=str, help="Path to Kraken2 outputs for microbiome reads")
    parser.add_argument("--db_bowtie2", type=str, help="Path to Bowtie2 database")
    parser.add_argument("--db_ku", type=str, help="Path to Kraken2 database")
    parser.add_argument("--itm_path", type=str, help="Path to ITMtools")
    parser.add_argument("--num_threads", type=int, default=8, help="Number of threads")
    args = parser.parse_args()

    itm_pipeline(args.path1_fastq, args.path2_fastp, args.path3_hr, args.path4_ku1, args.path5_mr, args.path6_ku2, args.db_bowtie2, args.db_ku, args.itm_path, args.num_threads)
