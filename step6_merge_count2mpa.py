import os
import subprocess

def step6_merge_count2mpa(path6_ku2, path8_mpa, itm_path):
    """
    Merge data to OTU and MPA formats.

    This function combines Kraken2 MPA outputs, sorts and removes duplicates from sample IDs, and generates
    OTU tables at different taxonomic levels.

    Args:
        path6_ku2 (str): Path to Kraken2 outputs for report.
        path8_mpa (str): Path to OTU and MPA output.
        itm_path (str): Path to ITMtools.
    """
    # Create output directories if they do not exist
    os.makedirs(path8_mpa, exist_ok=True)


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


    # Combine standard MPA files
    mpa_std_files = [file for file in os.listdir(path6_ku2) if file.lower().endswith("mpa.std.txt")]
    if mpa_std_files:
        subprocess.run(["python", os.path.join(itm_path, "itm_helper", "combine_mpa.py"), "-i"] + [os.path.join(path6_ku2, file) for file in mpa_std_files] +
                       ["-o", os.path.join(path8_mpa, "2-combine_mpa_std.txt")])

    # Combine non-standard MPA files
    mpa_files = [file for file in os.listdir(path6_ku2) if file.lower().endswith("mpa.txt")]
    if mpa_files:
        subprocess.run(["python", os.path.join(itm_path, "itm_helper", "combine_mpa.py"), "-i"] + [os.path.join(path6_ku2, file) for file in mpa_files] +
                       ["-o", os.path.join(path8_mpa, "1-combine_mpa.txt")])

    # Process sample IDs
    for file in os.listdir(path6_ku2):
        if file.lower().endswith(".kraken.mpa.txt"):
            sample_id = file.replace(".kraken.mpa.txt", "")
            with open(os.path.join(path8_mpa, "1-sample_id.txt"), "a") as f:
                f.write(sample_id + "\n")
    subprocess.run(["sort", "-u", os.path.join(path8_mpa, "1-sample_id.txt"), "-o",
                    os.path.join(path8_mpa, "1-sample_id.txt")])

    # Generate OTU tables
    levels = ["p", "f", "g", "s"]
    for level in levels:
        subprocess.run(["python3", os.path.join(itm_path, "itm_helper", "kraken2otu.py"), "--extension", "kraken.report.txt",
                        "--inputfolder", path6_ku2, "--level", level, "--outdir", path8_mpa])

if __name__ == "__main__":
    import argparse
    
    parser = argparse.ArgumentParser(description="Step 6: Merge data to OTU and MPA formats")
    parser.add_argument("--path6_ku2", type=str, help="Path to Kraken2 outputs for report")
    parser.add_argument("--path8_mpa", type=str, help="Path to merged OTU and MPA data")
    parser.add_argument("--itm_path", type=str, help="Path to ITMtools")
    args = parser.parse_args()

    step6_merge_count2mpa(args.path6_ku2, args.path8_mpa, args.itm_path)
