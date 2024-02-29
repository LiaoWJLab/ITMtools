import os
import subprocess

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
        if file.lower().endswith(".kraken.mpa.std.txt"):
            sample_id = file.replace(".kraken.mpa.std.txt", "")
            with open(os.path.join(path8_mpa, "1-sample_id.txt"), "a") as f:
                f.write(sample_id + "\n")
    subprocess.run(["sort", "-u", os.path.join(path8_mpa, "1-sample_id.txt"), "-o", os.path.join(path8_mpa, "1-sample_id.txt")])

    # Generate OTU tables
    levels = ["p", "f", "g", "s"]
    for level in levels:
        subprocess.run(["python3", os.path.join(itm_path, "itm_helper", "kraken2otu.py"), "--extension", "kraken.report.txt", "--inputfolder", path6_ku2, "--level", level, "--outdir", path8_mpa])

if __name__ == "__main__":
    import argparse
    
    parser = argparse.ArgumentParser(description="Step 6: Merge data to OTU and MPA formats")
    parser.add_argument("--path6_ku2", type=str, help="Path to Kraken2 outputs for report")
    parser.add_argument("--path8_mpa", type=str, help="Path to merged OTU and MPA data")
    parser.add_argument("--itm_path", type=str, help="Path to ITMtools")
    args = parser.parse_args()

    step6_merge_count2mpa(args.path6_ku2, args.path8_mpa, args.itm_path)
