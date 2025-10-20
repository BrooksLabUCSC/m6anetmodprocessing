import matplotlib.pyplot as plt
import numpy as np
import os
import csv
import logging
from typing import Dict, List

# Constant values
READ_THRESHOLD = 20
MOD_PROB_THRESHOLD = 0.9

def parse_bed_file(bed_file: str) -> Dict[str, List[int]]:
    """Parses a BED file to extract cumulative exon edges for each transcript, excluding the first and last exons."""
    c, d = 0, 0
    isotoexonedges = {}
    with open(bed_file, 'r') as bed:
        for line in bed:
            if line.startswith('#') or line.strip() == "":
                continue
            fields = line.strip().split('\t')
            if len(fields) < 12:
                logging.warning(f"Skipping line due to insufficient columns: {line.strip()}")
                continue
            transcript_id = fields[3]
            try:
                exon_sizes = list(map(int, fields[10].rstrip(',').split(',')))
                exon_starts = list(map(int, fields[11].rstrip(',').split(',')))
            except ValueError:
                logging.warning(f"Skipping line due to invalid exon sizes: {line.strip()}")
                continue
            d += 1
            # Exclude the first and last exons
            # if len(exon_sizes) > 2:
            if len(exon_sizes) > 1:
                c += 1
                cumulative_position = 0
                exon_edges = [0,] #exon edge list to start with 0.
                # for i in range(1, len(exon_sizes) - 1):  # Skip first and last exons
                # # for i in range(0,len(exon_sizes)):  # Skip first and last exons
                #     exon_edges.append(cumulative_position)  # Start of exon
                #     cumulative_position += exon_sizes[i]  # Move to the end of the exon
                #     exon_edges.append(cumulative_position)  # End of exon
                for i in range(len(exon_sizes)):
                    cumulative_position += exon_sizes[i]
                    exon_edges.append(cumulative_position)

                ##exon_sizes = [30, 40, 50, 60]
                ##og method (lines 38-42)
                ##exon_edges = [0,40,40,90]
                ##new method
                ##exon_edges = [30, 70, 120]
                isotoexonedges[transcript_id] = exon_edges
            # else:
            #     logging.warning(f"Skipping transcript {transcript_id} with less than 3 exons")
    print(c/d, c, d)
    return isotoexonedges

def process_sample_data(sample_file: str, isotoexonedges: Dict[str, List[int]], read_threshold: int, mod_prob_threshold: float) -> List[List[float]]:
    """Processes m6A data to calculate modification probabilities relative to exon edges."""
    # exonsizebins = [0,100,200,300,400,500,600,800,1000]
    # exonsizebins = [0,100,200,300]
    # exonsizebins = [0,100,200,300,600]
    # exonsizebins = [0,100,200,300,400,500,600,1000]
    exonsizebins = [600,800,1000]
    # combined_relative_mod_values = [[] for _ in range(2001)]
    all_bin_mod_values = [[[] for _ in range(2001)] for i in range(len(exonsizebins))]
    with open(sample_file, 'r') as m6a:
        csv_reader = csv.reader(m6a)
        next(csv_reader)  # Skip header row if present
        for row in csv_reader:
            try:
                transcript_id = row[0]
                position = int(row[1])
                read_count = int(row[2])
                mod_prob = float(row[3])
                if read_count > read_threshold and transcript_id in isotoexonedges:
                    # Calculate signed distances to exon edges
                    myexonedges = isotoexonedges[transcript_id]
                    distances = [position - edge for edge in myexonedges]
                    closest_distance = min(distances, key=abs)  # Find the closest distance
                    distindex = distances.index(closest_distance)
                    ###new ccheck for whether pos is in first or last exon
                    infirstlast = False
                    if (distindex == 1 and closest_distance < 0) or (distindex == 0 and closest_distance >= 0): #in first exon
                        infirstlast = True
                    if (distindex == len(distances) - 2 and closest_distance >= 0) or (distindex == len(distances) - 1):
                        infirstlast = True
                    
                    # if not infirstlast: #internal exons
                    if infirstlast: #only first + last exons, remove internal
                        if closest_distance >= 0:
                            exonedgeindexes = [distindex, distindex + 1]
                        elif closest_distance < 0:
                            exonedgeindexes = [distindex -1, distindex]
                        exonsize =  myexonedges[exonedgeindexes[1]] - myexonedges[exonedgeindexes[0]]
                        mybinindex = -1
                        for index in range(len(exonsizebins) - 1):
                            if exonsizebins[index] <= exonsize < exonsizebins[index + 1]:
                                mybinindex = index
                        if exonsize >= exonsizebins[-1]: mybinindex = len(exonsizebins) - 1
                        if exonsize > 600: print(exonsize, mybinindex)
                        #print(exonsize, mybinindex)
                        if -1000 <= closest_distance <= 1000 and mybinindex >= 0:
                            modposindex = closest_distance + 1000  # Map -1000 to 1000 -> index 0 to 2000
                            thresholded_value = 1 if mod_prob >= mod_prob_threshold else 0
                            all_bin_mod_values[mybinindex][modposindex].append(thresholded_value)

                    # if distindex == 0 and closest_distance < 0: #in first exon
                    #     continue
                    # if distindex == len(distances) - 1 and closest_distance > 0: #in last exon
                    #     continue
                    # if not (distindex == 0 and closest_distance < 0) and not(distindex == len(distances) - 1 and closest_distance > 0):
                    #     continue
                    # if -1000 <= closest_distance <= 1000:
                    #     index = closest_distance + 1000  # Map -1000 to 1000 -> index 0 to 2000
                    #     thresholded_value = 1 if mod_prob >= mod_prob_threshold else 0
                    #     combined_relative_mod_values[index].append(thresholded_value)
            except (ValueError, IndexError) as e:
                logging.warning(f"Skipping row due to error: {row}. Error: {e}")
    return all_bin_mod_values#combined_relative_mod_values

def calculate_relative_means(all_bin_mod_values: List[List[List[float]]]) -> List[List[float]]:
    """Calculates mean modification probabilities for each relative position."""
    all_bin_rel_means = []
    for one_bin_values in all_bin_mod_values:
        relative_means = []
        for values in one_bin_values:
            if values:
                # relative_means.append(sum(values) / len(values))
                relative_means.append(len(values))
            else:
                relative_means.append(0)
        all_bin_rel_means.append(relative_means)
    return all_bin_rel_means

def bin_data(all_relative_means: List[List[float]], bin_size: int) -> List[List[float]]:
    """Bins the data into specified bin size for smoothing."""
    all_bin_data = []
    for relative_means in all_relative_means:
        binned_means = []
        for i in range(0, len(relative_means), bin_size):
            bin_values = relative_means[i:i+bin_size]
            binned_means.append(sum(bin_values) / len(bin_values))
        all_bin_data.append(binned_means)
    return all_bin_data

# def plot_paired_subplot(dataset_name: str, pair_name: str, control_means: List[float], lps_means: List[float], bin_size: int = 10):
#     """Plots paired subplots for Control and LPS data for comparison."""
#     fig, axes = plt.subplots(1, 2, figsize=(16, 6), sharey=True)

#     x_positions = np.arange(-1000, 1001, bin_size)

#     binned_control_means = bin_data(control_means, bin_size)
#     binned_lps_means = bin_data(lps_means, bin_size)
#     bin_labels = ['0-100', '100-200', '200-300', '300-400, '400-500', '500-600', '600-800']


def plot_paired_subplot(dataset_name: str, pair_name: str, control_means: List[List[float]], lps_means: List[List[float]], bin_size: int = 10):
    """Plots paired subplots for Control and LPS data for comparison with multiple bin categories."""
    fig, axes = plt.subplots(1, 2, figsize=(16, 6), sharey=True)
    
    x_positions = np.arange(-1000, 1001, bin_size)
    colors = ['#1f77b4', '#ff7f0e', '#2ca02c', '#d62728', '#9467bd', 
              '#8c564b', '#e377c2', '#7f7f7f', '#bcbd22', '#17becf']  
    # bin_labels = ['0-100', '100-200', '200-300', '300-400', '400-500', 
                #  '500-600', '600-800', '800-1000', '>1000']
    # bin_labels = ['0-100', '100-200', '200-300', '300+']
    # bin_labels = ['0-100', '100-200', '200-300', '300-600', '600+']
    # bin_labels = ['0-100', '100-200', '200-300', '300-400', '400-500',
                    # '500-600','600-800', '>1000']
    bin_labels = ['600-800', '800-1000', '1000+']
    binned_control_means = bin_data(control_means, bin_size)
    binned_lps_means = bin_data(lps_means, bin_size)
    
    # Plot Control
    for i, (means, color) in enumerate(zip(binned_control_means, colors)):
        axes[0].plot(x_positions, means, label=f"Exon size {bin_labels[i]}", 
                    linewidth=2, color=color, alpha=0.7)

    # Plot LPS
    for i, (means, color) in enumerate(zip(binned_lps_means, colors)):
        axes[1].plot(x_positions, means, label=f"Exon size {bin_labels[i]}", 
                    linewidth=2, color=color, alpha=0.7)
    # Plot Control
    # axes[0].plot(x_positions, binned_control_means, label="Control", linewidth=2, color="blue")
    axes[0].axvline(0, color='red', linestyle='--', label='Exon Edge')
    axes[0].set_xlabel("Distance to Closest Exon Edge", fontsize=14)
    axes[0].set_ylabel("Number of modifiable positions", fontsize=14)
    # axes[0].set_ylabel("Fraction of Mods above Threshold Control", fontsize=14)
    axes[0].set_title(f"Relative Modification Probabilities (Control)", fontsize=16)
    axes[0].grid(True, linestyle='--', alpha=0.6)
    # axes[0].set_ylim(0, 0.20)  # Zoom y-axis to 0-0.20
    axes[0].set_xlim(-500, 500)  # Zoom x-axis to -250 to 250
    # axes[0].legend(fontsize=10, loc='upper left', bbox_to_anchor=(0.98, 0.98))
    axes[0].tick_params(axis='both', which='major', labelsize=14)  # Larger tick labels

    # Plot LPS
    # axes[1].plot(x_positions, binned_lps_means, label="LPS", linewidth=2, color="orange")
    axes[1].axvline(0, color='red', linestyle='--', label='Exon Edge')
    axes[1].set_xlabel("Distance to Closest Exon Edge", fontsize=14)
    axes[1].set_ylabel("Number of modifiable positions", fontsize=14)
    # axes[1].set_ylabel("Fraction of Mods above Threshold (LPS)", fontsize=14)
    axes[1].set_title(f"Relative Modification Probabilities (LPS)", fontsize=16)
    axes[1].grid(True, linestyle='--', alpha=0.6)
    # axes[1].set_ylim(0, 0.20)  # Zoom y-axis to 0-0.20
    axes[1].set_xlim(-500, 500)  # Zoom x-axis to -250 to 250
    axes[1].legend(fontsize=10, loc='upper right', bbox_to_anchor=(0.98, 0.98))
    axes[1].tick_params(axis='both', which='major', labelsize=14)  # Larger tick labels

    plt.suptitle(f"{dataset_name} - {pair_name}", fontsize=18)
    # output_file = f"{dataset_name}_{pair_name}_relative_mod_coverage_new_binsonly_firstandlastexons_updated_2.png"
    # output_file = f"{dataset_name}_{pair_name}_relative_mod_converage_with_all_exons.png"
    # output_file = f"{dataset_name}_{pair_name}_relative_mod_positions_new_bins_with_only_internal_exons_updated.png"
    # output_file = f"{dataset_name}_{pair_name}_relative_internal_exons_binned_updated_1.png"
    # output_file = f"{dataset_name}_{pair_name}_modcov_binned_internal_600upbins.png"
    output_file = f"{dataset_name}_{pair_name}_modcov_binned_firstlast_600upbins.png"
    # output_file = f"{dataset_name}_{pair_name}_modvals_binned_internal_600upbins.png"
    # output_file = f"{dataset_name}_{pair_name}_modvals_binned_internal_600upbins_bin50.png"
    # output_file = f"{dataset_name}_{pair_name}_modvals_binned_firstlast_600upbins.png"
    # output_file = f"{dataset_name}_{pair_name}_modvals_binned_firstlast_temp.png"
    plt.savefig(output_file, dpi=300)  # High-resolution plot
    plt.show()
    logging.info(f"Plot saved as {output_file}")

def analyze_and_plot_m6a_relative_positions(bed_file: str, sample_dirs: Dict[str, Dict[str, str]], read_threshold: int, mod_prob_threshold: float) -> None:
    """Main function to analyze and plot m6A relative positions."""
    logging.basicConfig(level=logging.INFO, format='%(asctime)s - %(levelname)s - %(message)s')
    logging.info("Starting analysis and plotting")

    # Step 1: Parse BED File to Extract Exon Edges
    isotoexonedges = parse_bed_file(bed_file)

    # Step 2: Process Each Dataset and Plot Pairwise Conditions
    for dataset_name, samples in sample_dirs.items():
        control_samples = {k: v for k, v in samples.items() if "Control" in k}
        lps_samples = {k: v for k, v in samples.items() if "LPS" in k}

        for control_name, control_file in control_samples.items():
            lps_name = control_name.replace("Control", "LPS")
            if lps_name not in lps_samples:
                logging.warning(f"No corresponding LPS sample for {control_name} in {dataset_name}")
                continue

            # Process Control and LPS Samples
            control_mod_values = process_sample_data(control_file, isotoexonedges, read_threshold, mod_prob_threshold)
            lps_mod_values = process_sample_data(lps_samples[lps_name], isotoexonedges, read_threshold, mod_prob_threshold)

            control_means = calculate_relative_means(control_mod_values)
            lps_means = calculate_relative_means(lps_mod_values)

            # Plot paired subplots
            plot_paired_subplot(dataset_name, control_name.replace("Control_", ""), control_means, lps_means)

# Paths to input files
bed_file = "/private/groups/brookslab/ayibrahi/eLife/FLAIR_collapse/all_samples_combined_eLife_WT_BMDMs_102024_FLAIR_collapse.isoforms.bed"
# sample_dirs = {
#     "Dataset 1": {
#         "Control_1": "/private/groups/brookslab/ayibrahi/eLife/eLife_m6Anet/mouse.m1.ctl/mouse.m1.ctl.guppy6.4.6.flairome.m6anet.inference/data.site_proba.csv",
#         "Control_2": "/private/groups/brookslab/ayibrahi/eLife/eLife_m6Anet/mouse.m2.ctl/mouse.m2.ctl.guppy6.4.6.flairome.m6anet.inference/data.site_proba.csv",
#         "Control_3": "/private/groups/brookslab/ayibrahi/eLife/eLife_m6Anet/mouse.m3.ctl/mouse.m3.ctl.guppy6.4.6.flairome.m6anet.inference/data.site_proba.csv",
#         "LPS_1": "/private/groups/brookslab/ayibrahi/eLife/eLife_m6Anet/mouse.m1.lps/mouse.m1.lps.guppy6.4.6.flairome.m6anet.inference/data.site_proba.csv",
#         "LPS_2": "/private/groups/brookslab/ayibrahi/eLife/eLife_m6Anet/mouse.m2.lps/mouse.m2.lps.guppy6.4.6.flairome.m6anet.inference/data.site_proba.csv",
#         "LPS_3": "/private/groups/brookslab/ayibrahi/eLife/eLife_m6Anet/mouse.m3.lps/mouse.m3.lps.guppy6.4.6.flairome.m6anet.inference/data.site_proba.csv",
#     },
#     "Dataset 2": {
#         "Control_1": "/private/groups/brookslab/ayibrahi/hnRNPA2B1_Fl_only/m6Anet_hnRNPA2B1/hnRNPA2B1/FL1_minusLPS_combined/FL1_minusLPS_combined.guppy6.4.6.flairome.m6anet.inference/data.site_proba.csv",
#         "Control_2": "/private/groups/brookslab/ayibrahi/hnRNPA2B1_Fl_only/m6Anet_hnRNPA2B1/hnRNPA2B1/FL2_minusLPS_combined/FL2_minusLPS_combined.guppy6.4.6.flairome.m6anet.inference/data.site_proba.csv",
#         "Control_3": "/private/groups/carpenterlab/ayyam/hnRNPA2B1/FL3_minusLPS_combined/FL3_minusLPS_combined.guppy6.4.6.flairome.m6anet.inference/data.site_proba.csv",
#         "LPS_1": "/private/groups/brookslab/ayibrahi/hnRNPA2B1_Fl_only/m6Anet_hnRNPA2B1/hnRNPA2B1/FL1_plusLPS_combined/FL1_plusLPS_combined.guppy6.4.6.flairome.flairome.m6anet.inference/data.site_proba.csv",
#         "LPS_2": "/private/groups/carpenterlab/ayyam/hnRNPA2B1/FL2_plusLPS_combined/FL2_plusLPS_combined.guppy6.4.6.flairome.m6anet.inference/data.site_proba.csv",
#         "LPS_3": "/private/groups/carpenterlab/ayyam/hnRNPA2B1/FL3_plusLPS_combined/FL3_plusLPS_combined.guppy6.4.6.flairome.m6anet.inference/data.site_proba.csv",
#     },
# }

sample_dirs = {
    "Dataset 1": {
        "Control": "/private/groups/brookslab/ayibrahi/eLife/eLife_combined_control/m6Anet/combined_eLife_control.m6anet.inference/combined_eLife_control.m6anet.inference/data.site_proba.csv",
        "LPS": "/private/groups/brookslab/ayibrahi/eLife/eLife_combined_lps/combined_eLife_lps.m6anet.inference/data.site_proba.csv"
    },
    "Dataset 2": {
        "Control": "/private/groups/brookslab/ayibrahi/hnRNPA2B1_Fl_only/hnRNPA2B1_Fl_control_combined/combined_hnRNPA2B1_control.m6anet.inference/data.site_proba.csv",
        "LPS": "/private/groups/brookslab/ayibrahi/hnRNPA2B1_Fl_only/hnRNPA2B1_Fl_lps_combined/m6Anet/combined_hnRNPA2B1_lps.m6anet.inference/data.site_proba.csv"
    }
}

# Run the analysis
analyze_and_plot_m6a_relative_positions(bed_file, sample_dirs, READ_THRESHOLD, MOD_PROB_THRESHOLD)