import json
import matplotlib.pyplot as plt
import seaborn as sns
import os
import pandas as pd

result_path = "/lustre/USER/genom-asm-4-pg-haploid/results"
fullpath_raw = result_path + "/FOLDER/02_final_assembly/hap/ragtag_scafold/sorted/blast_results"
stats_truncatula = pd.read_csv("/lustre/USER/analyzeRagtag/ref/sorted/stats-truncatula.tsv", sep="\t", header=None,
                                       names=['chromosome', 'length', 'proportion'])

figs = {}
axes = {}
labels = {}
for chromosome in stats_truncatula['chromosome'].unique():
    key = chromosome.replace(
        "MtrunA17", "").replace(
        "Chr", "chromosome_").replace(
        "CP", "chloroplast").replace(
        "MT", "mitochondria")

    # Create a figure and axes for each key, storing the axes for plotting
    fig, ax = plt.subplots(figsize=(10, 6))
    figs[key] = fig
    axes[key] = ax
    labels[key] = []

# Use enumerate to get a numeric index for each folder for the y-axis
folder_list = sorted(os.listdir(result_path))
palette = plt.get_cmap('tab20', len(folder_list))
for i, folder_name in enumerate(folder_list):
    basename = folder_name.split("_")[0]
    fullpath = fullpath_raw.replace("FOLDER", folder_name)

    if not os.path.isdir(fullpath):
        continue

    for json_file in os.listdir(fullpath):
        if not json_file.endswith(".json"):
            continue

        basename_json = json_file.replace("_coverage.json", "")
        labels[basename_json].append(basename)

        # Check if the key exists in the axes dictionary
        if basename_json not in axes:
            continue

        with open(os.path.join(fullpath, json_file), 'r') as f:
            data = json.load(f)

        # Get the correct axes object and plot on it
        ax = axes[basename_json]
        y_value = i + 1  # Use the enumerated index for the y-position

        for r in data:
            if isinstance(r, list) and len(r) > 1:
                # Call plot on the axes object 'ax'
                ax.plot(range(r[0], r[-1] + 1), [y_value] * len(r), linewidth=5, solid_capstyle='butt', color=palette(i), label=basename)

# Save all the figures after plotting is complete
for key, fig in figs.items():
    fig.tight_layout()
    plt.yticks(labels=labels[key], ticks=range(1, len(labels[key]) + 1))
    fig.savefig(f"{key}_global_coverage.png", dpi=300)
    plt.close(fig)  # Close the figure to free memory
