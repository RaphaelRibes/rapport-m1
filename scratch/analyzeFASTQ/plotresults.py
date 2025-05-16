import os
import matplotlib.pyplot as plt
import seaborn as sns
from tqdm.auto import tqdm

def collect_data_from_folders(folder_list):
    data = {}
    for folder in tqdm(folder_list):
        data[folder] = {
            "n_indiv": 0,
            "contig_len": []
        }
        for filename in os.listdir(folder):
            if 'R2' in filename: continue
            with open(os.path.join(folder, filename), 'r') as f:
                data[folder]["contig_len"].append((int(f.readlines()[1].split(" ")[-1])*2)/419e6)
                data[folder]["n_indiv"] += 1
    return data

if __name__ == "__main__":
    samples = ["ESP099", "F11018", "F11023", "F20043", "F20089", "F34065", "F66014", "F66027"]
    folder_list = [f"/storage/simple/users/USER/work_agap/project/study/01_raw_data/01_preliminary_data/RAW_FASTQS/{sample}/analysis/genometools"
                   for sample in samples]
    data = collect_data_from_folders(folder_list)

    # Use seaborn for a more visually appealing style
    sns.set_style("whitegrid")
    plt.figure(figsize=(10, 6)) # Adjust figure size for better readability

    # Create the violin plot using seaborn
    sns.violinplot(
        data=[data[folder]["contig_len"] for folder in folder_list],
        inner="quartile", # Show quartile lines within the violins
        palette="viridis", # A visually appealing color palette
        cut=0, # No extension of the violin beyond the data range
    )

    # Customize the plot
    plt.xticks(range(len(samples)), samples, ha="right") # Rotate and align x-axis labels
    plt.ylabel("Depth", fontsize=12) # More descriptive y-axis label with fontsize
    plt.title("Distribution of Depth by Population", fontsize=14) # More informative title
    plt.tight_layout() # Adjust layout to prevent labels from overlapping
    sns.despine() # Remove top and right spines for a cleaner look

    plt.savefig("contig_length_distribution.png", dpi=300)
    plt.close()

    # Make a boxplot
    plt.figure(figsize=(10, 6))
    sns.boxplot(
        data=[data[folder]["contig_len"] for folder in folder_list],
        palette="viridis",
    )
    plt.xticks(range(len(samples)), samples, ha="right")
    plt.ylabel("Depth", fontsize=12)
    plt.title("Distribution of Depth by Population", fontsize=14)
    plt.tight_layout()
    sns.despine()
    plt.savefig("contig_length_distribution_boxplot.png", dpi=300)
    plt.close()
