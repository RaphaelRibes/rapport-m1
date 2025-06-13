import os
import matplotlib.pyplot as plt
import seaborn as sns
from tqdm.auto import tqdm
import numpy as np

M_TRUNCATULA_GENOME_LENGTH = 419e6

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
                data[folder]["contig_len"].append((int(f.readlines()[1].split(" ")[-1])*2)/M_TRUNCATULA_GENOME_LENGTH)
                data[folder]["n_indiv"] += 1
    return data

if __name__ == "__main__":
    # List of sample identifiers to be analyzed
    samples = ["ESP099", "F11018", "F11023", "F20043", "F20089", "F34065", "F66014", "F66027"]

    # Construct a list of folder paths for each sample's genometools output
    folder_list = [
        f"/storage/simple/users/USER/work_agap/project/study/01_raw_data/01_preliminary_data/RAW_FASTQS/analyses/{sample}/genometools"
        for sample in samples
    ]

    # Collect contig length data and individual counts from each folder
    data = collect_data_from_folders(folder_list)

    # Set seaborn style for better plot aesthetics
    sns.set_style("whitegrid")
    plt.figure(figsize=(10, 6))

    # Create a violin plot of contig length distributions for each sample
    sns.violinplot(
        data=[data[folder]["contig_len"] for folder in folder_list],
        inner="quartile",  # Show quartile lines within the violins
        palette="viridis",  # Use a visually appealing color palette
        cut=0,  # Do not extend the violin beyond the data range
    )

    plt.xticks(range(len(samples)), samples, ha="right")  # Set x-axis labels to sample names
    plt.ylabel("Depth", fontsize=12)  # Set y-axis label
    plt.tight_layout()  # Adjust layout to prevent overlap
    sns.despine()  # Remove top and right plot spines

    # Save the violin plot to a file
    plt.savefig("contig_length_distribution.png", dpi=300)
    plt.close()

    # Create a boxplot of contig length distributions for each sample
    plt.figure(figsize=(10, 6))
    sns.boxplot(
        data=[data[folder]["contig_len"] for folder in folder_list],
        palette="viridis",
    )
    plt.xticks(range(len(samples)), samples, ha="right")
    plt.ylabel("Depth", fontsize=12)
    plt.tight_layout()
    sns.despine()

    # Save the boxplot to a file
    plt.savefig("contig_length_distribution_boxplot.png", dpi=300)
    plt.close()

    # Initialize a string to store area under curve results
    areatxt = "Area under curve:\n"

    # For each sample, plot k-mer multiplicity curves and compute area under the curve
    for sample in tqdm(samples, desc="Plotting world domination"):
        areatxt += " - " + sample + "\n"

        # Read the k-mer matrix file for the current sample
        with open(
            f"/storage/simple/users/USER/work_agap/project/study/01_raw_data/01_preliminary_data/RAW_FASTQS/analyses/{sample}/{sample}_k21-main.mx",
            'r'
        ) as f:
            lines = f.readlines()

        matrix = []

        # Parse the matrix, skipping comment lines
        for line in lines:
            if line.startswith('#'):
                continue
            else:
                matrix.append(line.strip().split(' '))

        matrix = np.array(matrix)
        matrix = matrix.astype(int)
        x_values = np.arange(matrix.shape[0])

        plt.figure(figsize=(5, 5))
        # Plot the first three columns of the matrix and compute their area under the curve
        for i in range(3):
            plt.plot(matrix[3:, i], label=f'X{i}')
            area = np.trapezoid(matrix[:, i], x_values)
            areatxt += "\t - X" + str(i) + ": " + str(area) + "\n"
        plt.xlim(3, 300)
        plt.ylim(0, 1e7)
        plt.xlabel("Multiplicité des k-mers")
        plt.ylabel("Nombre de k-mers distincts")
        plt.legend()
        plt.grid()
        plt.tight_layout()
        # Save the k-mer plot for the current sample
        plt.savefig(f"{sample}.png", dpi=300)
        areatxt += "\n"
        plt.close()

    with open("area.txt", 'w') as f:
        f.write(areatxt)