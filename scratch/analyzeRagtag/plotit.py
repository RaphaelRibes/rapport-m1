import pandas as pd
import matplotlib.pyplot as plt
import os
import seaborn as sns

HAPLOID_PATH = "/storage/simple/users/USER/replicated/asm4pg-hap/results"

results = {}

for folder in os.listdir(HAPLOID_PATH):
    results[folder] = {}
    if not os.path.isdir(os.path.join(HAPLOID_PATH, folder)):
        continue

    complete_path = os.path.join(HAPLOID_PATH, folder, "02_final_assembly/hap/ragtag_scafold/ragtag.scaffold.confidence.txt")
    df = pd.read_csv(complete_path, sep="\t")

    for column in df.columns:
        if column == "query": continue

        results[folder][column] = df[column].values


# Plot the results
def plot_results(results):
    for column in results[list(results.keys())[0]].keys():
        plt.figure(figsize=(10, 6))
        sns.violinplot(
            data=[results[folder][column] for folder in results.keys()],
            inner="quartile",
            palette="viridis",
            cut=0,
        )
        sns.despine()
        plt.xticks(range(len(results.keys())), results.keys(), rotation=45)
        plt.ylabel(column)
        plt.title(f"Violin plot of {column} across samples")
        plt.tight_layout()
        plt.savefig(f"{column}_distribution.png", dpi=300)
        plt.close()

# Call the function to plot the results
plot_results(results)
