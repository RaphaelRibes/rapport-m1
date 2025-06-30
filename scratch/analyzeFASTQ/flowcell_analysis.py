import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
import matplotlib.gridspec as gridspec


FLOWCELL_STATS_PATH = "/home/USER/work_agap/project/study/01_raw_data/01_preliminary_data/RAW_FASTQS/stats/whos_in_the_flowell.tsv"
RAW_FASTQS_PATH = "/storage/simple/users/USER/work_agap/project/study/01_raw_data/01_preliminary_data/RAW_FASTQS/analyses/SAMPLE/genometools"
POPULATIONS = ["ESP099", "F11018", "F11023", "F20043", "F20089", "F34065", "F66014", "F66027"]
M_TRUNCATULA_GENOME_LENGTH = 419e6  # Length of the Medicago truncatula genome in base pairs

flowcell_stats = pd.read_csv(FLOWCELL_STATS_PATH, sep="\t")
print(flowcell_stats)

report_df = {
    "pool": [],
    "population": [],
    "sample": [],
    "depth": [],
}

for pool in flowcell_stats["pool"].unique():
    pool_splited = pool.split(" ")

    for sample in flowcell_stats[flowcell_stats["pool"] == pool]["sample"].unique():
        sample_splited = sample.split("-")

        filename = f"seqstat_{sample_splited[1]}_R1{f"_run{pool_splited[1]}" if len(pool_splited) > 1 else ""}.fastq.txt"

        fastq_stats_path = RAW_FASTQS_PATH.replace("SAMPLE", sample_splited[0]) + '/' + filename

        with open(fastq_stats_path, 'r') as f:
            depth = (int(f.readlines()[1].split(" ")[-1])*2) / M_TRUNCATULA_GENOME_LENGTH

        report_df["pool"].append(pool.replace(" ", "_"))
        report_df["population"].append(sample_splited[0])
        report_df["sample"].append(sample_splited[1])
        report_df["depth"].append(depth)

report_df = pd.DataFrame(report_df)

sns.set_style("whitegrid")
fig = plt.figure(figsize=(10, 10))
gs = gridspec.GridSpec(2, 1, height_ratios=[3, 1])

# Top plot (2/3)
ax1 = fig.add_subplot(gs[0])
sns.boxplot(
    data=report_df,
    x="pool",
    y="depth",
    hue="population",
    palette="viridis",
    ax=ax1,
)
ax1.set_xticklabels(ax1.get_xticklabels(), rotation=45)
ax1.set_ylabel("Depth (in genome coverage)")
ax1.set_xlabel("Pool")
ax1.set_title("Depth Distribution per Pool and Population")
ax1.set_xlabel("")

# Bottom plot (1/3) - Example: population mean depth per pool
ax2 = fig.add_subplot(gs[1])
sample_counts = report_df.groupby(["pool", "population"])["sample"].count().reset_index(name="count")
sns.barplot(
    data=sample_counts,
    x="pool",
    y="count",
    hue="population",
    ax=ax2,
    palette="viridis"
)
ax2.set_ylabel("Sample Count")
# ax2.set_title("Number of Samples per Population in Each Pool")
ax2.legend_.remove()  # Remove the legend from ax2
ax2.spines["top"].set_visible(False)

plt.tight_layout()
plt.savefig("pool_depth_distribution.png", dpi=300)