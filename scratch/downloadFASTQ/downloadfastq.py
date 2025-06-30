from sys import argv
import os

import pandas as pd
from matplotlib import pyplot as plt

def make_stats(stats):
    # get the sample with the lowest yeild
    stats = stats.sort_values("yield")
    stats = stats.reset_index(drop=True)

    stats_text = f"Number of samples : {len(stats)}\n"
    stats_text += f"Min yield : {stats['yield'][0]} ({stats.iloc[0]['sample']})\n"
    stats_text += f"Max yield : {stats['yield'][len(stats) - 1]} ({stats.iloc[len(stats) - 1]['sample']})\n"
    stats_text += f"Mean yield : {stats['yield'].mean()} ± {stats['yield'].std()}\n"

    return stats_text

def pool1(out_path, stats_dico, skip_if_exists=False):
    run1 = pd.read_csv("links/pool1/run1.tsv", sep="\t").iterrows()
    run2 = pd.read_csv("links/pool1/run2.tsv", sep="\t").iterrows()

    run1_stats = pd.read_csv("links/pool1/run1_stats.tsv", sep="\t")
    run2_stats = pd.read_csv("links/pool1/run2_stats.tsv", sep="\t")

    for run, lines, stats in [("1", run1, run1_stats), ("2", run2, run2_stats)]:
        for line in lines:
            filename = line[1]["file"]
            md5sum = line[1]["md5sum"]
            link = line[1]["link"]

            filename = filename.replace("R1.fastq.gz", f"{run}.R1.fastq.gz")
            filename = filename.replace("R2.fastq.gz", f"{run}.R2.fastq.gz")

            # split at the first - in the filename
            population, individual = filename.split("-")
            if not os.path.exists(f"{out_path}/{population}"):
                os.makedirs(f"{out_path}/{population}")

            if os.path.exists(f"{out_path}/{population}/{individual}"):
                if skip_if_exists:
                    print(f"File {filename} already exists. Skipping.")
                    continue

            # download the file
            os.system(f"wget \"{link}\" -O {out_path}/temp/{filename}")

            # check the md5sum
            os.system(f"md5sum {out_path}/temp/{filename} > {out_path}/temp/{filename}.md5")

            # check if the md5sum is correct
            with open(f"{out_path}/temp/{filename}.md5", "r") as f:
                md5sum_file = f.read().split()[0]
                if md5sum_file != md5sum:
                    raise ValueError(f"MD5 sum for {filename} is incorrect. Expected {md5sum}, got {md5sum_file}")

            # remove the md5sum file
            os.system(f"rm {out_path}/temp/{filename}.md5")

            # move the file to the correct location
            os.system(f"mv {out_path}/temp/{filename} {out_path}/{population}/{individual}")

        # write the stats to a file
        with open(f"{out_path}/stats/pool1_{run}_stats.txt", "w") as f:
            f.write(make_stats(stats))

        stats_dico[f"pool 1 {run}"] = stats

def pool(n_pool, out_path, stats_dico, skip_if_exists=False):
    pool_data = pd.read_csv(f"links/pool{n_pool}.tsv", sep="\t")
    pool_stats = pd.read_csv(f"links/pool{n_pool}_stats.tsv", sep="\t")

    for line in pool_data.iterrows():
        filename = line[1]["sample"]
        md5sum = line[1]["md5sum"]
        link = line[1]["links"]

        filename = filename.replace("_R1.fastq.gz", f".R1.fastq.gz")
        filename = filename.replace("_R2.fastq.gz", f".R2.fastq.gz")

        # split at the first - in the filename
        population, individual = filename.split("-")
        if not os.path.exists(f"{out_path}/{population}"):
            os.makedirs(f"{out_path}/{population}")

        if os.path.exists(f"{out_path}/{population}/{individual}"):
            if skip_if_exists:
                print(f"File {filename} already exists. Skipping.")
                continue

        # download the file
        os.system(f"wget \"{link}\" -O {out_path}/temp/{filename}")

        # check the md5sum
        os.system(f"md5sum {out_path}/temp/{filename} > {out_path}/temp/{filename}.md5")

        # check if the md5sum is correct
        with open(f"{out_path}/temp/{filename}.md5", "r") as f:
            md5sum_file = f.read().split()[0]
            if md5sum_file != md5sum:
                raise ValueError(f"MD5 sum for {filename} is incorrect. Expected {md5sum}, got {md5sum_file}")

        # remove the md5sum file
        os.system(f"rm {out_path}/temp/{filename}.md5")

        # move the file to the correct location
        os.system(f"mv {out_path}/temp/{filename} {out_path}/{population}/{individual}")

    with open(f"{out_path}/stats/pool{n_pool}_stats.txt", "w") as f:
        f.write(make_stats(pool_stats))

    stats_dico[f"pool {n_pool}"] = pool_stats


if __name__ == "__main__":
    out_path = "/storage/replicated/cirad/projects/project/study/01_raw_data/01_preliminary_data/RAW_FASTQS"

    if not os.path.exists(f"{out_path}/stats"):
        os.mkdir(f"{out_path}/stats")

    if not os.path.exists(f"{out_path}/temp"):
        os.makedirs(f"{out_path}/temp")

    # collect args
    skip_if_exists = argv[1] == "y"

    stats_dico = {}

    pool1(out_path, stats_dico, skip_if_exists)
    pool(2, out_path, stats_dico, skip_if_exists)
    pool(3, out_path, stats_dico, skip_if_exists)
    pool(4, out_path, stats_dico, skip_if_exists)
    pool(5, out_path, stats_dico, skip_if_exists)

    # delete the temp folder
    os.system(f"rm -r {out_path}/temp")

    # make a boxplot of the stats
    fig, ax = plt.subplots()
    ax.boxplot([stats_dico[pool]["yield"] for pool in stats_dico.keys()], tick_labels=list(stats_dico.keys()))
    ax.set_ylabel("Yield")
    ax.set_title("Yield of each pool")
    plt.tight_layout()
    plt.savefig(f"{out_path}/stats/yield_boxplot.png", dpi=300)

    df = {
        "pool": [],
        "sample": [],
    }

    for pool in stats_dico.keys():
        for sample in stats_dico[pool]["sample"]:
            df["pool"].append(pool.replace("pool ", ""))
            df["sample"].append(sample.replace("ESP99", "ESP099"))

    df = pd.DataFrame(df)
    df.to_csv(f"{out_path}/stats/whos_in_the_flowell.tsv", sep="\t", index=False)
