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

# Example usage
if __name__ == "__main__":
    samples = ["ESP099", "F11018", "F11023", "F20043", "F20089", "F34065", "F66014", "F66027"]
    folder_list = [f"/storage/simple/users/USER/work_agap/project/study/01_raw_data/01_preliminary_data/RAW_FASTQS/{sample}/analysis/genometools"
                   for sample in samples]
    data = collect_data_from_folders(folder_list)
    plt.boxplot(
        [data[folder]["contig_len"] for folder in folder_list],
        tick_labels=samples,
    )
    plt.ylabel("Depth")
    plt.title("Depth of reads")
    plt.xticks(rotation=45)
    plt.tight_layout()
    plt.savefig("depth_of_reads.png", dpi=300)
