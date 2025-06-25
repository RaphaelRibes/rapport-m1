import pandas as pd
import os
import argparse
import numpy as np
from matplotlib import pyplot as plt
from tqdm.auto import tqdm
import json

def deduplicate_blast_results(df, name):
    # Here we call q_start s and q_end e
    # For all s < e, if s_i <s_{i+1} and e_i > e_{i+1}, we remove i+1 because it is contained in i
    df_filtered = df.sort_values(by=['query', 'q_start', 'q_end']).reset_index(drop=True)

    rows_to_drop = []
    for i in range(len(df_filtered) - 1):
        # Only compare within the same query sequence
        if df_filtered.loc[i, 'query'] == df_filtered.loc[i+1, 'query']:
            s_i = df_filtered.loc[i, 'q_start']
            e_i = df_filtered.loc[i, 'q_end']
            s_i_plus_1 = df_filtered.loc[i+1, 'q_start']
            e_i_plus_1 = df_filtered.loc[i+1, 'q_end']

            # Ensure s < e for both intervals (adjust if q_start/q_end can be reversed in BLAST)
            if s_i < e_i and s_i_plus_1 < e_i_plus_1:
                # Check for containment: if interval i+1 is contained within interval i
                if s_i <= s_i_plus_1 and e_i >= e_i_plus_1:
                    rows_to_drop.append(i+1)

    df_deduplicated = df_filtered.drop(rows_to_drop).reset_index(drop=True)

    # Now, we also need to consider the reverse case where e < s:
    # For all e < s, if s_i > s_{i+1} and e_i < e_{i+1}, we remove i+1 because it is contained in i
    rows_to_drop_reverse = []
    df_filtered_reverse = df.sort_values(by=['query', 'q_end', 'q_start']).reset_index(drop=True) # Sort by q_end then q_start for reverse comparison

    for i in range(len(df_filtered_reverse) - 1):
        if df_filtered_reverse.loc[i, 'query'] == df_filtered_reverse.loc[i+1, 'query']:
            s_i = df_filtered_reverse.loc[i, 'q_start']
            e_i = df_filtered_reverse.loc[i, 'q_end']
            s_i_plus_1 = df_filtered_reverse.loc[i+1, 'q_start']
            e_i_plus_1 = df_filtered_reverse.loc[i+1, 'q_end']

            # Ensure e < s for both intervals
            if e_i < s_i and e_i_plus_1 < s_i_plus_1:
                # Check for containment in reverse direction: if interval i+1 is contained within interval i
                if e_i <= e_i_plus_1 and s_i >= s_i_plus_1:
                    rows_to_drop_reverse.append(i+1)

    df_deduplicated_final = df_deduplicated.drop(rows_to_drop_reverse).reset_index(drop=True)
    # Save the deduplicated DataFrame to a new TSV file
    df_deduplicated_final.to_csv(name.replace('.tsv', '_deduplicated.tsv'), sep='\t', index=False)

def summarize_blast_results(df_dedup, name): # Changed df to df_dedup for clarity based on main
    summary = {
        'query': [],
        'q_start': [],
        'q_end': [],
        'subject': [],
        's_start': [],
        's_end': [],
        'identity': [],
        'gaps': [],
        'coverage': [],
        '% of query covered': [],
    }

    for query in df_dedup['query'].unique():
        query_df = df_dedup[df_dedup['query'] == query]
        q_len = query_df['qlen'].iloc[0]
        for subject in query_df['subject'].unique():
            subject_df = query_df[query_df['subject'] == subject]
            s_len = subject_df['slen'].iloc[0]
            for q_start, q_end, gaps, s_start, s_end, identity in zip(
                    subject_df['q_start'],
                    subject_df['q_end'],
                    subject_df['gaps'],
                    subject_df['s_start'],
                    subject_df['s_end'],
                    subject_df['identity']
            ):
                coverage = (abs(q_end - q_start) + 1) / s_len * 100 # Use abs for coverage calculation
                query_coverage = (abs(q_end - q_start) + 1) / q_len * 100 # Use abs for query_coverage
                summary['query'].append(query)
                summary['q_start'].append(q_start)
                summary['q_end'].append(q_end)
                summary['subject'].append(subject)
                summary['s_start'].append(s_start)
                summary['s_end'].append(s_end)
                summary['identity'].append(identity)
                summary['gaps'].append(gaps)
                summary['coverage'].append(coverage)
                summary['% of query covered'].append(query_coverage)

    summary_df = pd.DataFrame(summary)
    # keep only the row where the % of query covered is greater than 95
    summary_df = summary_df[summary_df['% of query covered'] > 95]
    summary_df.to_csv(name.replace('.tsv', '_summary.tsv'), sep='\t', index=False)

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description='Process BLAST results and deduplicate them.')
    parser.add_argument('--name', type=str, help='Name of the BLAST results file')
    args = parser.parse_args()
    if not args.name:
        raise ValueError("Please provide the name of the BLAST results file using --name argument.")
    name = args.name

    df = pd.read_csv(name, sep='\t', header=None,
                     names=['query', 'qlen', 'subject', 'slen', 'identity', 'length', 'mismatches', 'gap_opens', 'gaps',
                            'q_start', 'q_end', 's_start', 's_end', 'evalue', 'bit_score'])
    print(f"Original data shape: {df.shape}")

    deduplicated_file = name.replace('.tsv', '_deduplicated.tsv')
    if not os.path.exists(deduplicated_file):
        deduplicate_blast_results(df, name)

    df_dedup = pd.read_csv(deduplicated_file, sep='\t')
    print(f"Deduplicated data shape: {df_dedup.shape}")

    summary_file = name.replace('.tsv', '_summary.tsv')
    if not os.path.exists(summary_file):
        summarize_blast_results(df_dedup, name)

    summary_df = pd.read_csv(summary_file, sep='\t')
    print(f"Summary data shape: {summary_df.shape}")

    # Ensure summary_df is not empty before proceeding
    if summary_df.empty:
        print("Summary DataFrame is empty. No plots will be generated.")
    else:
        # Get the folder name from the input file path
        folder = os.path.dirname(name)
        if not folder: # If no directory is in 'name', it's in the current directory
            folder = "."

        stats_truncatula = pd.read_csv("/lustre/USER/analyzeRagtag/ref/sorted/stats-truncatula.tsv", sep="\t", header=None,
                                       names=['chromosome', 'length', 'proportion'])

        found = {c: [] for c in stats_truncatula['chromosome'].unique()}

        for subject in summary_df['subject'].unique():
            subject_df = summary_df[summary_df['subject'] == subject]
            if subject_df.empty:
                print(f"No data for subject {subject} after filtering. Skipping plot.")
                continue

            subject_clean = subject.split('_')[0]

            # Ensure subject_clean is found in stats_truncatula
            matching_stats = stats_truncatula[stats_truncatula['chromosome'] == subject_clean]
            if matching_stats.empty:
                print(f"No length information found for {subject_clean} in stats-truncatula.tsv. Skipping plot.")
                continue
            size = matching_stats['length'].values[0]

            chromosome = np.zeros(size, dtype=int)

            for _, row in subject_df.iterrows():
                s1 = int(row['s_start'])
                s2 = int(row['s_end'])

                # Convert 1-based inclusive coordinates to 0-based, exclusive-end slice
                # e.g., 1-10 (1-based) -> 0-10 (0-based slice)
                actual_start_index = min(s1, s2) - 1
                actual_end_index = max(s1, s2)

                # Clip to array bounds to prevent errors and ensure valid slice
                actual_start_index = max(0, actual_start_index)
                actual_end_index = min(size, actual_end_index)  # size is len(chromosome)


                if actual_start_index < actual_end_index:  # Ensure the slice is valid and non-empty
                    chromosome[actual_start_index:actual_end_index] += 1

            # Check if chromosome array has any non-zero values before plotting
            if np.sum(chromosome) == 0:
                print(f"Chromosome coverage array for {subject} is all zeros. Plot may appear empty.")

            # Find where coverage is greater than 0
            is_covered = chromosome > 0

            # Pad with False at both ends to correctly detect segments at the very start or end
            padded_is_covered = np.concatenate(([False], is_covered, [False]))

            # Calculate the difference between adjacent elements.
            # A change from False to True (0 to 1) results in +1 (start of a segment).
            # A change from True to False (1 to 0) results in -1 (end of a segment).
            diff_is_covered = np.diff(padded_is_covered.astype(np.int8))

            # Start indices are where the difference is 1.
            # These are 0-based indices into the original 'chromosome' array.
            start_indices = np.where(diff_is_covered == 1)[0]

            # End indices are where the difference is -1.
            # These are 0-based, exclusive-end indices (i.e., they point to the position *after* the segment ends).
            end_indices = np.where(diff_is_covered == -1)[0]

            # Reconstruct the 'ranges' list. Each element of 'ranges' will be a list
            # containing all indices for a contiguous covered segment.
            ranges = [list(range(s, e)) for s, e in zip(start_indices, end_indices)]
            found[subject_clean] = ranges

            plt.figure(figsize=(10, 1))
            for r in tqdm(ranges):
                plt.plot(range(r[0], r[-1] + 1), np.ones(len(r)), color='blue', linewidth=5)

            plot_title_subject = subject_clean.replace(
                "MtrunA17", "").replace(
                "Chr", "chromosome_").replace(
                "CP", "chloroplast").replace(
                "MT", "mitochondria")
            plt.title(f"Coverage of {plot_title_subject}")
            plt.xlabel("Position (bp)")
            plt.tight_layout()
            plt.grid(False)
            plt.xlim(0, size)
            # remove y ticks
            plt.yticks([])
            plt.gca().spines['top'].set_visible(False)
            plt.gca().spines['right'].set_visible(False)
            plt.gca().spines['left'].set_visible(False)
            plt.savefig(os.path.join(folder, f"{plot_title_subject}_coverage.png"), dpi=300)
            plt.close()

            with open(f"{os.path.join(folder, plot_title_subject)}_coverage.json", 'w') as f:
                json.dump(ranges, f, indent=2)