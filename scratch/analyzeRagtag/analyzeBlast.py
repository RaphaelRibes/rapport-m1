import pandas as pd
import os
import argparse
import numpy as np
from matplotlib import pyplot as plt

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

def summarize_blast_results(df, name):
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
                coverage = (q_end - q_start + 1) / s_len * 100
                query_coverage = (q_end - q_start + 1) / q_len * 100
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
    print(df.shape)
    if not os.path.exists(name.replace('.tsv', '_deduplicated.tsv')):
        deduplicate_blast_results(df, name)

    df_dedup = pd.read_csv(name.replace('.tsv', '_deduplicated.tsv'), sep='\t')
    print(df_dedup.shape)

    if not os.path.exists(name.replace('.tsv', '_summary.tsv')):
        summarize_blast_results(df_dedup, name)
    summary_df = pd.read_csv(name.replace('.tsv', '_summary.tsv'), sep='\t')
    print(summary_df.shape)

    folder = os.path.dirname(name)
    stats_truncatula = pd.read_csv(f"{folder}/stats-truncatula.tsv", sep="\t", header=None, names=['chromosome', 'length', 'proportion'])

    for subject in summary_df['subject'].unique():
        subject_df = summary_df[summary_df['subject'] == subject]
        subject_clean = subject.split('_')[0]

        size = stats_truncatula[stats_truncatula['chromosome'] == subject_clean]['length'].values[0]
        chromosome = np.zeros(size, dtype=int)
        for _, row in subject_df.iterrows():
            chromosome[row['s_start']:row['s_end']] += 1

        plt.figure(figsize=(10, 5))
        plt.hist(
            np.arange(size),
            weights=chromosome/1000,
            bins=1000,
            color='blue',
            alpha=0.7,
            label=f"Coverage of {subject}"
        )
        subject_clean = subject_clean.replace("MtrunA17", "").replace("Chr", "chromosome_").replace("CP", "chloroplast_").replace("MT", "mitochondria_")
        plt.title(f"Coverage of {subject_clean}")
        plt.xlabel("Position")
        plt.ylabel("Coverage")
        plt.tight_layout()
        # Remove the splines
        plt.grid(False)
        plt.xlim(0, size)
        print(f"{folder}/{subject_clean}_coverage.png")
        plt.savefig(f"{folder}/{subject_clean}_coverage.png", dpi=300)
        plt.close()