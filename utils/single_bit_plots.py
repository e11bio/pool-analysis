import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
import argparse
import numpy as np
import os

import math

def calculate_std_dev(num_elements, num_draws):
    # Counts are Binomial(num_draws, 1/num_elements), so var = np(1-p).
    expected_value = num_draws / num_elements
    variance = expected_value * (1 - 1/num_elements)
    std_dev = math.sqrt(variance)
    return std_dev


def plot_std_dev(ax, expected_value, std_dev, color='orange', n_sigma=1, num_reads=None, num_variants=None):
    # Expected value, plus a dashed band n_sigma either side of it.
    low = expected_value - n_sigma * std_dev
    high = expected_value + n_sigma * std_dev
    ax.axhline(expected_value, color=color, linewidth=2,
               label=f'Expected = {expected_value:.1f}')
    ax.axhline(low, color=color, linestyle='dashed', linewidth=2,
               label=f'-{n_sigma} std dev = {low:.1f}')
    ax.axhline(high, color=color, linestyle='dashed', linewidth=2,
               label=f'+{n_sigma} std dev = {high:.1f}')
    # Sits left, where the ascending sort keeps the bars shortest.
    ax.text(ax.get_xlim()[0], high,
            f'Expected {n_sigma} $\\sigma$ given {num_variants} variants and {num_reads} reads',
            ha='left', va='bottom', color=color)
    ax.legend(loc='upper left', fontsize='small')

def add_value_labels(ax, spacing=5):
    for rect in ax.patches:
        y_value = rect.get_height()
        x_value = rect.get_x() + rect.get_width() / 2
        label = f"{int(y_value)}"
        ax.annotate(label, (x_value, y_value), xytext=(0, spacing),
                    textcoords="offset points", ha='center', va='bottom')


def import_csv(input_csv):
    # eventually we'll need to do some data cleaning here
    df = pd.read_csv(input_csv)
    # df['Epitope'] = df['unique_id'] = df['vector'].str.extract(r'-(\w+)$|-(\w+)-(\w+)$|-(\w+)-(\w+)-(\w+)$')[0].fillna('')
    # print(df['vector'])
    return df

def plot_distribution(input_csv, output_id=None, output_dir=None, count_col='counts', label_col=None):
    df = import_csv(input_csv).sort_values(by=count_col, ascending=True).reset_index(drop=True)

    # Not every variant_balance CSV carries an epitope column.
    if label_col is None:
        label_col = 'epitope' if 'epitope' in df.columns else 'vector'

    fig, ax1 = plt.subplots(1, 1, figsize=(12, 5))

    #ax1 is the histogram of the counts directly
    ax1 = sns.barplot(data = df, x = label_col, y = count_col, ax=ax1)
    ax1.set_ylabel('Sequence frequency')
    ax1.set_xlabel('Variable region (Epitope)' if label_col == 'epitope' else 'Vector')

    highest_value = df[count_col].max()
    lowest_value = df[count_col].min()

    # Round up, never down: rounding to nearest could clip the tallest bar.
    ceil = max(100.0, np.ceil((highest_value + 20) / 100) * 100)
    ax1.set_ylim(0, ceil)

    highest_index = df[count_col].idxmax()
    lowest_index = df[count_col].idxmin()

    ax1.text(highest_index, highest_value, f'{highest_value}',
            ha='center', va='bottom')
    ax1.text(lowest_index, lowest_value, f'{lowest_value}',
            ha='center', va='bottom')

    num_reads = int(df[count_col].sum())
    num_variants = len(df)
    expected_value = num_reads / num_variants

    # Band showing how far from equal a fair draw would scatter.
    std_dev = calculate_std_dev(num_variants, num_reads)
    plot_std_dev(ax1, expected_value, std_dev, color='orange', n_sigma=1,
                 num_reads=num_reads, num_variants=num_variants)
    # std_dev = calculate_std_dev(num_variants, 10000)
    # plot_std_dev(ax1, expected_value, std_dev, color='red', n_sigma=1, num_reads=num_reads, num_variants=num_variants)

    plt.setp(ax1.get_xticklabels(), rotation=70, ha="right", rotation_mode="anchor")
    plt.tight_layout()

    # Generate output filename
    if output_id is None:
        output_id = os.path.splitext(os.path.basename(input_csv))[0]
    if output_dir is None:
        output_dir = os.path.dirname(input_csv)
    output_filename = f'{output_dir}/{output_id}_varBal_hist.png'

    plt.savefig(output_filename, dpi=300, bbox_inches='tight')
    plt.close()

    print(f'Visualization saved as {output_filename}')

if __name__ == "__main__":
    parser = argparse.ArgumentParser(
        description="Plot read counts per variant from a variant_balance CSV, "
                    "with the expected value and a 1 sigma band for a fair draw.")
    parser.add_argument("-i", "--input_csv", help="Input CSV file")
    parser.add_argument("-id", "--identifier", help="Identifier for output filename")
    parser.add_argument("-o", "--output", help="Output directory")
    parser.add_argument("-c", "--count_col", default='counts', help="Column holding read counts")
    parser.add_argument("-l", "--label_col", default=None,
                        help="Column for the x axis; defaults to epitope, else vector")
    args = parser.parse_args()
    if args.output is None:
        args.output = os.path.dirname(args.input_csv)

    plot_distribution(args.input_csv, args.identifier, args.output,
                      count_col=args.count_col, label_col=args.label_col)
