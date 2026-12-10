import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
import argparse
import os

def add_value_labels(ax, spacing=5):
    for rect in ax.patches:
        y_value = rect.get_height()
        x_value = rect.get_x() + rect.get_width() / 2
        label = f"{int(y_value)}"
        ax.annotate(label, (x_value, y_value), xytext=(0, spacing),
                    textcoords="offset points", ha='center', va='bottom')

def main(input_csv, output_id=None, output_dir=None):
    # Read the CSV file
    df = pd.read_csv(input_csv)

    # Create a figure with two subplots
    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(10, 12))

    # First subplot: All data
    sns.histplot(df['counts'], ax=ax1, discrete = True)
    ax1.set_title('Distribution of Counts (All Data)')
    ax1.set_xlabel('Sequence frequency')
    ax1.set_ylabel('Count')
    ax1.set_yscale("log")
    add_value_labels(ax1)

    # Second subplot: Excluding zero counts
    df_nonzero = df[df['counts'] > 0]
    num_aligned = len(df_nonzero)
    sns.histplot(df_nonzero['counts'], ax=ax2, discrete = True)
    ax2.set(title=f'Distribution of Counts (Excluding Zero Counts), comprising {num_aligned} aligned + length filtered reads',
            xlabel="Sequence freqency",
            ylabel = 'Count')
    # ax2.set_xlabel('Sequence frequency')
    # ax2.set_ylabel('Count')
    # ax2.set_yscale("log")
    add_value_labels(ax2)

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
    parser = argparse.ArgumentParser(description="Generate histogram from CSV data.")
    parser.add_argument("-i", "--input_csv", help="Input CSV file")
    parser.add_argument("-id", "--identifier", help="Identifier for output filename")
    parser.add_argument("-o", "--output", help="Output directory")
    args = parser.parse_args()

    main(args.input_csv, args.identifier, args.output)