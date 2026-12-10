import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
import argparse
import os

def main(input_csv, output_id=None):
    # Read the CSV file
    df = pd.read_csv(input_csv)

    # Create histogram of count distribution
    ax = sns.histplot(df['counts'])
    ax.set_title('Distribution of Counts')
    ax.set_xlabel('Sequence frequency')
    ax.set_ylabel('Count')

    ax.set_yscale("log")

    plt.tight_layout()

    # Generate output filename
    if output_id is None:
        output_id = os.path.splitext(os.path.basename(input_csv))[0]
    output_filename = f'{output_id}_variant_balance_visualization.png'

    plt.savefig(output_filename)
    plt.close()

    print(f'Visualization saved as {output_filename}')

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Generate histogram from CSV data.")
    parser.add_argument("input_csv", help="Input CSV file")
    parser.add_argument("-id", "--identifier", help="Identifier for output filename")
    args = parser.parse_args()

    main(args.input_csv, args.identifier)