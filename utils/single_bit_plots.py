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
        


def import_csv(input_csv):
    df = pd.read_csv(input_csv)
    # df['Epitope'] = df['unique_id'] = df['vector'].str.extract(r'-(\w+)$|-(\w+)-(\w+)$|-(\w+)-(\w+)-(\w+)$')[0].fillna('')
    # print(df['vector'])
    return df

def plot_distribution(input_csv, output_id=None, output_dir=None):
# Read the CSV file
    df = import_csv(input_csv)
    fig, ax1 = plt.subplots(1, 1, figsize=(12, 5))

    ax1 = sns.barplot(data = df, x = 'epitope', y = 'percent', ax=ax1)
    ax1.set_ylabel('Sequence frequency')
    ax1.set_xlabel('Variable region (Epitope)')
    
    # Add annotations for highest and lowest values
    highest_value = df['percent'].max()
    lowest_value = df['percent'].min()
    #reset y axis to have sane limit
    plt.ylim(0, round(highest_value+1))

    highest_index = df['percent'].idxmax()
    lowest_index = df['percent'].idxmin()

    ax1.text(highest_index, highest_value, f'{highest_value:.2f}%', 
            ha='center', va='bottom')
    ax1.text(lowest_index, lowest_value, f'{lowest_value:.2f}%', 
            ha='center', va='bottom')

    # add annotations in the form of a red line. the red line should fall at the value of  1/len(results_df)*100
    expected_value = 1 / len(df) * 100
    plt.axhline(y=expected_value, color='red', linestyle='--', linewidth=2)
    plt.text(plt.xlim()[1], expected_value, f'Perfectly equal dist: {expected_value:.2f}%', 
            ha='right', va='bottom', color='red')

    # calculate average distance from expected value
    df['distance'] = abs(df['percent'] - expected_value)
    average_distance = df['distance'].mean()
    std_distance = df['distance'].std()
    plt.title(f'Average distance from expected value: +/-{average_distance:.2f}%, std: {std_distance:.2f}%')

    #rotate x axis labels
    plt.xticks(rotation=90, ha='right')
    print('right')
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
    if args.output is None:
        args.output = os.path.dirname(args.input_csv)

    plot_distribution(args.input_csv, args.identifier, args.output)