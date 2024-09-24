import pandas as pd
import numpy as np 
import seaborn as sns
import matplotlib.pyplot as plt

sns.set_context("poster")

# Load the data
epitope_sets = pd.read_csv('sample_v123-input.csv')  # Contains epitope information for each sequence. The file referenced here incomplete!!!
counts = pd.read_csv('variant_balance_var_region.csv')  # Contains count information for each sequence

# Filter out sequences with zero counts
counts = counts[counts['counts'] >= 1].copy()

# Extract the sequence ID from the 'vector' column
counts['ID'] = counts['vector'].str.split('_').str[0].astype(int)

# Merge the count data with the epitope data based on sequence ID
merged_df = pd.merge(counts, epitope_sets, left_on='ID', right_on='Seq #', how='inner')

def count_epitopes(row):
    # Extract unique epitopes from the three slot columns
    # We use a set to automatically remove duplicates
    epitopes = set([row['Slot 1 Epitope'], row['Slot 2 Epitope'], row['Slot 3 Epitope']])
    
    # Get the count for this sequence
    count = row['counts']
    
    # Create a dictionary where each epitope is associated with the sequence count
    # We only include epitopes that are not NaN (pd.notna(epitope))
    return {epitope: count for epitope in epitopes if pd.notna(epitope)}

# Apply the count_epitopes function to each row of the merged dataframe
# This creates a series where each element is a dictionary of epitopes and their counts for that row
epitope_counts = merged_df.apply(count_epitopes, axis=1)

# Initialize a dictionary to store the total counts for each epitope
total_counts = {}

# Iterate through the series of dictionaries
for count_dict in epitope_counts:
    for epitope, count in count_dict.items():
        # If we've seen this epitope before, add to its count
        if epitope in total_counts:
            total_counts[epitope] += count
        # If this is a new epitope, initialize its count
        else:
            total_counts[epitope] = count

# Convert the total_counts dictionary to a DataFrame for easier manipulation
result_df = pd.DataFrame.from_dict(total_counts, orient='index', columns=['Total Count'])

# Sort the DataFrame by Total Count in descending order
result_df = result_df.sort_values('Total Count', ascending=False)

# Reset the index to make 'Epitope' a column
result_df = result_df.reset_index().rename(columns={'index': 'Epitope'})
result_df['pct'] = (result_df['Total Count'] / result_df['Total Count'].sum()) * 100


# Create the categorical plot
plt.figure(figsize=(12, 8))
ax = sns.barplot(x='Epitope', y='pct', data=result_df)
plt.xticks(rotation=80)
plt.title('Epitope Counts')


# Add annotations for highest and lowest values
highest_value = result_df['pct'].max()
lowest_value = result_df['pct'].min()

plt.ylim(0, round(highest_value+1))

highest_index = result_df['pct'].idxmax()
lowest_index = result_df['pct'].idxmin()

ax.text(highest_index, highest_value, f'{highest_value:.2f}%', 
        ha='center', va='bottom')
ax.text(lowest_index, lowest_value, f'{lowest_value:.2f}%', 
        ha='center', va='bottom')

# add annotations in the form of a red line. the red line should fall at the value of  1/len(results_df)*100
expected_value = 1 / len(result_df) * 100
plt.axhline(y=expected_value, color='red', linestyle='--', linewidth=2)
plt.text(plt.xlim()[1], expected_value, f'Perfectly equal dist: {expected_value:.2f}%', 
         ha='right', va='bottom', color='red')


plt.tight_layout()
plt.savefig('epitope_counts_plot_v123.png')
plt.close()


## residuals
# Calculate the expected value
expected_value = 1 / len(result_df) * 100

# Calculate the residuals (distance from expected value)
result_df['residual'] = result_df['pct'] - expected_value

# Sort the DataFrame by residual in descending order
result_df = result_df.sort_values('residual', ascending=False)

# Create the residuals plot
plt.figure(figsize=(12, 8))
ax = sns.scatterplot(x='Epitope', y='residual', data=result_df)
plt.xticks(rotation=80)
plt.title('Difference from Expected Epitope Frequency')
plt.ylabel('Residual (Observed - Expected) %')

# Add a horizontal line at y=0
plt.axhline(y=0, color='red', linestyle='--', linewidth=2)

# # Add annotations for highest and lowest residuals
# highest_residual = result_df['residual'].max()
# lowest_residual = result_df['residual'].min()

# highest_index = result_df['residual'].idxmax()
# lowest_index = result_df['residual'].idxmin()

# ax.text(highest_index, highest_residual, f'{highest_residual:.2f}%', 
#         ha='center', va='bottom')
# ax.text(lowest_index, lowest_residual, f'{lowest_residual:.2f}%', 
#         ha='center', va='top')

plt.tight_layout()
# plt.savefig('epitope_residuals_plot_v123.png')
# plt.close()