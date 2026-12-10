import matplotlib.pyplot as plt
import numpy as np

# Generate some example data (e.g., normally distributed)
data = np.random.normal(loc=0, scale=1, size=1000)

# Plot the histogram
fig, ax = plt.subplots()
n, bins, patches = ax.hist(data, bins=30, color='lightblue', edgecolor='black', alpha=0.7)

# Calculate the mean and standard deviation
mean = np.mean(data)
std_dev = np.std(data)

# Add lines for mean and standard deviations
ax.axvline(mean, color='red', linestyle='dashed', linewidth=2, label=f'Mean = {mean:.2f}')
ax.axvline(mean + std_dev, color='green', linestyle='dashed', linewidth=2, label=f'+1 Std Dev = {mean + std_dev:.2f}')
ax.axvline(mean - std_dev, color='green', linestyle='dashed', linewidth=2, label=f'-1 Std Dev = {mean - std_dev:.2f}')

# Optionally, shade the area within one standard deviation
ax.fill_between([0, max(n)], 10, 50, color='green', alpha=0.2)

# Add a legend
ax.legend()

# Show the plot
plt.show()
