import matplotlib.pyplot as plt
import numpy as np
import sys
from tkinter import Tk
from tkinter.filedialog import askopenfilename

# Hide Tkinter main window
Tk().withdraw()

# Select input file
if len(sys.argv) > 1:
    filename = sys.argv[1]
else:
    filename = askopenfilename(title="Select simulation results",
                               filetypes=[("Text files", "*.txt"), ("All files", "*.*")])
    if not filename:
        print("No file selected. Exiting...")
        exit()

print(f"Using file: {filename}")

# Load data
try:
    data = np.loadtxt(filename)
except Exception as e:
    print(f"Could not read file '{filename}': {e}")
    exit()

# Separate columns
attempts = data[:, 0] / 1e6  # Dividir entre 1e6 para que se vea en millones
dE_avg = data[:, 2]

# Filter valid values
valid = np.isfinite(dE_avg)
dE_valid = dE_avg[valid]
attempts_valid = attempts[valid]

# Sizes
label_size = 24
tick_size = 24
title_size = 24

# Create figure
fig, ax = plt.subplots(figsize=(8, 6))

# Plot mean ΔE
ax.plot(attempts_valid, dE_valid, marker='o', linestyle=' ', markersize=3, color='red', linewidth=1.2)

# Axis labels
ax.set_xlabel(r"MC steps $ (\cdot 10^6) $", fontsize=label_size)
ax.set_ylabel("Mean ΔE per block", fontsize=label_size)
ax.tick_params(axis='both', labelsize=tick_size)

# Title
ax.set_title(r"$\beta = 0.72$, disordered configuration", fontsize=title_size)

# Y-axis limits
ax.set_ylim(dE_valid.min()*1.1, dE_valid.max()*1.1)

# Grid
ax.grid(True, linestyle='--', alpha=0.6)

plt.tight_layout()
plt.show()
