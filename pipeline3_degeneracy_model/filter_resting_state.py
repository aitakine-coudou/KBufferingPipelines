"""
Filter simulations by resting state using EXISTING features from data/*.txt files.
Much faster since we don't need to re-run simulations!
"""

import os
import glob
import numpy as np
import matplotlib.pyplot as plt
import pandas as pd

# Import parsing from neuroglia_degeneracy_zadaptation.py
import sys
sys.path.insert(0, os.getcwd())

from neuroglia_degeneracy_zadaptation import (
    split_commas_outside_brackets,
    safe_parse_value
)


def parse_feature_file(filepath):
    """Parse a single .txt file to extract parameters and features."""
    with open(filepath, "r", encoding="utf-8") as f:
        raw_lines = [ln.rstrip("\n") for ln in f]

    lines = [ln.strip() for ln in raw_lines if ln.strip() != ""]
    data = {}

    for line in lines:
        # Handle header-like lines containing multiple k=v pairs
        if ',' in line and '=' in line and ':' not in line:
            pairs = split_commas_outside_brackets(line)
            for pair in pairs:
                if '=' in pair:
                    k, v = pair.split('=', 1)
                    key = k.strip()
                    value = v.strip()
                    data[key] = safe_parse_value(value)
            continue

        # Handle single key-value pairs
        if ':' in line:
            k, v = line.split(':', 1)
        elif '=' in line:
            k, v = line.split('=', 1)
        else:
            continue

        key = k.strip()
        value = v.strip()
        data[key] = safe_parse_value(value)

    return data


def is_resting_state(data):
    """
    Determine if simulation ended in resting state.

    Criteria:
    - last_peak_relative_pos <= 0.8 (last burst happened before 80% of simulation)
    - last_value in resting potential range (-75 to -65 mV)
    - OR last_peak_relative_pos == 0 (no bursts at all)
    """
    last_peak_pos = data.get('last_peak_relative_pos', 1.0)
    last_value = data.get('last_value', 0)

    # No bursting at all, or bursting stopped before 80%
    if last_peak_pos == 0 or last_peak_pos <= 0.8:
        # Check if final value is in resting range
        if -75 < last_value < -65:
            return True

    return False


def main():
    print("=" * 60)
    print("RESTING STATE FILTER (using existing features)")
    print("=" * 60)

    # Load all feature files
    data_folder = 'data'
    txt_files = sorted(glob.glob(os.path.join(data_folder, '*.txt')))

    print(f"\nLoading {len(txt_files)} feature files...")

    all_data = []
    resting_data = []
    non_resting_data = []

    for filepath in txt_files:
        data = parse_feature_file(filepath)
        data['filepath'] = filepath
        all_data.append(data)

        if is_resting_state(data):
            resting_data.append(data)
        else:
            non_resting_data.append(data)

    print(f"\nResults:")
    print(f"  Total simulations: {len(all_data)}")
    print(f"  Resting state:     {len(resting_data)} ({100*len(resting_data)/len(all_data):.1f}%)")
    print(f"  Non-resting:       {len(non_resting_data)} ({100*len(non_resting_data)/len(all_data):.1f}%)")

    # Analyze distributions
    print("\n" + "=" * 60)
    print("ANALYZING DISTRIBUTIONS")
    print("=" * 60)

    last_peak_positions = [d.get('last_peak_relative_pos', 0) for d in all_data]
    last_values = [d.get('last_value', 0) for d in all_data]

    print(f"\nlast_peak_relative_pos:")
    print(f"  Min: {min(last_peak_positions):.3f}")
    print(f"  Max: {max(last_peak_positions):.3f}")
    print(f"  Mean: {np.mean(last_peak_positions):.3f}")
    print(f"  < 0.3: {sum(1 for p in last_peak_positions if p < 0.3)} ({100*sum(1 for p in last_peak_positions if p < 0.3)/len(last_peak_positions):.1f}%)")

    print(f"\nlast_value:")
    print(f"  Min: {min(last_values):.2f} mV")
    print(f"  Max: {max(last_values):.2f} mV")
    print(f"  Mean: {np.mean(last_values):.2f} mV")
    print(f"  In [-75, -65]: {sum(1 for v in last_values if -75 < v < -65)} ({100*sum(1 for v in last_values if -75 < v < -65)/len(last_values):.1f}%)")

    # Plot distributions
    fig, axes = plt.subplots(1, 2, figsize=(12, 4))

    axes[0].hist(last_peak_positions, bins=50, edgecolor='black', alpha=0.7)
    axes[0].axvline(0.3, color='red', linestyle='--', linewidth=2, label='Threshold (0.3)')
    axes[0].set_xlabel('last_peak_relative_pos')
    axes[0].set_ylabel('Count')
    axes[0].set_title('Last Peak Position Distribution')
    axes[0].legend()
    axes[0].grid(True, alpha=0.3)

    axes[1].hist(last_values, bins=50, edgecolor='black', alpha=0.7)
    axes[1].axvline(-75, color='red', linestyle='--', linewidth=2, label='Resting range')
    axes[1].axvline(-65, color='red', linestyle='--', linewidth=2)
    axes[1].set_xlabel('last_value (mV)')
    axes[1].set_ylabel('Count')
    axes[1].set_title('Final Voltage Distribution')
    axes[1].legend()
    axes[1].grid(True, alpha=0.3)

    plt.tight_layout()
    plt.savefig('resting_state_distributions.png', dpi=150, bbox_inches='tight')
    print(f"\nSaved: resting_state_distributions.png")
    plt.close()

    # Save resting state parameter combinations
    print("\n" + "=" * 60)
    print("RESTING STATE PARAMETER COMBINATIONS")
    print("=" * 60)

    if resting_data:
        print(f"\nShowing first 20 resting-state simulations:")
        for i, d in enumerate(resting_data[:20]):
            print(f"  {i+1}. K_bath={d['K_bath']:.2f}, Z_th={d['Z_th']:.1f}, Z_s={d['Z_s']:.4f} | "
                  f"last_peak_pos={d.get('last_peak_relative_pos', 0):.3f}, "
                  f"last_value={d.get('last_value', 0):.2f}")

        # Save to file
        with open('resting_state_params.txt', 'w') as f:
            f.write("# Simulations ending in resting state\n")
            f.write("# Format: K_bath, Z_th, Z_s, g_K, last_peak_relative_pos, last_value\n")
            for d in resting_data:
                f.write(f"{d['K_bath']:.4f}, {d['Z_th']:.2f}, {d['Z_s']:.6f}, {d['g_K']:.2f}, "
                       f"{d.get('last_peak_relative_pos', 0):.4f}, {d.get('last_value', 0):.2f}\n")

        print(f"\nSaved all {len(resting_data)} resting-state parameters to: resting_state_params.txt")

    print("\n" + "=" * 60)
    print("DONE!")
    print("=" * 60)


if __name__ == '__main__':
    main()
