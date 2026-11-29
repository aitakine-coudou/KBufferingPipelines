"""
Minimal script to visualize and compare time series from neuron-astrocyte simulations.

This script:
1. Loads simulation parameters from data/*.txt files
2. Re-runs simulations to generate time series
3. Overlays time series grouped by parameters (K_bath, Z_th, Z_s)
4. Finds and overlays similar time series based on feature similarity
"""

import os
import glob
import numpy as np
import matplotlib.pyplot as plt
from itertools import combinations
import random
from collections import defaultdict
from tqdm import tqdm
import sys
import hashlib
from datetime import datetime

# Force unbuffered output
sys.stdout.reconfigure(line_buffering=True)
sys.stderr.reconfigure(line_buffering=True)

# Import the model from features_and_running
from features_and_running import run_model

# Global output directory
OUTPUT_DIR = None

def setup_output_directory():
    """Create timestamped output directory."""
    global OUTPUT_DIR
    timestamp = datetime.now().strftime("%Y%m%d_%H%M")
    OUTPUT_DIR = os.path.join("plots", timestamp)
    os.makedirs(OUTPUT_DIR, exist_ok=True)
    print(f"Output directory: {OUTPUT_DIR}")
    return OUTPUT_DIR

# Import configuration
try:
    from visualize_config import *
except ImportError:
    print("Warning: visualize_config.py not found, using default settings")
    DATA_FOLDER = 'data'
    SAMPLE_RATE = 0.1
    MAX_TRACES_PER_GROUP = 10
    DOWNSAMPLE_FACTOR = 100
    FIGURE_DPI = 150
    N_SIMILAR_GROUPS_ALL = 3
    N_SIMILAR_GROUPS_PAIRS = 2
    SIMILARITY_THRESHOLD = 0.2
    MAX_FEATURE_PAIRS = 3
    SHOW_PLOTS = False


def parse_filename(filepath):
    """Extract parameters from filename: Kbath_{}_Zth_{}_Zs_{}_gK_{}.txt"""
    filename = os.path.basename(filepath)

    # Remove .txt extension and any duplicate suffixes like (1), (2), etc.
    filename = filename.replace('.txt', '')
    import re
    filename = re.sub(r'\(\d+\)$', '', filename)  # Remove (1), (2), etc. at end

    parts = filename.split('_')

    params = {}
    for i in range(0, len(parts)-1, 2):
        key = parts[i]
        value = float(parts[i+1])
        params[key] = value

    return params


def load_all_simulations(data_folder='data', sample_rate=1.0):
    """
    Load parameters from all .txt files and optionally sample them.

    Args:
        data_folder: Path to data directory
        sample_rate: Fraction of files to load (0.1 = 10%, 1.0 = 100%)

    Returns:
        List of parameter dictionaries
    """
    txt_files = glob.glob(os.path.join(data_folder, '*.txt'))

    # Sample if needed
    if sample_rate < 1.0:
        n_sample = max(1, int(len(txt_files) * sample_rate))
        txt_files = random.sample(txt_files, n_sample)

    print(f"Loading {len(txt_files)} simulations...")

    simulations = []
    for filepath in tqdm(txt_files, desc="Parsing files", ncols=80):
        params = parse_filename(filepath)
        simulations.append({
            'filepath': filepath,
            'K_bath': params.get('Kbath', 18.5),
            'Z_th': params.get('Zth', 250.0),
            'Z_s': params.get('Zs', 0.03),
            'g_K': params.get('gK', 20.0),
            'timeseries': None  # Will be filled when needed
        })

    return simulations


def get_cache_filename(params):
    """Generate a unique cache filename for parameters."""
    cache_dir = 'timeseries_cache'
    os.makedirs(cache_dir, exist_ok=True)

    # Create filename directly from parameters (no hash)
    # Round to avoid floating point precision issues
    kb = round(params['K_bath'], 4)
    zt = round(params['Z_th'], 2)
    zs = round(params['Z_s'], 6)
    gk = round(params['g_K'], 2)

    filename = os.path.join(cache_dir, f"K{kb}_Zt{zt}_Zs{zs}_g{gk}.npy")
    return filename


def run_simulation(params, use_cache=True):
    """
    Run a single simulation and return the time series.

    Args:
        params: Dictionary with K_bath, Z_th, Z_s, g_K
        use_cache: If True, save/load from cache
    """
    if use_cache:
        cache_file = get_cache_filename(params)

        # Try to load from cache
        if os.path.exists(cache_file):
            try:
                z = np.load(cache_file)
                return z
            except Exception as e:
                print(f"Warning: Failed to load cache {cache_file}: {e}")

    # Run the simulation
    z = run_model(
        K_bath=params['K_bath'],
        Z_th=params['Z_th'],
        Z_s=params['Z_s'],
        g_K=params['g_K']
    )

    # Save to cache
    if use_cache:
        try:
            np.save(cache_file, z)
        except Exception as e:
            print(f"Warning: Failed to save cache {cache_file}: {e}")

    return z


def group_by_parameter(simulations, param_name):
    """Group simulations by a specific parameter."""
    groups = defaultdict(list)
    for sim in simulations:
        key = sim[param_name]
        groups[key].append(sim)
    return groups


def plot_overlay_by_parameter(simulations, param_name, max_per_group=None, downsample=100):
    """
    Overlay time series grouped by a parameter.
    Saves each group as individual plot AND combined plot.

    Args:
        simulations: List of simulation dictionaries
        param_name: Parameter to group by ('K_bath', 'Z_th', 'Z_s')
        max_per_group: Max number of traces per group (None = all)
        downsample: Plot every Nth point to reduce rendering time
    """
    groups = group_by_parameter(simulations, param_name)
    n_groups = len(groups)

    # Create combined figure
    fig, axes = plt.subplots(n_groups, 1, figsize=(12, 3*n_groups), sharex=True)
    if n_groups == 1:
        axes = [axes]

    for idx, (param_value, sims) in enumerate(sorted(groups.items())):
        ax = axes[idx]

        # Limit number of traces per group if specified
        if max_per_group and len(sims) > max_per_group:
            sims = random.sample(sims, max_per_group)

        print(f"\n{param_name}={param_value:.4f}: {len(sims)} traces", flush=True)

        # Create individual plot for this group
        fig_single, ax_single = plt.subplots(1, 1, figsize=(12, 4))

        cache_hits = 0
        for sim in tqdm(sims, desc=f"  Processing", ncols=80, leave=False):
            # Check if we need to run simulation
            cache_file = get_cache_filename(sim)
            if os.path.exists(cache_file):
                cache_hits += 1

            if sim['timeseries'] is None:
                sim['timeseries'] = run_simulation(sim)

            # Plot downsampled
            z = sim['timeseries']
            t = np.arange(len(z)) * 0.01  # dt=0.01

            # Plot on both figures
            ax.plot(t[::downsample], z[::downsample], alpha=0.6, linewidth=0.8)
            ax_single.plot(t[::downsample], z[::downsample], alpha=0.6, linewidth=0.8)

            # Free memory immediately
            sim['timeseries'] = None

        print(f"  Cache: {cache_hits}/{len(sims)} hits", flush=True)

        # Format individual plot
        ax_single.set_xlabel('Time (arbitrary units)')
        ax_single.set_ylabel('Voltage (mV)')
        ax_single.set_title(f'{param_name} = {param_value:.4f} ({len(sims)} traces)')
        ax_single.grid(True, alpha=0.3)
        plt.tight_layout()

        # Save individual plot
        filename_single = os.path.join(OUTPUT_DIR, f'overlay_{param_name}_{param_value:.4f}.png')
        fig_single.savefig(filename_single, dpi=FIGURE_DPI, bbox_inches='tight')
        print(f"  Saved: {filename_single}", flush=True)
        plt.close(fig_single)

        # Format combined plot axes
        ax.set_ylabel('Voltage (mV)')
        ax.set_title(f'{param_name} = {param_value:.4f}')
        ax.grid(True, alpha=0.3)

    # Save combined plot
    axes[-1].set_xlabel('Time (arbitrary units)')
    plt.tight_layout()
    filename = os.path.join(OUTPUT_DIR, f'overlay_by_{param_name}_combined.png')
    plt.savefig(filename, dpi=FIGURE_DPI, bbox_inches='tight')
    print(f"\nSaved combined: {filename}", flush=True)
    if SHOW_PLOTS:
        plt.show()
    else:
        plt.close()


def compute_simple_features(z):
    """
    Compute simple features from time series for similarity comparison.

    Returns:
        Dictionary of features
    """
    # Compute gradient in final 20% of time series to detect resting state
    final_portion = int(len(z) * 0.2)
    final_gradient = np.mean(np.abs(np.diff(z[-final_portion:])))
    final_std = np.std(z[-final_portion:])

    # Check if ending in resting state (low gradient + near typical resting potential + low variance)
    # final_std < 0.5 filters out bursting traces with oscillations
    is_resting = (final_gradient < 0.01) and (-75 < z[-1] < -65) and (final_std < 0.7)

    return {
        'mean': np.mean(z),
        'std': np.std(z),
        'min': np.min(z),
        'max': np.max(z),
        'final_value': z[-1],
        'mean_gradient': np.mean(np.abs(np.diff(z))),
        'final_gradient': final_gradient,
        'final_std': final_std,
        'is_resting': 1 if is_resting else 0
    }


def compute_similarity(features1, features2):
    """
    Compute normalized Euclidean distance between two feature dictionaries.
    Lower is more similar.
    """
    # Normalize each feature and compute distance
    distances = []
    for key in features1.keys():
        if key in features2:
            # Avoid division by zero
            scale = max(abs(features1[key]), abs(features2[key]), 1e-10)
            dist = abs(features1[key] - features2[key]) / scale
            distances.append(dist)

    return np.sqrt(np.mean(np.array(distances)**2))


def find_similar_simulations(simulations, n_groups=5, similarity_threshold=0.2):
    """
    Find groups of similar simulations based on all features.

    Args:
        simulations: List of simulation dictionaries
        n_groups: Number of similarity groups to find
        similarity_threshold: Max distance to be considered similar

    Returns:
        List of lists of similar simulations
    """
    print("Computing features for all simulations...")

    # Ensure all simulations have been run
    for sim in tqdm(simulations, desc="Running simulations", ncols=80):
        if sim['timeseries'] is None:
            sim['timeseries'] = run_simulation(sim)
        sim['features'] = compute_simple_features(sim['timeseries'])

    # Find similar groups using simple clustering
    used = set()
    similar_groups = []

    for i, sim1 in enumerate(simulations):
        if i in used:
            continue

        group = [sim1]
        used.add(i)

        for j, sim2 in enumerate(simulations):
            if j <= i or j in used:
                continue

            similarity = compute_similarity(sim1['features'], sim2['features'])

            if similarity < similarity_threshold:
                group.append(sim2)
                used.add(j)

        if len(group) > 1:
            similar_groups.append(group)

        if len(similar_groups) >= n_groups:
            break

    return similar_groups


def plot_similar_groups(similar_groups, downsample=100):
    """Plot overlays of similar simulation groups."""
    n_groups = len(similar_groups)

    # Increase height per plot to avoid smashing
    fig, axes = plt.subplots(n_groups, 1, figsize=(14, 5*n_groups), sharex=True)

    if n_groups == 1:
        axes = [axes]

    for idx, group in enumerate(similar_groups):
        ax = axes[idx]

        for sim in group:
            z = sim['timeseries']
            t = np.arange(len(z)) * 0.01
            # Include Z_s in label
            label = f"K={sim['K_bath']:.1f}, Zth={sim['Z_th']:.1f}, Zs={sim['Z_s']:.4f}"
            ax.plot(t[::downsample], z[::downsample], alpha=0.7, linewidth=1, label=label)

        ax.set_ylabel('Voltage (mV)')
        ax.set_title(f'Similar Group {idx+1} ({len(group)} traces)')
        # Move legend outside
        ax.legend(fontsize=8, loc='upper left', bbox_to_anchor=(1.0, 1.0))
        ax.grid(True, alpha=0.3)

    axes[-1].set_xlabel('Time (arbitrary units)')
    plt.tight_layout()
    filename = os.path.join(OUTPUT_DIR, 'overlay_similar_all_features.png')
    plt.savefig(filename, dpi=FIGURE_DPI, bbox_inches='tight')
    print(f"Saved: {filename}")
    if SHOW_PLOTS:
        plt.show()
    else:
        plt.close()


def find_similar_by_two_features(simulations, feature1, feature2, n_groups=3):
    """
    Find similar simulations based on just two features.

    Args:
        simulations: List of simulation dictionaries
        feature1, feature2: Feature names (e.g., 'mean', 'std')
        n_groups: Number of groups to find
    """
    # Ensure features are computed
    for sim in simulations:
        if 'features' not in sim:
            if sim['timeseries'] is None:
                sim['timeseries'] = run_simulation(sim)
            sim['features'] = compute_simple_features(sim['timeseries'])

    # Simple 2D clustering
    used = set()
    similar_groups = []

    for i, sim1 in enumerate(simulations):
        if i in used:
            continue

        group = [sim1]
        used.add(i)

        f1_ref = sim1['features'][feature1]
        f2_ref = sim1['features'][feature2]

        for j, sim2 in enumerate(simulations):
            if j <= i or j in used:
                continue

            f1 = sim2['features'][feature1]
            f2 = sim2['features'][feature2]

            # Normalized distance in 2D feature space
            scale1 = max(abs(f1_ref), abs(f1), 1e-10)
            scale2 = max(abs(f2_ref), abs(f2), 1e-10)

            dist = np.sqrt(((f1-f1_ref)/scale1)**2 + ((f2-f2_ref)/scale2)**2)

            if dist < 0.2:  # Threshold
                group.append(sim2)
                used.add(j)

        if len(group) > 1:
            similar_groups.append(group)

        if len(similar_groups) >= n_groups:
            break

    return similar_groups


def find_similar_by_single_feature(simulations, feature_name, n_groups=3, use_exact=False):
    """
    Find similar simulations based on a single feature.

    Args:
        simulations: List of simulation dictionaries
        feature_name: Feature name to compare
        n_groups: Number of groups to find
        use_exact: If True, use exact matching (for integers)
    """
    # Ensure features are computed
    for sim in simulations:
        if 'features' not in sim:
            if sim['timeseries'] is None:
                sim['timeseries'] = run_simulation(sim)
            sim['features'] = compute_simple_features(sim['timeseries'])

    if use_exact:
        # Exact matching - group by exact feature value
        from collections import defaultdict
        groups_dict = defaultdict(list)

        for sim in simulations:
            # Round to handle floating point precision for "integer" values
            key = round(sim['features'][feature_name])
            groups_dict[key].append(sim)

        # Get groups with multiple members, sorted by size
        similar_groups = [group for group in groups_dict.values() if len(group) > 1]
        similar_groups.sort(key=len, reverse=True)
        return similar_groups[:n_groups]

    else:
        # Threshold-based similarity
        used = set()
        similar_groups = []

        for i, sim1 in enumerate(simulations):
            if i in used:
                continue

            group = [sim1]
            used.add(i)

            f_ref = sim1['features'][feature_name]

            for j, sim2 in enumerate(simulations):
                if j <= i or j in used:
                    continue

                f = sim2['features'][feature_name]

                # Normalized distance
                scale = max(abs(f_ref), abs(f), 1e-10)
                dist = abs(f - f_ref) / scale

                if dist < 0.15:  # Threshold
                    group.append(sim2)
                    used.add(j)

            if len(group) > 1:
                similar_groups.append(group)

            if len(similar_groups) >= n_groups:
                break

        return similar_groups


def plot_similar_by_single_feature(similar_groups, feature_name, use_exact=False, downsample=100):
    """Plot overlays of simulations similar in a single feature."""
    n_groups = len(similar_groups)

    if n_groups == 0:
        print(f"No similar groups found for {feature_name}")
        return

    # Increase height per plot to avoid smashing
    fig, axes = plt.subplots(n_groups, 1, figsize=(14, 5*n_groups), sharex=True)

    if n_groups == 1:
        axes = [axes]

    for idx, group in enumerate(similar_groups):
        ax = axes[idx]

        feature_values = []
        for sim in group:
            z = sim['timeseries']
            t = np.arange(len(z)) * 0.01
            f_val = sim['features'][feature_name]
            feature_values.append(f_val)

            label = (f"K={sim['K_bath']:.1f}, Zth={sim['Z_th']:.0f}, Zs={sim['Z_s']:.4f}, "
                    f"{feature_name}={f_val:.2f}")
            ax.plot(t[::downsample], z[::downsample], alpha=0.7, linewidth=1, label=label)

        ax.set_ylabel('Voltage (mV)')

        if use_exact:
            title = f'{feature_name} = {feature_values[0]:.0f} (exact match, {len(group)} traces)'
        else:
            title = f'{feature_name} ≈ {np.mean(feature_values):.2f} ± {np.std(feature_values):.2f} ({len(group)} traces)'

        ax.set_title(title)
        ax.set_title(title)
        # Move legend outside to the right
        ax.legend(fontsize=8, loc='upper left', bbox_to_anchor=(1.0, 1.0))
        ax.grid(True, alpha=0.3)

    axes[-1].set_xlabel('Time (arbitrary units)')

    filename = os.path.join(OUTPUT_DIR, f'overlay_similar_{feature_name}.png')
    plt.tight_layout()
    plt.savefig(filename, dpi=FIGURE_DPI, bbox_inches='tight')
    print(f"Saved: {filename}")
    if SHOW_PLOTS:
        plt.show()
    else:
        plt.close()


def plot_similar_by_two_features(similar_groups, feature1, feature2, downsample=100):
    """Plot overlays of simulations similar in two features."""
    n_groups = len(similar_groups)

    if n_groups == 0:
        print(f"No similar groups found for {feature1} and {feature2}")
        return

    # Increase height per plot
    fig, axes = plt.subplots(n_groups, 1, figsize=(14, 5*n_groups), sharex=True)

    if n_groups == 1:
        axes = [axes]

    for idx, group in enumerate(similar_groups):
        ax = axes[idx]

        for sim in group:
            z = sim['timeseries']
            t = np.arange(len(z)) * 0.01
            label = (f"K={sim['K_bath']:.1f}, Zth={sim['Z_th']:.0f}, Zs={sim['Z_s']:.4f}, "
                    f"{feature1}={sim['features'][feature1]:.2f}, "
                    f"{feature2}={sim['features'][feature2]:.2f}")
            ax.plot(t[::downsample], z[::downsample], alpha=0.7, linewidth=1, label=label)

        ax.set_ylabel('Voltage (mV)')
        ax.set_title(f'Similar by {feature1} & {feature2} - Group {idx+1}')
        ax.set_title(f'Similar by {feature1} & {feature2} - Group {idx+1}')
        # Move legend outside
        ax.legend(fontsize=8, loc='upper left', bbox_to_anchor=(1.0, 1.0))
        ax.grid(True, alpha=0.3)

    axes[-1].set_xlabel('Time (arbitrary units)')

    filename = os.path.join(OUTPUT_DIR, f'overlay_similar_{feature1}_{feature2}.png')
    plt.tight_layout()
    plt.savefig(filename, dpi=FIGURE_DPI, bbox_inches='tight')
    print(f"Saved: {filename}")
    if SHOW_PLOTS:
        plt.show()
    else:
        plt.close()


def filter_resting_state_simulations(simulations):
    """Filter to only resting state simulations using existing features."""
    from filter_resting_state import parse_feature_file, is_resting_state

    print("Filtering for resting state simulations...")
    resting_sims = []

    for sim in simulations:
        # Parse the feature file
        data = parse_feature_file(sim['filepath'])
        if is_resting_state(data):
            resting_sims.append(sim)

    print(f"  Resting state: {len(resting_sims)}/{len(simulations)} ({100*len(resting_sims)/len(simulations):.1f}%)")
    return resting_sims


def main():
    """Main execution function."""

    print("=" * 60)
    print("TIME SERIES VISUALIZATION (RESTING STATE ONLY)")
    print("=" * 60)
    print(f"Configuration:")
    print(f"  - Data folder: {DATA_FOLDER}")
    print(f"  - Sample rate: {SAMPLE_RATE*100:.0f}%")
    print(f"  - Max traces per group: {MAX_TRACES_PER_GROUP}")
    print(f"  - Downsample factor: {DOWNSAMPLE_FACTOR}")
    print(f"  - Show plots: {SHOW_PLOTS}")
    print("=" * 60)

    # Setup output directory
    setup_output_directory()

    # Load simulations
    simulations = load_all_simulations(DATA_FOLDER, sample_rate=SAMPLE_RATE)
    print(f"\nLoaded {len(simulations)} simulations")

    # Filter for resting state
    simulations = filter_resting_state_simulations(simulations)

    if len(simulations) == 0:
        print("\n⚠️  No resting state simulations in sample!")
        return

    # Check cache status
    cache_dir = 'timeseries_cache'
    if os.path.exists(cache_dir):
        n_cached = len([f for f in os.listdir(cache_dir) if f.endswith('.npy')])
        print(f"Cache: {n_cached} time series already cached")
    else:
        print("Cache: No cached time series yet")

    print()

    # 1. Find and plot similar simulations (all features)
    print("\n" + "=" * 60)
    print("1. FIND SIMILAR SIMULATIONS (ALL FEATURES)")
    print("=" * 60)
    similar_groups = find_similar_simulations(simulations,
                                              n_groups=N_SIMILAR_GROUPS_ALL,
                                              similarity_threshold=SIMILARITY_THRESHOLD)
    print(f"Found {len(similar_groups)} similar groups")
    if similar_groups:
        plot_similar_groups(similar_groups, downsample=DOWNSAMPLE_FACTOR)

    # 2. Find similar by individual features
    print("\n" + "=" * 60)
    print("2. FIND SIMILAR SIMULATIONS (INDIVIDUAL FEATURES)")
    print("=" * 60)

    feature_names = ['mean', 'std', 'min', 'max', 'final_value', 'mean_gradient']

    # Determine which features should use exact matching
    if simulations and 'features' in simulations[0]:
        for feat_name in feature_names:
            sample_values = [simulations[i]['features'][feat_name]
                           for i in range(min(10, len(simulations)))]
            is_integer = all(abs(v - round(v)) < 1e-6 for v in sample_values)

            print(f"\nAnalyzing similarity by {feat_name} ({'exact match' if is_integer else 'threshold'})...")
            groups = find_similar_by_single_feature(simulations, feat_name,
                                                   n_groups=N_SIMILAR_GROUPS_PAIRS,
                                                   use_exact=is_integer)
            if groups:
                plot_similar_by_single_feature(groups, feat_name,
                                              use_exact=is_integer,
                                              downsample=DOWNSAMPLE_FACTOR)

    # 3. Find similar by pairs of features
    print("\n" + "=" * 60)
    print("3. FIND SIMILAR SIMULATIONS (PAIRS OF FEATURES)")
    print("=" * 60)

    feature_pairs = list(combinations(feature_names, 2))
    n_pairs = MAX_FEATURE_PAIRS if MAX_FEATURE_PAIRS else len(feature_pairs)
    feature_pairs = feature_pairs[:n_pairs]

    for feat1, feat2 in feature_pairs:
        print(f"\nAnalyzing similarity by {feat1} and {feat2}...")
        groups = find_similar_by_two_features(simulations, feat1, feat2,
                                              n_groups=N_SIMILAR_GROUPS_PAIRS)
        if groups:
            plot_similar_by_two_features(groups, feat1, feat2,
                                        downsample=DOWNSAMPLE_FACTOR)

    # 4. Overlay by K_bath
    print("\n" + "=" * 60)
    print("4. OVERLAY BY K_BATH")
    print("=" * 60)
    plot_overlay_by_parameter(simulations, 'K_bath',
                              max_per_group=MAX_TRACES_PER_GROUP,
                              downsample=DOWNSAMPLE_FACTOR)

    # 5. Overlay by Z_th
    print("\n" + "=" * 60)
    print("5. OVERLAY BY Z_TH")
    print("=" * 60)
    plot_overlay_by_parameter(simulations, 'Z_th',
                              max_per_group=MAX_TRACES_PER_GROUP,
                              downsample=DOWNSAMPLE_FACTOR)

    # 6. Overlay by Z_s
    print("\n" + "=" * 60)
    print("6. OVERLAY BY Z_S")
    print("=" * 60)
    plot_overlay_by_parameter(simulations, 'Z_s',
                              max_per_group=MAX_TRACES_PER_GROUP,
                              downsample=DOWNSAMPLE_FACTOR)

    print("\n" + "=" * 60)
    print(f"DONE! All plots saved to: {OUTPUT_DIR}")
    print("=" * 60)


if __name__ == '__main__':
    main()
