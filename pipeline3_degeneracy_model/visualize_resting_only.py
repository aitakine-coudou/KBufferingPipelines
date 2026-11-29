"""
Visualize only time series that end in resting state.
"""

import os
import glob
import numpy as np
import matplotlib.pyplot as plt
from tqdm import tqdm
import sys

sys.stdout.reconfigure(line_buffering=True)

from visualize_timeseries import (
    parse_filename,
    load_all_simulations,
    run_simulation,
    compute_simple_features,
    get_cache_filename,
    plot_overlay_by_parameter,
    setup_output_directory,
    find_similar_simulations,
    plot_similar_groups,
    find_similar_by_single_feature,
    plot_similar_by_single_feature,
    OUTPUT_DIR  # We need to access this
)

from visualize_config import *

# Import from features_and_running for ionic current computation
from features_and_running import compute_currents_and_derivatives, full_model
from numba import njit
from collections import defaultdict
import multiprocessing
from functools import partial


def worker_simulation(args):
    """
    Worker function for parallel simulation.
    Runs simulation to ensure cache exists, but only returns parameters
    to avoid BrokenPipeError from sending huge arrays through pipes.
    
    Args:
        args: tuple (sim_params, t_final)
    Returns:
        tuple: (K_bath, Z_th, Z_s, g_K, filepath, t_final) - only primitives, no arrays
    """
    sim, t_final = args
    # Run simulation to ensure cache exists
    # Results are cached, so we don't need to return them
    run_model_with_currents(
        K_bath=sim['K_bath'],
        Z_th=sim['Z_th'],
        Z_s=sim['Z_s'],
        g_K=sim['g_K'],
        use_cache=True,
        t_final=t_final
    )
    # Return only primitive values (no arrays, no dicts with potential arrays)
    # This prevents BrokenPipeError from sim dict containing cached timeseries
    return sim['K_bath'], sim['Z_th'], sim['Z_s'], sim['g_K'], sim['filepath'], t_final


def select_degenerate_representatives(sims, n=4, v_tol=1.0):
    """
    Selects 'n' simulations to demonstrate degeneracy:
    It finds traces that have the SAME function (Resting Potential)
    but MAXIMALLY DIFFERENT structure (Z_th, Z_s parameters).
    
    Args:
        sims: List of simulation dictionaries.
        n: Number of representative traces to select.
        v_tol: Voltage tolerance window (mV) to consider potentials "identical".
    
    Returns:
        List of selected simulation dictionaries.
    """
    if not sims:
        return []
    
    # Check if simulations have features computed
    # If not, fall back to simple selection
    if not all('features' in s and s['features'] is not None for s in sims):
        return sims[:n]
    
    # --- Step A: Find the Iso-Potential Group ---
    # We want the voltage range that has the MOST solutions (the robust manifold)
    final_values = [s['features']['final_value'] for s in sims]
    
    if not final_values:
        return sims[:n]

    # Create a histogram to find the "mode" (most common resting potential)
    # This ensures we pick the voltage level where the system is most robust
    hist, bin_edges = np.histogram(final_values, bins='auto')
    mode_bin_idx = np.argmax(hist)
    mode_v_curr = (bin_edges[mode_bin_idx] + bin_edges[mode_bin_idx+1]) / 2
    
    # Filter for simulations that ended near this mode voltage
    candidates = [
        s for s in sims 
        if abs(s['features']['final_value'] - mode_v_curr) < v_tol
    ]
    
    # Fallback: If strict filtering leaves too few traces, widen the net or take all
    if len(candidates) < n:
        candidates = sims

    # If we still have fewer than n, just return what we have
    if len(candidates) <= n:
        return candidates

    # --- Step B: Maximize Parameter Diversity (Greedy Selection) ---
    # We want to show that "Very different parameters = Same Voltage"
    
    # Extract parameters
    z_ths = np.array([s['Z_th'] for s in candidates])
    z_ss = np.array([s['Z_s'] for s in candidates])
    
    # Normalize parameters to 0-1 so distance calculations are fair
    # (otherwise Z_th ~100 would dominate Z_s ~0.01)
    norm_zth = (z_ths - z_ths.min()) / (np.ptp(z_ths) + 1e-9)
    norm_zs = (z_ss - z_ss.min()) / (np.ptp(z_ss) + 1e-9)
    points = np.column_stack((norm_zth, norm_zs))
    
    # Algorithm:
    # 1. Pick the trace with the lowest overall parameter magnitude (arbitrary start)
    # 2. Pick the next trace that is FURTHEST from the first.
    # 3. Pick the next trace that is FURTHEST from the existing set.
    
    start_idx = np.argmin(np.sum(points, axis=1))
    selected_indices = [start_idx]
    
    while len(selected_indices) < n:
        remaining_indices = [i for i in range(len(candidates)) if i not in selected_indices]
        
        # Calculate min distance from each candidate to the set of already selected points
        dists_to_set = []
        for i in remaining_indices:
            # Distance to the nearest selected point
            d = np.min([np.linalg.norm(points[i] - points[sel]) for sel in selected_indices])
            dists_to_set.append(d)
        
        # Select the candidate that maximizes this minimum distance (the most unique one)
        best_candidate_idx = remaining_indices[np.argmax(dists_to_set)]
        selected_indices.append(best_candidate_idx)
        
    return [candidates[i] for i in selected_indices]



def filter_resting_state(simulations):
    """
    Filter simulations to only those ending in resting state.
    Returns list of resting simulations and statistics.
    """
    print("Analyzing resting state for all simulations...")

    resting_sims = []
    non_resting_sims = []

    for sim in tqdm(simulations, desc="Checking resting state", ncols=80):
        if sim['timeseries'] is None:
            sim['timeseries'] = run_simulation(sim)

        features = compute_simple_features(sim['timeseries'])
        sim['features'] = features

        if features['is_resting'] == 1:
            resting_sims.append(sim)
        else:
            non_resting_sims.append(sim)

        # Free memory
        sim['timeseries'] = None

    print(f"\nResults:")
    print(f"  Resting state: {len(resting_sims)} ({100*len(resting_sims)/len(simulations):.1f}%)")
    print(f"  Non-resting:   {len(non_resting_sims)} ({100*len(non_resting_sims)/len(simulations):.1f}%)")

    return resting_sims, non_resting_sims


def worker_compute_features(sim):
    """
    Worker function to compute features for a single simulation.
    """
    if 'features' not in sim:
        if sim['timeseries'] is None:
            # This might be slow if we have to run simulation here
            # Ideally timeseries should be loaded or cached
            sim['timeseries'] = run_simulation(sim)
        sim['features'] = compute_simple_features(sim['timeseries'])
        # Clear timeseries to save memory if needed, but we might need it later
        # sim['timeseries'] = None 
    return sim


def analyze_resting_criteria(simulations):
    """Analyze what values of final_gradient and final_value exist."""
    print("\nAnalyzing resting state criteria...")

    final_gradients = []
    final_values = []
    final_stds = []
    
    # Use parallel processing to compute features
    # Filter out sims that already have features to avoid redundant work
    sims_needing_features = [s for s in simulations if 'features' not in s]
    
    if sims_needing_features:
        print(f"Computing features for {len(sims_needing_features)} simulations in parallel...")
        n_workers = max(1, multiprocessing.cpu_count() - 1)
        
        with multiprocessing.Pool(processes=n_workers) as pool:
            # Use imap to show progress
            results = list(tqdm(pool.imap(worker_compute_features, sims_needing_features), 
                               total=len(sims_needing_features), 
                               desc="Computing features", 
                               ncols=80))
            
        # Update original simulations list with computed features
        # We need to map back results to original simulations
        # Since we filtered, we can't just assign by index.
        # But we can create a map from filepath (unique ID) to features
        features_map = {s['filepath']: s['features'] for s in results}
        
        for sim in simulations:
            if sim['filepath'] in features_map:
                sim['features'] = features_map[sim['filepath']]
                # Also update timeseries if it was computed in worker? 
                # No, worker runs in separate process, memory not shared.
                # If run_simulation was called in worker, we don't get the timeseries back unless we return it.
                # worker_compute_features returns 'sim' which has 'timeseries'.
                # So we should update it.
                # However, transferring large arrays back from worker might be slow.
                # For now, let's just get features.
                pass

    for sim in simulations:
        # If features still missing (e.g. failed), skip
        if 'features' in sim and sim['features'] is not None:
            final_gradients.append(sim['features']['final_gradient'])
            final_values.append(sim['features']['final_value'])
            final_stds.append(sim['features']['final_std'])

    if not final_gradients:
        print("No features computed!")
        return

    print(f"\nFinal gradient range: [{min(final_gradients):.4f}, {max(final_gradients):.4f}]")
    print(f"Final value range: [{min(final_values):.2f}, {max(final_values):.2f}] mV")
    print(f"Final std range: [{min(final_stds):.4f}, {max(final_stds):.4f}]")

    # Plot distributions
    fig, axes = plt.subplots(1, 3, figsize=(15, 4))

    axes[0].hist(final_gradients, bins=50, edgecolor='black')
    axes[0].axvline(0.01, color='red', linestyle='--', label='Threshold (0.01)')
    axes[0].set_xlabel('Final Gradient')
    axes[0].set_ylabel('Count')
    axes[0].set_title('Distribution of Final Gradient')
    axes[0].legend()

    axes[1].hist(final_values, bins=50, edgecolor='black')
    axes[1].axvline(-75, color='red', linestyle='--', label='Resting range')
    axes[1].axvline(-65, color='red', linestyle='--')
    axes[1].set_xlabel('Final Voltage (mV)')
    axes[1].set_ylabel('Count')
    axes[1].set_title('Distribution of Final Voltage')
    axes[1].legend()

    axes[2].hist(final_stds, bins=50, edgecolor='black')
    axes[2].set_xlabel('Final Std Dev')
    axes[2].set_ylabel('Count')
    axes[2].set_title('Distribution of Final Std')

    plt.tight_layout()
    # Use output_dir if available, otherwise current dir
    # But this function doesn't take output_dir. 
    # Let's just save to current dir as before, or update signature.
    # For now keep as is to avoid breaking changes.
    plt.savefig('resting_state_analysis.png', dpi=150)
    print(f"Saved: resting_state_analysis.png")
    plt.close()





def get_currents_cache_filename(params):
    """Generate a unique cache filename for parameters including currents."""
    cache_dir = 'currents_cache'
    os.makedirs(cache_dir, exist_ok=True)

    # Use format strings to ensure consistent precision
    kb = params['K_bath']
    zt = params['Z_th']
    zs = params['Z_s']
    gk = params['g_K']
    tf = params['t_final']  # Include t_final in cache naming

    filename = os.path.join(cache_dir, f"currents_K{kb:.4f}_Zt{zt:.2f}_Zs{zs:.6f}_g{gk:.2f}_t{tf:.0f}.npz")
    return filename


def run_model_with_currents(K_bath, Z_th, Z_s, g_K, use_cache=True, t_final=150000):
    """
    Run the model and return both voltage and ionic currents.
    Uses caching to avoid re-computing.
    
    Returns:
        tuple: (voltage, I_Na, I_K, I_Cl, I_pump) time series
    """
    params = {'K_bath': K_bath, 'Z_th': Z_th, 'Z_s': Z_s, 'g_K': g_K, 't_final': t_final}
    
    # Calculate expected array length for validation
    dt = 0.01
    expected_length = int(t_final / dt) + 1
    
    if use_cache:
        cache_file = get_currents_cache_filename(params)
        if os.path.exists(cache_file):
            try:
                data = np.load(cache_file)
                # Validate that cached data matches expected simulation length
                if len(data['v']) == expected_length:
                    return data['v'], data['I_Na'], data['I_K'], data['I_Cl'], data['I_pump']
                else:
                    print(f"Warning: Cached data length mismatch for {cache_file}. Expected {expected_length}, got {len(data['v'])}. Recomputing...")
            except Exception as e:
                print(f"Warning: Failed to load cache {cache_file}: {e}")
        else:
            # Fallback: Check for old-style cache file (without t_final suffix)
            # This allows reusing existing cache files from before the fix
            params_old = {'K_bath': K_bath, 'Z_th': Z_th, 'Z_s': Z_s, 'g_K': g_K}
            cache_dir = 'currents_cache'
            kb = K_bath
            zt = Z_th
            zs = Z_s
            gk = g_K
            old_cache_file = os.path.join(cache_dir, f"currents_K{kb:.4f}_Zt{zt:.2f}_Zs{zs:.6f}_g{gk:.2f}.npz")
            
            if os.path.exists(old_cache_file):
                try:
                    data = np.load(old_cache_file)
                    # Validate that old cached data matches expected simulation length
                    if len(data['v']) == expected_length:
                        print(f"Migrating old cache: {os.path.basename(old_cache_file)} -> {os.path.basename(cache_file)}")
                        # Save to new cache file format
                        np.savez_compressed(cache_file, v=data['v'], I_Na=data['I_Na'], 
                                          I_K=data['I_K'], I_Cl=data['I_Cl'], I_pump=data['I_pump'])
                        return data['v'], data['I_Na'], data['I_K'], data['I_Cl'], data['I_pump']
                    # If length doesn't match, fall through to recompute
                except Exception as e:
                    print(f"Warning: Failed to load old cache {old_cache_file}: {e}")

    # Model parameters (from features_and_running.py)
    Cm = 40.
    tau_n = 10.
    g_Cl = 7.5
    g_Na = 40.0
    g_Nal = 0.02
    g_Kl = 0.12
    w_i = 2160.0
    gamma = 0.01
    rho = 250.0
    Na_i0 = 16.0
    K_i0 = 140.0
    Cl_i0 = 5.0
    Cm_a = 10.0
    g_kir = 5.0
    A = 1.0
    g_k_a = 0.1
    gl_a = 0.1
    w_a = 2000.0
    K_a0 = 135.0
    Sig_a = 1600.0
    gama_t = 5.0
    gama_s = 6.0
    Va_0 = -89.0
    Va_s = -90.0
    Va_l = -70.0
    P_k = 6e-5
    d_gap = 1.0
    F = 96485.0
    R = 8.314
    T = 298.0
    Na_o0 = 138.0
    Cl_o0 = 112.0
    K_o0 = 4.8
    w_o = 720.0
    epsilon = 1e-3
    
    # t_final is passed as argument
    dt = 0.01
    
    def n_inf(v):
        return 1.0 / (1.0 + np.exp((-19.0 - v) / 18.0))
    
    z0 = np.array([-80.0, n_inf(-80.0), 0., 0., -89., 0., 0.], dtype=np.float64)
    
    param_vector = np.array([
        Cm, tau_n, g_Cl, g_Na, g_K, g_Nal, g_Kl, w_i, gamma, rho,
        Na_i0, K_i0, Cl_i0,
        Cm_a, g_kir, A, g_k_a, gl_a, w_a, K_a0, Sig_a, gama_t, gama_s,
        Va_0, Va_s, Va_l, P_k, d_gap, F, R, T, Z_th, Z_s,
        Na_o0, Cl_o0, K_o0, w_o, epsilon, K_bath
    ], dtype=np.float64)
    
    # Run simulation and compute currents
    t = np.arange(0, t_final + dt, dt)
    n_steps = len(t)
    
    states = np.zeros((n_steps, 7))
    I_Na_arr = np.zeros(n_steps)
    I_K_arr = np.zeros(n_steps)
    I_Cl_arr = np.zeros(n_steps)
    I_pump_arr = np.zeros(n_steps)
    
    states[0, :] = z0
    
    # RK4 integration
    for i in range(1, n_steps):
        z = states[i - 1, :]
        k1 = compute_currents_and_derivatives(z, param_vector)
        k2 = compute_currents_and_derivatives(z + dt / 2 * k1, param_vector)
        k3 = compute_currents_and_derivatives(z + dt / 2 * k2, param_vector)
        k4 = compute_currents_and_derivatives(z + dt * k3, param_vector)
        
        states[i, :] = states[i - 1, :] + (dt / 6.0) * (k1 + 2 * k2 + 2 * k3 + k4)
        
        # Compute currents at this time step
        v, n, DK_i, Kg, Va, K_a_t, K_a_s = states[i, :]
        
        # Reconstruct concentrations
        DNa_i = -DK_i
        DNa_o = -(w_i / w_o) * DNa_i
        Na_i = Na_i0 + DNa_i
        Na_o = Na_o0 + DNa_o
        DK_o_n = -(w_i / w_o) * DK_i
        K_i = K_i0 + DK_i
        DK_a = K_a_t + K_a_s
        K_a = K_a0 + DK_a
        DK_o_a = -(w_a / w_o) * K_a_t
        DK_o = DK_o_n + DK_o_a
        K_o = K_o0 + DK_o + Kg
        
        # Activation variables
        m_inf = 1.0 / (1.0 + np.exp((-24.0 - v) / 12.0))
        n_inf_val = 1.0 / (1.0 + np.exp((-19.0 - v) / 18.0))
        h_n = 1.1 - 1.0 / (1.0 + np.exp(-8.0 * (n - 0.4)))
        
        # Currents
        I_Na_arr[i] = (g_Nal + g_Na * m_inf * h_n) * (v - 26.64 * np.log(Na_o / Na_i))
        I_K_arr[i] = (g_Kl + g_K * n) * (v - 26.64 * np.log(K_o / K_i))
        I_Cl_arr[i] = g_Cl * (v + 26.64 * np.log(Cl_o0 / Cl_i0))
        I_pump_arr[i] = rho * (1.0 / (1.0 + np.exp((21.0 - Na_i) / 2.0))) * (1.0 / (1.0 + np.exp((5.5 - K_o))))
    
    v_trace = states[:, 0]
    
    if use_cache:
        try:
            cache_file = get_currents_cache_filename(params)
            np.savez_compressed(cache_file, v=v_trace, I_Na=I_Na_arr, I_K=I_K_arr, I_Cl=I_Cl_arr, I_pump=I_pump_arr)
        except Exception as e:
            print(f"Warning: Failed to save cache {cache_file}: {e}")

    return v_trace, I_Na_arr, I_K_arr, I_Cl_arr, I_pump_arr


def plot_combined_degeneracy(results_by_kbath, output_dir, downsample=100):
    """
    Plot combined degeneracy analysis: side-by-side plots for each K_bath.
    """
    kbath_values = sorted(results_by_kbath.keys())
    n_plots = len(kbath_values)
    
    if n_plots == 0:
        return

    # Create figure: A4 landscape-ish (approx 16x8 inches)
    # Adjust width based on number of plots
    fig_width = max(16, 4 * n_plots)
    fig, axes = plt.subplots(4, n_plots, figsize=(fig_width, 12), sharex=True, sharey='row')
    
    if n_plots == 1:
        axes = axes[:, np.newaxis] # Make it 2D array [row, col]

    for col, k_bath in enumerate(kbath_values):
        sim_results = results_by_kbath[k_bath]
        
        # Row 0: I_Na
        ax = axes[0, col]
        for (sim, (v, I_Na, I_K, I_Cl, I_pump)) in sim_results:
            time_ds = np.arange(len(v))[::downsample]
            label = f"Z_th={sim['Z_th']:.1f}, Z_s={sim['Z_s']:.4f}"
            ax.plot(time_ds, I_Na[::downsample], alpha=0.7, linewidth=1, label=label)
        
        ax.set_title(f'K_bath = {k_bath:.2f}')
        if col == 0:
            ax.set_ylabel('I_Na (μA/cm²)')
        ax.grid(True, alpha=0.3)
        if col == 0: # Only legend on first column to save space
            ax.legend(fontsize=6, loc='best')

        # Row 1: I_K
        ax = axes[1, col]
        for (sim, (v, I_Na, I_K, I_Cl, I_pump)) in sim_results:
            time_ds = np.arange(len(v))[::downsample]
            ax.plot(time_ds, I_K[::downsample], alpha=0.7, linewidth=1)
        if col == 0:
            ax.set_ylabel('I_K (μA/cm²)')
        ax.grid(True, alpha=0.3)

        # Row 2: I_Cl
        ax = axes[2, col]
        for (sim, (v, I_Na, I_K, I_Cl, I_pump)) in sim_results:
            time_ds = np.arange(len(v))[::downsample]
            ax.plot(time_ds, I_Cl[::downsample], alpha=0.7, linewidth=1)
        if col == 0:
            ax.set_ylabel('I_Cl (μA/cm²)')
        ax.grid(True, alpha=0.3)

        # Row 3: I_pump
        ax = axes[3, col]
        for (sim, (v, I_Na, I_K, I_Cl, I_pump)) in sim_results:
            time_ds = np.arange(len(v))[::downsample]
            ax.plot(time_ds, I_pump[::downsample], alpha=0.7, linewidth=1)
        if col == 0:
            ax.set_ylabel('I_pump (μA/cm²)')
        ax.set_xlabel('Time (arbitrary units)')
        ax.grid(True, alpha=0.3)

    plt.tight_layout()
    
    filename = os.path.join(output_dir, 'degeneracy_currents_combined.png')
    plt.savefig(filename, dpi=150, bbox_inches='tight')
    print(f"Saved combined degeneracy plot: {filename}")
    plt.close()


def smooth_changes_degeneracy_per_kbath(resting_sims, output_dir, max_points_per_kbath=5, downsample=100):
    """
    Visualize smooth changes and degeneracy in ionic currents for resting state simulations.
    Uses parallel processing for speed.
    """
    print("\n" + "=" * 60)
    print("DEGENERACY ANALYSIS: IONIC CURRENTS PER K_BATH")
    print("=" * 60)
    
    # Group by K_bath
    kbath_groups = defaultdict(list)
    for sim in resting_sims:
        kbath_groups[sim['K_bath']].append(sim)
    
    print(f"Found {len(kbath_groups)} K_bath values")
    
    # Prepare tasks for parallel execution
    tasks = []
    
    for k_bath_val in sorted(kbath_groups.keys()):
        sims = kbath_groups[k_bath_val]
        
        # Use smart selector to find traces with same V_rest but different parameters
        # This demonstrates degeneracy: different structures -> same function
        selected_sims = select_degenerate_representatives(
            sims, 
            n=max_points_per_kbath, 
            v_tol=1.5
        )
        
        # Add to tasks (sim, t_final)
        # Assuming t_final is constant 150000 as per original code
        for sim in selected_sims:
            tasks.append((sim, 150000))
            
    print(f"Running {len(tasks)} simulations in parallel...")
    
    # Run in parallel
    results_by_kbath = defaultdict(list)
    
    # Use number of CPUs available
    n_workers = max(1, multiprocessing.cpu_count() - 1)
    
    with multiprocessing.Pool(processes=n_workers) as pool:
        # Use tqdm to show progress
        # Workers now return (K_bath, Z_th, Z_s, g_K, filepath, t_final) - only primitives
        worker_results = list(tqdm(pool.imap(worker_simulation, tasks), total=len(tasks), desc="Simulating", ncols=80))
    
    # Now reload results from cache (workers ensured cache exists)
    print("Loading cached results...")
    for k_bath, z_th, z_s, g_k, filepath, t_final in tqdm(worker_results, desc="Loading from cache", ncols=80):
        # Reconstruct sim dict from primitives
        sim = {
            'K_bath': k_bath,
            'Z_th': z_th,
            'Z_s': z_s,
            'g_K': g_k,
            'filepath': filepath,
            'timeseries': None,
            'features': None
        }
        # Load from cache
        results_tuple = run_model_with_currents(
            K_bath=sim['K_bath'],
            Z_th=sim['Z_th'],
            Z_s=sim['Z_s'],
            g_K=sim['g_K'],
            use_cache=True,
            t_final=t_final
        )
        results_by_kbath[sim['K_bath']].append((sim, results_tuple))
        
    # Plotting (sequential, fast enough)
    print("\nGenerating plots...")
    
    for k_bath_val in sorted(results_by_kbath.keys()):
        sim_results = results_by_kbath[k_bath_val]
        
        # Create figure with 4 subplots for each current type
        fig, axes = plt.subplots(4, 1, figsize=(12, 12), sharex=True)
        
        for (sim, (v, I_Na, I_K, I_Cl, I_pump)) in sim_results:
            # Downsample for plotting
            time_ds = np.arange(len(v))[::downsample]
            
            # Plot each current type
            label = f"Z_th={sim['Z_th']:.1f}, Z_s={sim['Z_s']:.4f}"
            
            axes[0].plot(time_ds, I_Na[::downsample], alpha=0.7, linewidth=1, label=label)
            axes[1].plot(time_ds, I_K[::downsample], alpha=0.7, linewidth=1)
            axes[2].plot(time_ds, I_Cl[::downsample], alpha=0.7, linewidth=1)
            axes[3].plot(time_ds, I_pump[::downsample], alpha=0.7, linewidth=1)
        
        # Format plots
        axes[0].set_ylabel('I_Na (μA/cm²)')
        axes[0].set_title(f'Ionic Currents - K_bath = {k_bath_val:.2f}')
        axes[0].legend(fontsize=8, loc='best')
        axes[0].grid(True, alpha=0.3)
        
        axes[1].set_ylabel('I_K (μA/cm²)')
        axes[1].grid(True, alpha=0.3)
        
        axes[2].set_ylabel('I_Cl (μA/cm²)')
        axes[2].grid(True, alpha=0.3)
        
        axes[3].set_ylabel('I_pump (μA/cm²)')
        axes[3].set_xlabel('Time (arbitrary units)')
        axes[3].grid(True, alpha=0.3)
        
        plt.tight_layout()
        
        # Save figure to output_dir
        filename = os.path.join(output_dir, f'degeneracy_currents_Kbath_{k_bath_val:.2f}.png')
        plt.savefig(filename, dpi=150, bbox_inches='tight')
        print(f"Saved: {filename}")
        plt.close()
        
    # Generate combined plot
    plot_combined_degeneracy(results_by_kbath, output_dir, downsample)
    
    print("\n" + "=" * 60)
    print("DEGENERACY ANALYSIS COMPLETE")
    print("=" * 60)


def main():
    print("=" * 60)
    print("RESTING STATE FILTER VISUALIZATION")
    print("=" * 60)
    print(f"Sample rate: {SAMPLE_RATE*100:.0f}%")
    print("=" * 60)
    print("=" * 60)

    # Setup output directory
    output_dir = setup_output_directory()

    # Load simulations
    simulations = load_all_simulations(DATA_FOLDER, sample_rate=SAMPLE_RATE)
    print(f"\nLoaded {len(simulations)} simulations\n")

    # Analyze resting state criteria
    analyze_resting_criteria(simulations)

    # Filter for resting state
    resting_sims, non_resting_sims = filter_resting_state(simulations)

    if len(resting_sims) == 0:
        print("\n⚠️  No simulations end in resting state!")
        print("You may need to adjust the criteria or run longer simulations.")
        return

    # Visualize only resting state simulations
    print("\n" + "=" * 60)
    print("VISUALIZING RESTING STATE TIME SERIES")
    print("=" * 60)

    plot_overlay_by_parameter(resting_sims, 'K_bath',
                             max_per_group=MAX_TRACES_PER_GROUP,
                             downsample=DOWNSAMPLE_FACTOR)

    # Restore "similar" plots (filtered by resting state)
    print("\n" + "=" * 60)
    print("FINDING SIMILAR RESTING SIMULATIONS")
    print("=" * 60)
    
    # 1. Similar by all features
    similar_groups = find_similar_simulations(resting_sims,
                                              n_groups=N_SIMILAR_GROUPS_ALL,
                                              similarity_threshold=SIMILARITY_THRESHOLD)
    if similar_groups:
        plot_similar_groups(similar_groups, downsample=DOWNSAMPLE_FACTOR)

    # 2. Similar by single feature
    feature_names = ['mean', 'std', 'min', 'max', 'final_value', 'mean_gradient']
    for feat_name in feature_names:
        # Check if integer-like
        sample_values = [resting_sims[i]['features'][feat_name] 
                        for i in range(min(10, len(resting_sims)))]
        is_integer = all(abs(v - round(v)) < 1e-6 for v in sample_values)
        
        groups = find_similar_by_single_feature(resting_sims, feat_name,
                                               n_groups=N_SIMILAR_GROUPS_PAIRS,
                                               use_exact=is_integer)
        if groups:
            plot_similar_by_single_feature(groups, feat_name,
                                          use_exact=is_integer,
                                          downsample=DOWNSAMPLE_FACTOR)

    # Add degeneracy analysis
    smooth_changes_degeneracy_per_kbath(resting_sims, 
                                       output_dir=output_dir,
                                       max_points_per_kbath=5,
                                       downsample=DOWNSAMPLE_FACTOR)

    print("\n" + "=" * 60)
    print("DONE!")
    print("=" * 60)


if __name__ == '__main__':
    main()
