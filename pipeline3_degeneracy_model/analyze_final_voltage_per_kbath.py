# -*- coding: utf-8 -*-
"""
Analyze final neuron membrane potential (last_value) per K_bath.

This script:
- Reads all feature files in data/*.txt (or a custom folder)
- Uses the existing parsing + resting-state logic from filter_resting_state.py
- Collects the final membrane potential ("last_value") for every trace
- Groups results by K_bath
- Separately analyzes:
    * all traces
    * only traces that end in resting state
- Reports whether multiple distinct resting potentials exist for the same K_bath

Usage (from repo root):
    python analyze_final_voltage_per_kbath.py --data-folder data --v-tol 1.0

If your feature files are in "Test" (as in features_and_running.py), use:
    python analyze_final_voltage_per_kbath.py --data-folder Test
"""

import os
import glob
import argparse
from collections import defaultdict

import numpy as np
import pandas as pd

# Reuse existing parsing + resting-state criteria
from filter_resting_state import parse_feature_file, is_resting_state


def collect_records(data_folder: str):
    """
    Parse all feature files and collect basic information per simulation.

    Returns
    -------
    records : list of dict
        Each dict has keys:
        - filepath
        - K_bath, Z_th, Z_s, g_K
        - last_value
        - last_peak_relative_pos
        - is_resting (bool)
    """
    pattern = os.path.join(data_folder, "*.txt")
    txt_files = sorted(glob.glob(pattern))

    if not txt_files:
        print(f"No .txt feature files found in '{data_folder}'.")
        return []

    print(f"Found {len(txt_files)} feature files in '{data_folder}'.")

    records = []

    for fp in txt_files:
        data = parse_feature_file(fp)

        # Require K_bath and last_value to be present
        if "K_bath" not in data or "last_value" not in data:
            print(f"  ⚠️  Skipping {os.path.basename(fp)} (missing K_bath or last_value)")
            continue

        try:
            k_bath = float(data["K_bath"])
        except Exception:
            print(f"  ⚠️  Could not parse K_bath in {os.path.basename(fp)}: {data['K_bath']}")
            continue

        try:
            last_value = float(data["last_value"])
        except Exception:
            print(f"  ⚠️  Could not parse last_value in {os.path.basename(fp)}: {data['last_value']}")
            continue

        rec = {
            "filepath": fp,
            "K_bath": k_bath,
            "Z_th": float(data.get("Z_th", np.nan)) if data.get("Z_th") is not None else np.nan,
            "Z_s": float(data.get("Z_s", np.nan)) if data.get("Z_s") is not None else np.nan,
            "g_K": float(data.get("g_K", np.nan)) if data.get("g_K") is not None else np.nan,
            "last_value": last_value,
            "last_peak_relative_pos": float(data.get("last_peak_relative_pos", np.nan))
            if data.get("last_peak_relative_pos") is not None
            else np.nan,
        }

        # Resting-state classification based on existing criteria
        rec["is_resting"] = bool(is_resting_state(data))

        records.append(rec)

    print(f"Collected {len(records)} valid simulations.")
    return records


def group_by_kbath(records, resting_only=False):
    """
    Group records by K_bath.

    Parameters
    ----------
    records : list of dict
    resting_only : bool
        If True, only include simulations with is_resting == True.

    Returns
    -------
    groups : dict[float, list[dict]]
    """
    groups = defaultdict(list)
    for rec in records:
        if resting_only and not rec.get("is_resting", False):
            continue
        groups[rec["K_bath"]].append(rec)
    return groups


def summarize_groups(groups, v_tol=1.0):
    """
    Compute summary statistics per K_bath.

    Parameters
    ----------
    groups : dict[float, list[dict]]
    v_tol : float
        Voltage tolerance (mV) for treating resting potentials as "the same".

    Returns
    -------
    summary_rows : list of dict
    multi_resting : list of (K_bath, unique_V_list)
        K_bath values that have >1 distinct resting potential,
        along with the list of distinct resting potentials.
    """
    summary_rows = []
    multi_resting = []

    for kbath in sorted(groups.keys()):
        recs = groups[kbath]
        last_vals = np.array([r["last_value"] for r in recs], dtype=float)

        n = len(last_vals)
        v_mean = float(np.mean(last_vals))
        v_std = float(np.std(last_vals))
        v_min = float(np.min(last_vals))
        v_max = float(np.max(last_vals))

        # Cluster potentials into "unique" values using v_tol:
        # sort values and start a new cluster whenever we jump by > v_tol.
        sorted_vals = np.sort(last_vals)
        unique_vals = []

        for v in sorted_vals:
            if not unique_vals:
                unique_vals.append(float(v))
            else:
                if abs(v - unique_vals[-1]) > v_tol:
                    unique_vals.append(float(v))

        n_unique = len(unique_vals)
        has_multiple = n_unique > 1

        if has_multiple:
            multi_resting.append((kbath, unique_vals))

        summary_rows.append(
            {
                "K_bath": kbath,
                "n_traces": n,
                "v_mean": v_mean,
                "v_std": v_std,
                "v_min": v_min,
                "v_max": v_max,
                "n_unique_V": n_unique,
                "has_multiple_V": has_multiple,
            }
        )

    return summary_rows, multi_resting


def print_summary(title, summary_rows, multi_resting):
    print("\n" + "=" * 60)
    print(title)
    print("=" * 60)

    if not summary_rows:
        print("No data.")
        return

    for row in summary_rows:
        kb = row["K_bath"]
        print(
            f"K_bath = {kb:5.2f}  |  "
            f"n_traces = {row['n_traces']:4d}  |  "
            f"V_final mean = {row['v_mean']:7.2f} mV  "
            f"(min {row['v_min']:7.2f}, max {row['v_max']:7.2f})  |  "
            f"n_unique_V = {row['n_unique_V']:2d}"
        )

    if multi_resting:
        print("\nK_bath values with MULTIPLE distinct final V:")
        for kbath, unique_vals in multi_resting:
            vals_str = ", ".join(f"{v:.2f}" for v in unique_vals)
            print(f"  K_bath = {kbath:.2f}: V_rest ≈ [{vals_str}] mV")
    else:
        print("\nNo K_bath value has more than one distinct final V (at this tolerance).")


def save_tables(all_records, all_summary, resting_summary, out_prefix="final_voltage_per_kbath"):
    """
    Save detailed and summary results to CSV files.
    """
    df_all = pd.DataFrame(all_records)
    df_all.to_csv(f"{out_prefix}_all_traces.csv", index=False)

    df_all_summary = pd.DataFrame(all_summary)
    df_all_summary.to_csv(f"{out_prefix}_summary_all.csv", index=False)

    df_resting_summary = pd.DataFrame(resting_summary)
    df_resting_summary.to_csv(f"{out_prefix}_summary_resting.csv", index=False)

    print("\nSaved CSV files:")
    print(f"  - {out_prefix}_all_traces.csv")
    print(f"  - {out_prefix}_summary_all.csv")
    print(f"  - {out_prefix}_summary_resting.csv")


def plot_resting_scatter(resting_records, out_png="final_voltage_vs_kbath_resting.png"):
    """
    Simple scatter plot of final resting V vs K_bath.
    """
    if not resting_records:
        print("\nNo resting records to plot.")
        return

    import matplotlib.pyplot as plt  # local import

    kbath_vals = [r["K_bath"] for r in resting_records]
    v_vals = [r["last_value"] for r in resting_records]

    plt.figure(figsize=(8, 5))
    plt.scatter(kbath_vals, v_vals, alpha=0.7, edgecolor="black")
    plt.xlabel("K_bath")
    plt.ylabel("Final membrane potential V (mV)")
    plt.title("Resting membrane potential vs K_bath")
    plt.grid(True, alpha=0.3)
    plt.tight_layout()
    plt.savefig(out_png, dpi=150, bbox_inches="tight")
    print(f"Saved scatter plot: {out_png}")
    plt.close()


def main():
    parser = argparse.ArgumentParser(
        description="Analyze final neuron membrane potential per K_bath using existing feature files."
    )
    parser.add_argument(
        "--data-folder",
        type=str,
        default="data",
        help="Folder containing feature .txt files (default: data)",
    )
    parser.add_argument(
        "--v-tol",
        type=float,
        default=1.0,
        help="Voltage tolerance (mV) for treating resting potentials as identical (default: 1.0 mV)",
    )
    parser.add_argument(
        "--no-plot",
        action="store_true",
        help="Disable generation of the scatter plot.",
    )

    args = parser.parse_args()

    print("=" * 60)
    print("FINAL VOLTAGE ANALYSIS PER K_bath")
    print("=" * 60)
    print(f"Data folder : {args.data_folder}")
    print(f"V tolerance : {args.v_tol:.2f} mV")
    print("=" * 60)

    records = collect_records(args.data_folder)
    if not records:
        return

    # Group all traces by K_bath (including non-resting)
    groups_all = group_by_kbath(records, resting_only=False)
    all_summary, _ = summarize_groups(groups_all, v_tol=args.v_tol)

    # Group only resting traces by K_bath
    groups_resting = group_by_kbath(records, resting_only=True)
    resting_summary, multi_resting = summarize_groups(groups_resting, v_tol=args.v_tol)

    # Print summaries
    print_summary("ALL TRACES (including non-resting)", all_summary, [])
    print_summary("RESTING TRACES ONLY", resting_summary, multi_resting)

    # Save CSV tables
    resting_records = [r for r in records if r.get("is_resting", False)]
    save_tables(records, all_summary, resting_summary)

    # Plot scatter for resting traces
    if not args.no_plot:
        plot_resting_scatter(resting_records)


if __name__ == "__main__":
    main()

