# AstroSim Visualization Tools

Comprehensive visualization and analysis tools for neuron-astrocyte simulation data. This toolkit provides automated time series analysis, degeneracy visualization, ionic current analysis, and interactive exploration capabilities.

<p align="center">
  <a href="illustration.png">
    <img src="illustration.png" alt="Degeneracy visualization across K_bath values" width="600">
  </a>
  <br>
  <em>Degeneracy visualization: different parameters produce similar resting states across K_bath values</em>
</p>

## Quick Start

### Primary Visualization Scripts

#### 1. Resting State Degeneracy Analysis (Recommended)

```bash
python visualize_resting_only.py
```

**What it does:**
- Filters simulations to resting state only
- Analyzes degeneracy: different parameters → same resting potential
- Computes and visualizes ionic currents (I_Na, I_K, I_Cl, I_pump)
- Parallel processing for fast execution
- Comprehensive cache system

**Output:**
- Degeneracy plots per K_bath value
- Combined ionic currents visualization
- Resting state statistics and analysis

**Filtering:** See [Section 3: Advanced Filtering](#3-advanced-filtering--selection-strategies) for custom filtering options.

**Configuration:** Edit `visualize_config.py`
```python
SAMPLE_RATE = 0.02        # 2% sampling (adjust for speed vs coverage)
DOWNSAMPLE_FACTOR = 500   # Plot resolution (higher = faster)
MAX_TRACES_PER_GROUP = 3  # Traces per degeneracy group
```

#### 2. General Time Series Visualization

```bash
python visualize_timeseries.py
```

**What it does:**
- Overlay time series grouped by parameters (K_bath, Z_th, Z_s)
- Find and plot similar simulations by features
- Automated feature extraction and comparison
- Filters to resting state by default

**Output:**
- Parameter-grouped overlays
- Similarity analysis plots
- Feature comparison visualizations

**Filtering:** See [Section 3: Advanced Filtering](#3-advanced-filtering--selection-strategies) for similarity-based and custom filtering.

**Customization:** Same `visualize_config.py` as above

#### 3. Advanced Filtering & Selection Strategies

Both visualization scripts support multiple filtering and selection methods to refine your analysis:

##### Resting State Filtering

**Automatic resting state detection** using multi-criteria approach:

```python
# In compute_simple_features()
is_resting = (final_gradient < 0.01) and \
             (-75 < final_value < -65) and \
             (final_std < 0.7)
```

**Criteria:**
- `final_gradient < 0.01` - Low rate of change (stable)
- `-75 < final_value < -65` - Physiologically realistic resting potential (mV)
- `final_std < 0.7` - Low variance (filters out bursting/oscillating traces)

**Usage:**
- `visualize_resting_only.py` - Automatically filters to resting state only
- `visualize_timeseries.py` - Uses `filter_resting_state_simulations()` by default

##### Similarity-Based Filtering

**Find simulations with similar dynamics** across all features:

```python
# Uses normalized Euclidean distance across all features
find_similar_simulations(
    simulations, 
    n_groups=5,              # Number of similarity groups to find
    similarity_threshold=0.2  # Max distance (lower = stricter)
)
```

**Single feature similarity:**
```python
# Find traces similar in one specific feature
find_similar_by_single_feature(
    simulations,
    feature_name='final_value',  # or 'mean', 'std', 'max', etc.
    n_groups=3,
    use_exact=False  # True for exact value matching
)
```

**Two-feature similarity:**
```python
# Find traces similar in two features simultaneously
find_similar_by_two_features(
    simulations,
    feature1='mean',
    feature2='std',
    n_groups=3
)
```

**Available features for filtering:**
- `mean` - Average voltage
- `std` - Standard deviation
- `min` / `max` - Voltage extrema
- `final_value` - Resting potential
- `mean_gradient` - Average rate of change
- `final_gradient` - Late-stage dynamics
- `final_std` - Oscillation amplitude
- `is_resting` - Binary resting state flag

##### Degeneracy Selection

**Select representative traces demonstrating degeneracy** (same function, different structure):

```python
# In visualize_resting_only.py
select_degenerate_representatives(
    sims,
    n=4,        # Number of representatives
    v_tol=1.0   # Voltage tolerance (mV) for "same" resting potential
)
```

**Algorithm:**
1. **Iso-potential grouping** - Find voltage with most solutions (robust manifold)
2. **Filter candidates** - Keep only traces within `v_tol` of this voltage
3. **Maximize diversity** - Greedily select traces with maximum parameter distance
   - Normalizes Z_th and Z_s to [0,1] for fair comparison
   - Picks furthest point from existing set at each step

**Result:** Demonstrates that vastly different parameters (Z_th, Z_s) can produce identical resting potentials.

##### Parameter-Based Filtering

**Group and filter by parameter ranges:**

```python
# In visualize_config.py or custom script
# Filter by K_bath range
filtered = [s for s in simulations if 12.5 <= s['K_bath'] <= 15.0]

# Filter by multiple parameters
filtered = [
    s for s in simulations 
    if s['K_bath'] > 13.0 and s['Z_th'] < 200.0 and s['Z_s'] > 0.02
]
```

##### Custom Filtering

**Add your own filtering function:**

```python
# Example: Filter for high-variance bursting behavior
def filter_bursting(simulations, variance_threshold=5.0):
    bursting = []
    for sim in simulations:
        if sim['timeseries'] is None:
            sim['timeseries'] = run_simulation(sim)
        features = compute_simple_features(sim['timeseries'])
        
        # High variance + NOT resting = bursting
        if features['std'] > variance_threshold and features['is_resting'] == 0:
            bursting.append(sim)
    
    return bursting

# Use in your script
simulations = load_all_simulations(DATA_FOLDER, sample_rate=0.1)
bursting_sims = filter_bursting(simulations)
plot_overlay_by_parameter(bursting_sims, 'K_bath')
```

**Integration points:**
- Modify `filter_resting_state_simulations()` in `visualize_timeseries.py`
- Add custom filters before calling `plot_overlay_by_parameter()`
- Combine multiple filters with logical operators

##### Configuration

Adjust filtering behavior in `visualize_config.py`:

```python
# Similarity filtering
SIMILARITY_THRESHOLD = 0.2      # Lower = stricter similarity
N_SIMILAR_GROUPS_ALL = 3        # Groups for all-feature similarity
N_SIMILAR_GROUPS_PAIRS = 2      # Groups for feature-pair similarity

# Sampling (implicit filtering)
SAMPLE_RATE = 0.02              # Only analyze 2% of data
MAX_TRACES_PER_GROUP = 3        # Limit traces per visualization
```

---

### Interactive Notebooks

For exploratory analysis and interactive visualization:

#### 1. Degeneracy Analysis Notebook

- **Notebook:** `Neuroglia_degeneracy_Zadaptation.ipynb`
- **Python script:** `neuroglia_degeneracy_zadaptation.py`

Interactive exploration of degeneracy in neuron-astrocyte models with Z adaptation.

#### 2. Features and Model Running

- **Notebook:** `features_and_running.ipynb`  
- **Python script:** `features_and_running.py`

Core simulation engine and feature extraction. Contains the numerical model implementation.

**Note:** Python versions can be run as standalone scripts for batch processing.

---

## Configuration Guide

All visualization scripts use `visualize_config.py` for consistent configuration.

### Key Parameters

```python
# Data sampling
SAMPLE_RATE = 0.02              # Fraction of data to analyze (0.02 = 2%)
DATA_FOLDER = 'data'            # Location of simulation parameter files

# Visualization
MAX_TRACES_PER_GROUP = 3        # Max traces per plot group
DOWNSAMPLE_FACTOR = 500         # Plot every Nth point
FIGURE_DPI = 150                # Image quality
SHOW_PLOTS = False              # Display plots interactively

# Similarity analysis
N_SIMILAR_GROUPS_ALL = 3        # Groups to find (all features)
N_SIMILAR_GROUPS_PAIRS = 2      # Groups to find (feature pairs)
SIMILARITY_THRESHOLD = 0.2      # Distance threshold (lower = stricter)
```

### Performance Tuning

**Fast testing:**
```python
SAMPLE_RATE = 0.01
DOWNSAMPLE_FACTOR = 1000
MAX_TRACES_PER_GROUP = 2
```

**Publication quality:**
```python
SAMPLE_RATE = 1.0
DOWNSAMPLE_FACTOR = 100
MAX_TRACES_PER_GROUP = None  # Show all
FIGURE_DPI = 300
```

---

## Features

### Computed Features

All scripts automatically extract these features from time series:

- `mean` - Average voltage
- `std` - Standard deviation  
- `min` / `max` - Voltage range
- `final_value` - Resting potential
- `mean_gradient` - Average rate of change
- `final_gradient` - Late-stage dynamics
- `final_std` - Oscillation detection
- `is_resting` - Binary resting state flag

### Resting State Detection

Improved detection using three criteria:
```python
is_resting = (final_gradient < 0.01) and \
             (-75 < final_value < -65) and \
             (final_std < 0.5)  # Filters bursting traces
```

### Caching System

**Time series cache:** `timeseries_cache/`
- Stores simulation results for fast re-loading
- Filename format: `K{k_bath}_Zt{z_th}_Zs{z_s}_g{g_k}.npy`

**Ionic currents cache:** `currents_cache/`  
- Stores voltage + 4 ionic currents
- Filename format: `currents_K{k_bath}_Zt{z_th}_Zs{z_s}_g{g_k}_t{t_final}.npz`
- Includes automatic migration from old cache format

---

## Advanced Usage

### Degeneracy Analysis

The `select_degenerate_representatives()` function uses an iso-potential strategy:
1. Find voltage range with most solutions (robust manifold)
2. Select traces with identical resting potential
3. Maximize parameter diversity (Z_th, Z_s)

This demonstrates biological degeneracy: different structures → same function.

### Parallel Processing

`visualize_resting_only.py` uses multiprocessing for ionic current calculations:
- Workers run simulations and ensure cache exists
- Main process loads results from cache (avoids BrokenPipeError)
- Typical speedup: 12 hours → 1 minute with cache

### Output Organization

All plots saved to timestamped directories:
```
plots/
└── 20251127_1423/          # Timestamp
    ├── overlay_K_bath_*.png
    ├── degeneracy_currents_*.png
    └── overlay_similar_*.png
```

---

## Troubleshooting

### Script is slow
- Decrease `SAMPLE_RATE` (try 0.01)
- Increase `DOWNSAMPLE_FACTOR` (try 1000)
- Check cache directories exist and are writable

### Out of memory
- Reduce `SAMPLE_RATE`
- Lower `MAX_TRACES_PER_GROUP`
- Process one parameter group at a time

### No similar groups found
- Increase `SIMILARITY_THRESHOLD` (try 0.3-0.5)
- Check that simulations have variety

### Cache issues
- Clear cache: `rm -rf timeseries_cache/ currents_cache/`
- Old caches auto-migrate to new format with `t_final`

---

## Running Tests

The project includes comprehensive tests in the `tests/` directory. All tests can be run using pytest:

```bash
# Run all tests
pytest tests/

# Run specific test file
pytest tests/test_cache_fix.py

# Run with verbose output
pytest tests/ -v

# Run and show print statements
pytest tests/ -s
```

### Test Files

**Cache & Performance Tests:**
- `test_cache_fix.py` - Validates cache filename includes `t_final` parameter and length validation works correctly
- `test_fallback.py` - Verifies old cache files (without `t_final`) are automatically migrated to new format
- `test_parallel_fix.py` - Tests multiprocessing doesn't crash with BrokenPipeError when processing large arrays

**Feature & Detection Tests:**
- `test_resting_detection.py` - Confirms improved resting state detection correctly filters bursting traces using `final_std < 0.5` threshold
- `test_degeneracy_visualization.py` - Complex test suite for degeneracy analysis including iso-potential strategy and parameter diversity

**Integration Tests:**
- `test_quick_run.py` - Quick smoke test running 5 simulations through the full pipeline (fast sanity check)
- `test_visualize.py` - Tests file parsing, data loading, and configuration (no heavy computation)

### Test Requirements

Tests require the same dependencies as the main scripts:
- `pytest` - Test runner
- `numpy`, `matplotlib`, `scipy`, `numba` - Core dependencies
- Access to `data/` folder with simulation parameter files

Run `pip install pytest` if not already installed.

---

## Requirements

- Python 3.7+
- `numpy` - Numerical computing
- `matplotlib` - Plotting
- `scipy` - Scientific computing
- `numba` - JIT compilation for speed
- `tqdm` - Progress bars

Install: `pip install numpy matplotlib scipy numba tqdm`

---

## Notes

- Simulation parameter files are `.txt` files in `data/` folder
- Each simulation takes ~1-2 seconds with Numba JIT compilation  
- First run is slower due to JIT compilation
- All plots auto-saved; set `SHOW_PLOTS = True` for interactive display
- Cache directories created automatically on first run

---

## Example Visualizations

<p align="center">
  <a href="resting_state_analysis.png">
    <img src="resting_state_analysis.png" alt="Resting state analysis" width="700">
  </a>
  <br>
  <em>Resting state detection criteria: final gradient, final voltage, and final std distributions</em>
</p>

<p align="center">
  <a href="resting_state_distributions.png">
    <img src="resting_state_distributions.png" alt="Resting state distributions" width="700">
  </a>
  <br>
  <em>Statistical distributions of resting vs non-resting states across parameter space</em>
</p>

<p align="center">
  <a href="illustration2.png">
    <img src="illustration2.png" alt="Additional visualization example" width="700">
  </a>
  <br>
  <em>Parameter space exploration and time series overlay visualization</em>
</p>
