"""
Configuration file for time series visualization.

Modify these parameters to control the visualization behavior.
"""

# =============================================================================
# SAMPLING CONFIGURATION
# =============================================================================

# What fraction of simulations to load and plot?
# 0.1 = 10% (faster, good for testing)
# 1.0 = 100% (all data, slower but complete)
SAMPLE_RATE = 0.02  # 2% sampling for quicker visualization

# Maximum number of traces to show per group (when grouping by parameter)
# None = show all, or specify a number (e.g., 10, 20)
MAX_TRACES_PER_GROUP = 3  # Reduced for faster testing

# =============================================================================
# PLOTTING CONFIGURATION
# =============================================================================

# Downsample factor for plotting (plot every Nth point)
# Higher = faster rendering, lower resolution
# Lower = slower rendering, higher resolution
DOWNSAMPLE_FACTOR = 500

# Figure DPI (dots per inch) for saved images
# Higher = better quality, larger file size
FIGURE_DPI = 150

# =============================================================================
# SIMILARITY ANALYSIS CONFIGURATION
# =============================================================================

# Number of similar groups to find when comparing all features
N_SIMILAR_GROUPS_ALL = 3

# Number of similar groups when comparing by two features
N_SIMILAR_GROUPS_PAIRS = 2

# Similarity threshold (0 = identical, 1 = very different)
# Lower threshold = stricter similarity requirement
SIMILARITY_THRESHOLD = 0.2

# Number of feature pairs to analyze
# There are 15 possible pairs from 6 features
# Set to None to analyze all pairs, or a number (e.g., 3, 5)
MAX_FEATURE_PAIRS = 3

# =============================================================================
# DATA CONFIGURATION
# =============================================================================

# Path to data folder containing .txt files
DATA_FOLDER = 'data'

# Feature names available for comparison
AVAILABLE_FEATURES = ['mean', 'std', 'min', 'max', 'final_value', 'mean_gradient']

# =============================================================================
# OUTPUT CONFIGURATION
# =============================================================================

# Show plots interactively (True) or just save them (False)
SHOW_PLOTS = False  # Set to False to just save files without displaying

# Output filename prefix
OUTPUT_PREFIX = 'timeseries_'
