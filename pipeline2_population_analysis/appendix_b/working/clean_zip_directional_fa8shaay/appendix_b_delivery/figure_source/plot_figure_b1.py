#!/usr/bin/env python3
"""Typeset accepted processed curves; no filtering or feature/statistical estimation.

Run from any working directory: python figure_source/plot_figure_b1.py
Dependencies: numpy, matplotlib. All input paths are relative to this script.
"""
from pathlib import Path
import csv
import hashlib
import json
import os
import tempfile
os.environ.setdefault('MPLCONFIGDIR', str(Path(tempfile.gettempdir()) / 'pipeline2_appendix_b_matplotlib'))
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator

HERE = Path(__file__).resolve().parent
OUTPUT = HERE.parent / 'figures'
COLORS = {'DH': '#0072B2', 'VH': '#D55E00'}
CONDITIONS = ('Control', 'Epileptic')
ZTS = (3, 8, 15)
DOMAIN = 'HistoricalAppliedK'

def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()

def main():
    manifest = json.loads((HERE / 'processed_inputs_manifest.json').read_text())
    for name, expected in manifest['PackagedInputsSHA256'].items():
        if sha256(HERE / name) != expected:
            raise ValueError('Packaged input hash mismatch: ' + name)
    arrays = np.load(HERE / 'processed_curves.npz', allow_pickle=False)
    counts = list(csv.DictReader((HERE / 'panel_actual_n.csv').open()))
    # One display range for all six panels, including every animal and group
    # coordinate (negative responses included). No response is rescaled.
    response_keys = [k for k in arrays.files if not k.endswith('__time')]
    global_min = min(float(np.min(arrays[k])) for k in response_keys)
    global_max = max(float(np.max(arrays[k])) for k in response_keys)
    padding = .065 * (global_max - global_min)
    common_ylim = (float(np.floor(global_min - padding)),
                   float(np.ceil(global_max + padding)))
    with plt.rc_context({'font.family':'DejaVu Sans', 'font.size':7,
                         'axes.labelsize':7, 'xtick.labelsize':7,
                         'ytick.labelsize':7, 'axes.titlesize':8,
                         'legend.fontsize':7, 'axes.linewidth':0.55,
                         'pdf.fonttype':42, 'ps.fonttype':42,
                         'path.simplify':False, 'savefig.facecolor':'white'}):
        fig, axes = plt.subplots(2, 3, figsize=(5.65, 4.8), sharex=True)
        fig.subplots_adjust(left=.135, right=.99, bottom=.12, top=.90,
                            hspace=.57, wspace=.35)
        fig.text(.135, .985, 'Control', ha='left', va='top', fontsize=8.5,
                 fontweight='bold')
        fig.text(.135, .492, 'Pilocarpine', ha='left', va='top', fontsize=8.5,
                 fontweight='bold')
        fig.supylabel(r'Baseline-relative response ($u_{\mathrm{K}}$)', x=.012,
                      fontsize=8)
        fig.supxlabel('Time from stimulation onset (s)', y=.025, fontsize=8)
        plot_records = []
        for i, condition in enumerate(CONDITIONS):
            for j, zt in enumerate(ZTS):
                ax = axes[i, j]
                if i == 0:
                    ax.set_title('ZT' + str(zt), pad=5)
                ax.axvspan(0, 30, color='#E6DDBF', alpha=.40, linewidth=0,
                           zorder=0)
                ax.axhline(0, color='#888888', lw=.45, zorder=0)
                labels=[]
                for region in ('DH', 'VH'):
                    prefix = f'{DOMAIN}__{condition}__ZT{zt}__{region}__'
                    keys = sorted(k for k in arrays.files if k.startswith(prefix)
                                  and not k.endswith('__time'))
                    nrow = [r for r in counts if r['Condition']==condition
                            and int(r['ZT'])==zt and r['Region']==region]
                    assert len(nrow)==1 and len(keys)==int(nrow[0]['NWaveformAnimals'])
                    assert sorted(k[len(prefix):] for k in keys)==sorted(nrow[0]['AnimalIDs'].split(';'))
                    for key in keys:
                        x, y = arrays[key+'__time'], arrays[key]
                        line, = ax.plot(x, y, color=COLORS[region], lw=.38,
                                        alpha=.30, zorder=1)
                        assert np.array_equal(line.get_xdata(), x)
                        assert np.array_equal(line.get_ydata(), y)
                        assert common_ylim[0] < float(np.min(y))
                        assert float(np.max(y)) < common_ylim[1]
                        plot_records.append({'Kind':'AnimalTechnicalMean','Key':key,
                                             'NPoints':len(y),'ExactLineCoordinates':True})
                    group = f'GROUP__{condition}__ZT{zt}__{region}'
                    line, = ax.plot(arrays[group+'__time'], arrays[group],
                                    color=COLORS[region], lw=1.35, zorder=3)
                    assert np.array_equal(line.get_xdata(), arrays[group+'__time'])
                    assert np.array_equal(line.get_ydata(), arrays[group])
                    assert common_ylim[0] < float(np.min(arrays[group]))
                    assert float(np.max(arrays[group])) < common_ylim[1]
                    plot_records.append({'Kind':'AcceptedEqualAnimalMean','Key':group,
                                         'NPoints':len(arrays[group]),'ExactLineCoordinates':True})
                    labels.append(f'{region}: n={len(keys)}')
                ax.set_ylim(*common_ylim)
                ax.set_xlim(-10,150)
                ax.set_xticks([0,60,120])
                ax.yaxis.set_major_locator(MaxNLocator(nbins=6))
                ax.spines[['top','right']].set_visible(False)
                ax.tick_params(length=2.5, width=.5, pad=2)
                handles=[Line2D([],[],color=COLORS[r],lw=1.35) for r in ('DH','VH')]
                ax.legend(handles, labels, loc='upper right', frameon=False,
                          borderpad=.05, handlelength=1.2, handletextpad=.4,
                          labelspacing=.18, borderaxespad=.25)
        assert sum(r['Kind']=='AnimalTechnicalMean' for r in plot_records)==86
        assert sum(r['Kind']=='AcceptedEqualAnimalMean' for r in plot_records)==12
        assert all(tuple(ax.get_ylim()) == common_ylim for ax in axes.flat)
        OUTPUT.mkdir(exist_ok=True)
        fig.savefig(OUTPUT/'figure_b1.pdf', dpi=300,
                    metadata={'Title':'Hippocampal potassium responses to a 10 Hz, 30 s train',
                              'Author':'Aitakin Ezzati',
                              'Subject':'Accepted baseline-relative response curves; reconstructed potassium units'})
        fig.savefig(OUTPUT/'figure_b1.png', dpi=300)
        plt.close(fig)
    (HERE/'PLOTTED_COORDINATE_CHECKS.json').write_text(json.dumps({
        'Status':'PASS','AnimalCurves':86,'AcceptedMeanCurves':12,
        'TotalResponseCoordinates':sum(r['NPoints'] for r in plot_records),
        'AllLineCoordinatesExactlyEqualPackagedInputs':True,
        'DisplayWidth_inches':5.65,'DisplayHeight_inches':4.8,
        'PanelSpecificVerticalScales':False,
        'CommonVerticalLimits':list(common_ylim),
        'AcceptedResponseExtrema':[global_min, global_max],
        'AllCoordinatesWithinCommonVerticalLimits':True,
        'ResponseUnitAlias':'u_K = hKU, identical numerical values',
        'NoFeatureOrStatisticalEstimation':True,'NoAdditionalSmoothing':True,
        'Curves':plot_records}, indent=2)+'\n')

if __name__=='__main__':
    main()
