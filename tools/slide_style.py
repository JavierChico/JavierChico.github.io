"""Shared plotting defaults for the UCL Keynote talk."""
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

OUT = Path(__file__).resolve().parent / 'slide_figures'
OUT.mkdir(exist_ok=True)
CYAN, GOLD, CORAL, GREY = '#55D9EF', '#FFD166', '#FF7C83', '#B6BCC8'

def setup():
    plt.rcParams.update({
        'font.family': 'sans-serif', 'font.sans-serif': ['Helvetica', 'Arial', 'DejaVu Sans'],
        'font.size': 22, 'axes.labelsize': 24, 'axes.titlesize': 25,
        'xtick.labelsize': 19, 'ytick.labelsize': 19, 'legend.fontsize': 19,
        'figure.facecolor': 'black', 'axes.facecolor': 'black',
        'savefig.facecolor': 'black', 'text.color': 'white',
        'axes.labelcolor': 'white', 'axes.edgecolor': '#B6BCC8',
        'xtick.color': 'white', 'ytick.color': 'white',
        'xtick.direction': 'in', 'ytick.direction': 'in',
        'legend.frameon': False, 'lines.linewidth': 3,
        'axes.spines.top': False, 'axes.spines.right': False,
        'axes.prop_cycle': plt.cycler(color=[CYAN, GOLD, CORAL, GREY]),
        'pdf.fonttype': 42, 'figure.constrained_layout.use': True,
    })

def save(fig, name):
    fig.savefig(OUT / (name + '.pdf'), bbox_inches='tight')
    fig.savefig(OUT / (name + '.png'), dpi=220, bbox_inches='tight')
    plt.close(fig)

setup()
