"""Render two UCL seminar figures for the website's light and dark themes.

The equations and plots are in slides_sensing.py, copied from the seminar.
Run with the basic conda environment from any directory.
"""
from pathlib import Path
import shutil
import tempfile
import slide_style as style
import slides_sensing as plots

out = Path(__file__).resolve().parents[1] / 'assets' / 'vestibular'
out.mkdir(parents=True, exist_ok=True)
temporary = tempfile.TemporaryDirectory()
style.OUT = Path(temporary.name)
for theme in ('light', 'dark'):
    light = theme == 'light'
    bg, ink, grey = ('#f0f0f0', '#050505', '#555555') if light else ('#111111', '#ffffff', '#aaaaaa')
    plots.CYAN, plots.GOLD, plots.CORAL, plots.GREY = (('#007e91', '#956500', '#bb4454', grey) if light else ('#55D9EF', '#FFD166', '#FF7C83', grey))
    style.plt.rcParams.update({'figure.facecolor': bg, 'axes.facecolor': bg, 'savefig.facecolor': bg,
        'text.color': ink, 'axes.labelcolor': ink, 'axes.edgecolor': grey,
        'xtick.color': ink, 'ytick.color': ink})
    plots.response_figure()
    plots.frequency_figure()
    for name in ('forcing_response', 'frequency_response'):
        shutil.copyfile(style.OUT / (name + '.png'), out / (name + '-' + theme + '.png'))

temporary.cleanup()
