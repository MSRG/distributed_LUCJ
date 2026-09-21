"""University of Toronto palette and Nature-style Matplotlib defaults for the manuscript figures."""
import matplotlib as mpl
import matplotlib.pyplot as plt

# University of Toronto brand colours (same list as compare_batch_size.ipynb)
BLUE, TEAL, PURPLE, RED, LIGHTBLUE, GREEN, MAGENTA, DKGREEN, YELLOW, LIME = (
    '#1E3765', '#007FA3', '#6D247A', '#DC4633', '#6FC7EA', '#00A189', '#AB1368', '#0D534D', '#F1C500', '#8DBF2E')
UOFT = [BLUE, TEAL, PURPLE, RED, LIGHTBLUE, GREEN, MAGENTA, DKGREEN, YELLOW, LIME]
INK, GREY, LIGHTGREY = '#1a1a1a', '#6b6b6b', '#d9d9d9'

# semantic assignments used in every figure
C_LUCJ, C_DLUCJ, C_RANDOM, C_REF = BLUE, RED, PURPLE, GREEN
C_LUCJ_LOW = LIGHTBLUE                     # LUCJ at the smaller shot count

MM = 1 / 25.4
W1, W2 = 89 * MM, 183 * MM                 # Nature single / double column widths (inches)


def apply():
    mpl.rcParams.update({
        'font.family': 'sans-serif',
        'font.sans-serif': ['Arial', 'Helvetica', 'DejaVu Sans'],
        'font.size': 6.5, 'axes.labelsize': 6.5, 'axes.titlesize': 6.5, 'legend.fontsize': 6,
        'xtick.labelsize': 6, 'ytick.labelsize': 6,
        'axes.linewidth': 0.5, 'xtick.major.width': 0.5, 'ytick.major.width': 0.5,
        'xtick.major.size': 2.5, 'ytick.major.size': 2.5, 'lines.linewidth': 1.0, 'lines.markersize': 3.5,
        'axes.spines.top': False, 'axes.spines.right': False,
        'axes.prop_cycle': mpl.cycler(color=UOFT),
        'legend.frameon': False, 'legend.handlelength': 1.4, 'legend.borderaxespad': 0.2,
        'figure.dpi': 150, 'savefig.dpi': 600, 'savefig.bbox': 'tight', 'savefig.pad_inches': 0.02,
        'pdf.fonttype': 42, 'ps.fonttype': 42, 'mathtext.default': 'regular', 'text.usetex': False,
        'axes.labelcolor': INK, 'xtick.color': INK, 'ytick.color': INK, 'text.color': INK, 'axes.edgecolor': INK,
    })


def panel(ax, letter, dx=-0.16, dy=1.04):
    ax.text(dx, dy, letter, transform=ax.transAxes, fontsize=8, fontweight='bold', va='bottom', ha='left')


def save(fig, name, outdir='manuscript_figures'):
    import os
    os.makedirs(outdir, exist_ok=True)
    fig.savefig(f'{outdir}/{name}.pdf')
    fig.savefig(f'{outdir}/{name}.png')
    plt.close(fig)
