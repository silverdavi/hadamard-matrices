"""Shared Warm Archival figure style for hadamard-matrices."""
from pathlib import Path
import matplotlib as mpl
import matplotlib.pyplot as plt

FIG_DIR = Path(__file__).resolve().parent

# Warm archival palette (semantic color tokens)
TERRACOTTA = "#B4502F"
BLUE = "#4E7384"
MOSS = "#8C8A4A"
GOLD = "#CBA13C"
UMBER = "#6A2A1C"
INK = "#241E18"
ANNO = "#6B5E50"
GRID = "#ECE4D8"
PALE = "#F4F1EC"
PALE_BLUE = "#E7EEF1"
PALE_TERRA = "#F3E3DC"
PALE_GOLD = "#F7F0DC"
WHITE = "#FFFFFF"


def apply_style():
    mpl.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Helvetica Neue", "Helvetica", "Arial", "DejaVu Sans"],
        "mathtext.fontset": "stixsans",
        "font.size": 8.5,
        "axes.labelsize": 8.5,
        "axes.titlesize": 9.0,
        "axes.titleweight": "bold",
        "xtick.labelsize": 7.8,
        "ytick.labelsize": 7.8,
        "legend.fontsize": 7.8,
        "axes.linewidth": 0.7,
        "axes.edgecolor": INK,
        "axes.labelcolor": INK,
        "text.color": INK,
        "xtick.color": INK,
        "ytick.color": INK,
        "xtick.direction": "out",
        "ytick.direction": "out",
        "xtick.major.size": 3.0,
        "ytick.major.size": 3.0,
        "xtick.major.width": 0.65,
        "ytick.major.width": 0.65,
        "savefig.facecolor": WHITE,
        "figure.facecolor": WHITE,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
    })


def despine(ax):
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)


def save_fig(fig, name, dpi=300):
    pdf_path = FIG_DIR / f"{name}.pdf"
    png_path = FIG_DIR / f"{name}.png"
    fig.savefig(pdf_path, bbox_inches="tight", pad_inches=0.06, facecolor=WHITE)
    fig.savefig(png_path, dpi=dpi, bbox_inches="tight", pad_inches=0.06, facecolor=WHITE)
    plt.close(fig)
    print(f"Saved {pdf_path.name} and {png_path.name}")
