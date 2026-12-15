import matplotlib as mpl
import matplotlib.pyplot as plt

TEXTWIDTH_IN = 469.755 / 72.27          # \textwidth of main.tex, in inches

mpl.rcParams.update({
    "pgf.texsystem": "xelatex",
    "pgf.rcfonts": False,
    "pgf.preamble": r"\usepackage{fontspec}\setmainfont{Times New Roman}",
    "font.family": "serif",
    "font.size": 10,
    "axes.labelsize": 10,
    "legend.fontsize": 9,
    "xtick.labelsize": 9,
    "ytick.labelsize": 9,
    "axes.linewidth": 0.6,
    "lines.linewidth": 1.2,
    "xtick.direction": "in",
    "ytick.direction": "in",
    "savefig.bbox": "tight",
    "savefig.pad_inches": 0.02,
})


def figsize(frac=1.0, ratio=0.62):
    """frac must equal the width used in \\simfig[frac]{...} in LaTeX."""
    w = TEXTWIDTH_IN * frac
    return (w, w * ratio)


def save_tex(fig, path):
    """Save a vector PDF whose text is typeset by XeLaTeX."""
    fig.savefig(path, backend="pgf")