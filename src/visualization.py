"""Shared figure formatting and export helpers."""
from pathlib import Path
import matplotlib.pyplot as plt

GREEN, YELLOW = "#264f45", "#f2c94c"
PICS = None

def configure_output(path):
    global PICS
    PICS = Path(path)
    PICS.mkdir(parents=True, exist_ok=True)

def save(name):
    plt.savefig(PICS / f"{name}.png", dpi=200, bbox_inches="tight")
    plt.show()

def style(ax, title, xlabel=None, ylabel=None, **title_kw):
    ax.set_title(title, color=GREEN, fontweight="bold", **title_kw)
    ax.set_xlabel(xlabel, color=GREEN)
    ax.set_ylabel(ylabel, color=GREEN)
    ax.tick_params(colors=GREEN)
    ax.spines[["top", "right"]].set_visible(False)
    ax.spines[["left", "bottom"]].set_color(GREEN)

def draw_table(rows, header, name, figsize, fontsize, yscale, loc="center", widths=None,
               left_first=False, highlight_rows=()):
    fig, ax = plt.subplots(figsize=figsize)
    ax.axis("off")
    tbl = ax.table(cellText=rows, colLabels=header, loc="center", cellLoc=loc, colWidths=widths)
    tbl.auto_set_font_size(False)
    tbl.set_fontsize(fontsize)
    if widths is None:
        tbl.auto_set_column_width(list(range(len(header))))
    tbl.scale(1, yscale)

    for (r, c), cell in tbl.get_celld().items():
        cell.set_edgecolor(GREEN)
        if r == 0:
            cell.set_facecolor(GREEN)
            cell.set_text_props(color=YELLOW, weight="bold")
        else:
            if r - 1 in highlight_rows:
                cell.set_facecolor("#fbf0c8")
            if left_first and c == 0:
                cell.set_text_props(color=GREEN, ha="left")
            else:
                cell.set_text_props(color=GREEN)

    fig.canvas.draw()
    for c in range(len(header) - 1):
        h = tbl.get_celld()[(0, c)]
        x = h.get_x() + h.get_width()
        ax.plot([x, x], [h.get_y(), h.get_y() + h.get_height()], color=YELLOW, linewidth=0.5,
                transform=ax.transAxes, zorder=20, clip_on=False, solid_capstyle="butt")
    save(name)

def plot_added(results, name, title="Added score from genes on top of chromosome 3"):
    fig, ax = plt.subplots(figsize=(9, 0.9 * len(results) + 1.6))
    for i, info in enumerate(results.values()):
        ax.plot([info["ci_low"], info["ci_high"]], [i, i], color=GREEN, lw=2.5)
        ax.plot(info["added_score"], i, "o", color=YELLOW, markeredgecolor=GREEN, markersize=10)
        ax.text(info["ci_high"] + 0.01, i, f"{info['added_score']:+.2f}", va="center", color=GREEN, fontweight="bold")
    ax.axvline(0, color=GREEN, ls="--", lw=1)
    ax.set_yticks(range(len(results)))
    ax.set_yticklabels(list(results))
    ax.invert_yaxis()
    ax.set_xlabel("Change in score vs chromosome 3 only (95% interval; 0 = no added value)")
    ax.set_title(title, color=GREEN, fontweight="bold")
    ax.spines[["top", "right"]].set_visible(False)
    plt.tight_layout()
    save(name)
