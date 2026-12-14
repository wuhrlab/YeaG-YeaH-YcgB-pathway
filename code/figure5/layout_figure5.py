"""Style, page geometry and layout check shared by Figure 5 (plot_figure5.py) and Supplementary Fig. S3
(code/supplementary_figures/plot_figure_S3.py).

Importing this module sets the fonts (rcParams). It holds
  - the colours and the two strain labels used in both figures;
  - the page grid on which the panels of both figures are sized: each figure takes two rows of it, so a panel has the same
    height in both figures and both figures have the same width;
  - title() and tidy(), which give every panel its title and its axes style;
  - check_layout(), which both scripts call after saving.
It reads and writes no file.
"""
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.text as mtext

plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["DejaVu Sans"],
                     "pdf.fonttype": 42, "ps.fonttype": 42})
INK, MUTED, FAINT = "#0b0b0b", "#52514e", "#9b9a95"
BG, GRID = "#c9c8c3", "#e6e5e1"
PROT = {"yeaG": "#eda100", "yeaH": "#2a78d6", "ycgB": "#c1272d"}
CANON = "#6a3d9a"
DG = r"$\Delta$$\it{yeaG}$"
TKO = r"$\Delta$$\it{clpP}$ $\Delta$$\it{lon}$ $\Delta$$\it{hslV}$"

# ---------------- page geometry, in inches ----------------
FIGW = 10.6                                                         # width of both figures
# The page grid: four rows on a 10.6 x 13.0 in page (GridSpec top .966, bottom .050, hspace .50, left .058, right .985,
# wspace .42). The figures take the row height, the margins and the gaps from it.
GRID_H, GRID_TOP, GRID_BOTTOM, GRID_HSPACE, GRID_LEFT, GRID_RIGHT, GRID_WSPACE = 13.0, .966, .050, .50, .058, .985, .42
ROW_H = (GRID_TOP - GRID_BOTTOM) * GRID_H / (4 + GRID_HSPACE * 3)   # height of one row (2.165 in)
MARGIN_TOP, MARGIN_BOTTOM = (1 - GRID_TOP) * GRID_H, GRID_BOTTOM * GRID_H   # above the first and below the last row (0.442 and 0.650 in)
GRID_W = (GRID_RIGHT - GRID_LEFT) * FIGW                            # width between the outer axes edges (9.826 in)
GAP_COLUMNS = GRID_WSPACE * GRID_W / (3 + GRID_WSPACE * 2)          # gap between the columns of a row of three panels (1.075 in)
GAP_PAIR = .20 * GRID_W / (2 + .20)                                 # gap between two panels that share a row with wspace .20 (0.893 in)
# Base widths of the four panels that stand in rows of two: a row divided 3.4 : 5.18 with wspace .29 (predicted disorder,
# UniProt keywords) and a row divided 1.15 : 1 with wspace .20 (protease-knockout runs, classes of the earlier survey).
# In each figure the two panels of a row keep the ratio of their base widths.
W_DISORDER, W_KEYWORDS = (2 * GRID_W / (2 + .29) * r_ / (3.4 + 5.18) for r_ in (3.4, 5.18))
W_KNOCKOUT_RUNS, W_CLASSES = (2 * GRID_W / (2 + .20) * r_ / (1.15 + 1) for r_ in (1.15, 1))


def figure_rows(n):
    """Height of a figure of n rows of the page grid, in whole pixels at 250 dpi, and the GridSpec top and bottom that put
    the rows at their grid distance from the top edge."""
    body = n * ROW_H + (n - 1) * GRID_HSPACE * ROW_H
    hfig = round((MARGIN_TOP + body + MARGIN_BOTTOM) * 250) / 250
    top = 1 - MARGIN_TOP / hfig
    return hfig, top, top - body / hfig


def wspace(gap_in, width_in):
    """wspace of a two-column grid of the given width that leaves the given gap, in inches, between its two panels."""
    q = gap_in / width_in
    return 2 * q / (1 - q)


# ---------------- panel title and axes style ----------------
def title(ax, lab, t):
    ax.set_title(f"{lab}   {t}", loc="left", fontsize=8.2, fontweight="bold", pad=6)


def tidy(ax):
    ax.tick_params(labelsize=6.6, colors=MUTED)
    for s in ("top", "right"): ax.spines[s].set_visible(False)
    for s in ("left", "bottom"): ax.spines[s].set_color(GRID)


# ---------------- layout check ----------------
def drawn_texts(fig, renderer):
    """Every text a figure draws (titles, axis labels, labels of the ticks inside the axis range, texts in panels, keys) with its box."""
    off = set()
    for ax in fig.get_axes():
        for axis in (ax.xaxis, ax.yaxis):
            lo, hi = sorted(axis.get_view_interval())
            for tk in list(axis.get_major_ticks()) + list(axis.get_minor_ticks()):
                if not (lo - 1e-9 <= tk.get_loc() <= hi + 1e-9): off.update((id(tk.label1), id(tk.label2)))
    return [(t, t.get_window_extent(renderer)) for t in fig.findobj(mtext.Text) if t.get_visible() and t.get_text().strip() and id(t) not in off]


def check_layout(fig, name, letters):
    """No text of the figure is clipped by its edge or touches another text; the panels carry the given letters in reading
    order; the figure holds nothing but its panels. Prints what it found and stops the script otherwise."""
    fig.canvas.draw(); rn = fig.canvas.get_renderer(); pt = fig.dpi / 72                     # pt: canvas pixels per point
    tb = drawn_texts(fig, rn); wp, hp = fig.get_figwidth() * fig.dpi, fig.get_figheight() * fig.dpi
    clip = [t.get_text() for t, b in tb if b.x0 < 2 or b.y0 < 2 or b.x1 > wp - 2 or b.y1 > hp - 2]
    touch = [(t1.get_text(), t2.get_text()) for i, (t1, b1) in enumerate(tb) for t2, b2 in tb[i + 1:]
             if min(b1.x1, b2.x1) - max(b1.x0, b2.x0) > 0 and min(b1.y1, b2.y1) - max(b1.y0, b2.y0) > 0]
    edge = min(min(b.x0, b.y0, wp - b.x1, hp - b.y1) for _, b in tb) / pt
    print(f"{name}: {len(tb)} texts drawn; clipped by the edge: {clip}; touching another text: {touch}; nearest text is {edge:.1f} pt from the edge")
    assert not clip and not touch, name
    axs = sorted(fig.get_axes(), key=lambda a: (-round(a.get_position().y1, 3), a.get_position().x0))
    got = [a.get_title(loc="left").split("   ")[0] for a in axs]
    print(f"{name}: panel letters in reading order {got}")
    assert got == list(letters), got
    assert not fig.texts and not fig.legends and not fig.images
