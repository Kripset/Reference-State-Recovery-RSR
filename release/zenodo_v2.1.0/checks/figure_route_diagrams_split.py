"""Draws the route diagrams, one PNG per diagram, into ../paper/figs/rd_*.png (Version 2: each route's
diagram sits in that route's section). Same drawing code as the Version 1 combined figure.

Run: python figure_route_diagrams.py   (needs numpy and matplotlib)
The numbers printed on panels (e) to (h) are those of checks_diagrams.json.
Panels (a) to (c) carry no footnote: their captions in the paper say it (24 Dec 2026 Zenodo audit).
"""
import json
import pathlib

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, FancyArrowPatch

HERE = pathlib.Path(__file__).resolve().parent
OUT = HERE.parent / "paper" / "figs" / "fig5_route_diagrams.png"
R = json.loads((HERE / "checks_diagrams.json").read_text())

COL = {1: "#1f5fa8", 2: "#c8641e", 3: "#2a8a3e", "prior": "#888888"}
plt.rcParams.update({"font.size": 9, "font.family": "serif", "mathtext.fontset": "cm"})


def node(ax, x, y, label, target=False):
    ax.add_patch(Circle((x, y), 0.13, facecolor="black" if target else "white",
                        edgecolor="black", lw=1.2, zorder=3))
    ax.text(x, y + 0.24, label, ha="center", va="bottom", fontsize=10)


def ground(ax, x, y):
    for k, half in enumerate([0.16, 0.10, 0.04]):
        ax.plot([x - half, x + half], [y - 0.06 * k, y - 0.06 * k], color="black", lw=1.2)


def edge(ax, p, q, route, label="", rad=0.0, exact=False, prior=False, lpos=0.5, loff=(0, 0.08)):
    col = COL["prior"] if prior else COL[route]
    style = "dotted" if prior else "solid"
    lw = 3.4 if exact else 1.6
    arr = FancyArrowPatch(p, q, connectionstyle=f"arc3,rad={rad}", arrowstyle="-",
                          color=col, lw=lw, linestyle=style, zorder=1, shrinkA=9, shrinkB=9)
    ax.add_patch(arr)
    if label:
        mx = p[0] + lpos * (q[0] - p[0]) + loff[0]
        my = p[1] + lpos * (q[1] - p[1]) + loff[1]
        ax.text(mx, my, label, color=col, ha="center", va="bottom", fontsize=8)


def frame(ax, title, foot=""):
    ax.set_xlim(-0.2, 2.6)
    ax.set_ylim(-1.2, 1.3)
    ax.set_aspect("equal")
    ax.axis("off")
    if foot:
        ax.text(1.2, -1.12, foot, ha="center", va="bottom", fontsize=8.2)


fig, axes = plt.subplots(2, 4, figsize=(12.4, 5.9))
G = -0.55  # height of the ground symbol

# (a) Route 1 template
ax = axes[0, 0]
frame(ax, "(a) Route 1: the unit's later data")
node(ax, 0.4, 0.5, r"$\psi$", True)
node(ax, 2.0, 0.5, r"$\kappa$")
edge(ax, (0.4, 0.5), (2.0, 0.5), 1, r"$w_1,\ g_1$", rad=0.35, loff=(0, 0.28))
edge(ax, (0.4, 0.5), (2.0, 0.5), 1, r"$w_2,\ g_2$", rad=-0.35, loff=(0, -0.42))

# (b) Route 2 template
ax = axes[0, 1]
frame(ax, "(b) Route 2: other units")
node(ax, 0.4, 0.6, r"$\psi$", True)
node(ax, 1.6, 0.6, r"$c$")
edge(ax, (0.4, 0.6), (1.6, 0.6), 1, r"target unit")
for x in (1.1, 1.6, 2.1):
    edge(ax, (1.6, 0.6), (x, G), 2)
    ground(ax, x, G)
ax.text(2.25, 0.05, "members", color=COL[2], fontsize=8)

# (c) Route 3 template
ax = axes[0, 2]
frame(ax, "(c) Route 3: records and preserved laws")
node(ax, 0.4, 0.6, r"$\psi_1$", True)
node(ax, 1.9, 0.6, r"$\psi_2$", True)
edge(ax, (0.4, 0.6), (0.4, G), 3, exact=True)
ground(ax, 0.4, G)
ax.text(0.5, 0.0, "record", color=COL[3], fontsize=8)
edge(ax, (0.4, 0.6), (1.9, 0.6), 3, "preserved law", exact=True)

# (d) legend
ax = axes[0, 3]
frame(ax, "(d) How to read and compute")
items = [
    ("black", "target node (filled), nuisance node (open)"),
    (COL[1], "Route 1 datum: weight $w=a^2/s^2$, gain $g=-b/a$"),
    (COL[2], "Route 2 datum"),
    (COL[3], "Route 3: exact record or preserved law (thick)"),
    (COL["prior"], "prior (dotted): precision only, never identification"),
]
for k, (c, t) in enumerate(items):
    ax.plot([-0.1, 0.2], [1.1 - 0.24 * k] * 2, color=c, lw=3.0 if k == 3 else 1.6,
            linestyle="dotted" if k == 4 else "solid")
    ax.text(0.3, 1.1 - 0.24 * k, t, va="center", fontsize=7.6)
rules = (r"series: $w=\frac{w_1w_2}{w_1g_1^2+w_2}$, gain $g_1g_2$" "\n"
         r"parallel, equal gains: $w=w_1+w_2$" "\n"
         r"loop: $w=\frac{w_1w_2(g_1-g_2)^2}{w_1g_1^2+w_2g_2^2}$ to ground" "\n"
         r"identified iff grounded or unbalanced loop")
ax.text(-0.1, -0.72, rules, fontsize=8.0, va="center", linespacing=1.9)

# (e) complementary
e1 = R["ex1_complementary"]
ax = axes[1, 0]
frame(ax, "(e) Complementary (Ex. 8.9)",
      rf"series: $w=1/52$, sd $={e1['sd_bound']:.1f}$" "\n" rf"$\hat\psi={e1['one_draw_estimate']}$ (truth 400)")
node(ax, 0.4, 0.6, r"$\psi$", True)
node(ax, 1.6, 0.6, r"$c$")
edge(ax, (0.4, 0.6), (1.6, 0.6), 1, r"$\frac{1}{36},\ g=-1$")
for x in (0.95, 1.4, 1.85, 2.3):
    edge(ax, (1.6, 0.6), (x, G), 2)
    ground(ax, x, G)
ax.text(2.15, 0.15, r"$4\times\frac{1}{64}$", color=COL[2], fontsize=8)

# (f) validation
e2 = R["ex2_validation"]
ax = axes[1, 1]
frame(ax, "(f) Concurrent validation (Ex. 8.10)",
      rf"parallel: $w={e2['diagram_parallel']:.2f}$, sd $={e2['sd_pooled']:.2f}$" "\n"
      rf"one cycle: $Q={e2['Q']:.2f}$ on 1 df")
node(ax, 1.2, 0.7, r"$\psi$", True)
edge(ax, (1.2, 0.7), (0.6, G), 3, r"$1/0.4^2$", lpos=0.5, loff=(-0.3, 0))
edge(ax, (1.2, 0.7), (1.8, G), 2, r"$1/0.3^2$", lpos=0.5, loff=(0.3, 0))
ground(ax, 0.6, G)
ground(ax, 1.8, G)

# (g) two routes
e3 = R["ex3_two_routes"]
ax = axes[1, 2]
frame(ax, "(g) Two routes, 1 and 3 (Ex. 8.11)",
      rf"$w=5\times4=20$, sd$(\hat\psi_2)={e3['sd_psi2']:.2f}$" "\n" rf"$\hat\psi_2={e3['one_draw_estimate_psi2']}$ (truth 57.3)")
node(ax, 0.4, 0.6, r"$\psi_1$", True)
node(ax, 2.0, 0.6, r"$\psi_2$", True)
edge(ax, (0.4, 0.6), (0.4, G), 3, exact=True)
ground(ax, 0.4, G)
ax.text(0.5, 0.0, r"record $\psi_1=50$", color=COL[3], fontsize=8)
for rad in (-0.3, -0.15, 0.0, 0.15, 0.3):
    edge(ax, (2.0, 0.6), (0.4, 0.6), 1, rad=rad)
ax.text(1.2, 0.98, r"$5\times(4,\ g=1)$", color=COL[1], ha="center", fontsize=8)

# (h) Route 1 alone
e4 = R["ex4_route1_alone"]
ax = axes[1, 3]
frame(ax, "(h) Route 1 alone (Ex. 8.12)",
      rf"loop: $w={e4['diagram_loop']:.1f}$, sd $={e4['sd_bound']:.3f}$" "\n" rf"$\hat x_0={e4['one_draw_estimate']}$ (truth 1)")
node(ax, 0.4, 0.5, r"$x_0$", True)
node(ax, 2.0, 0.5, r"$\kappa$")
g = e4["gains"]
edge(ax, (0.4, 0.5), (2.0, 0.5), 1, rf"$g={g[0]}$", rad=0.35, loff=(0, 0.28))
edge(ax, (0.4, 0.5), (2.0, 0.5), 1, rf"$g={g[1]}$", rad=-0.35, loff=(0, -0.42))

fig.tight_layout(h_pad=0.6, w_pad=0.4)
fig.canvas.draw()
NAMES = {(0, 0): "rd_route1", (0, 1): "rd_route2", (0, 2): "rd_route3", (0, 3): "rd_rules",
         (1, 0): "rd_ex_complement", (1, 1): "rd_ex_validate", (1, 2): "rd_ex_pairs", (1, 3): "rd_ex_r1alone"}
from matplotlib.transforms import Bbox
from PIL import Image, ImageChops  # Pillow ships with matplotlib


def trim(path, pad=12):
    """Crop the white margin left by the fixed axis limits, keeping a small border."""
    im = Image.open(path).convert("RGB")
    box = ImageChops.difference(im, Image.new("RGB", im.size, "white")).getbbox()
    if box:
        x0, y0, x1, y1 = box
        im.crop((max(x0 - pad, 0), max(y0 - pad, 0), min(x1 + pad, im.width), min(y1 + pad, im.height))).save(path)


for (i, j), name in NAMES.items():
    ax = axes[i, j]
    bb = ax.get_tightbbox(fig.canvas.get_renderer()).transformed(fig.dpi_scale_trans.inverted())
    bb = Bbox.from_extents(bb.x0 - 0.04, bb.y0 - 0.04, bb.x1 + 0.04, bb.y1 + 0.04)
    out = OUT.parent / f"{name}.png"
    fig.savefig(out, dpi=220, bbox_inches=bb)
    trim(out)
    print("wrote", out.name)
plt.close(fig)
