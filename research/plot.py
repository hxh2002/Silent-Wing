"""Plot the comparison from already-computed cases. Optional Matplotlib dependency."""

import json
from fractions import Fraction
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

out = Path(__file__).resolve().parent / "results"
cases = json.loads((out / "orders.json").read_text())
cal = json.loads((out / "experiment.json").read_text())["calibration"]
ink, slate, orange, blue = "#132d40", "#426073", "#af491b", "#056a87"
plt.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "font.size": 10,
        "axes.spines.right": False,
        "axes.spines.top": False,
        "axes.edgecolor": "#adc0ce",
        "text.color": ink,
        "xtick.color": slate,
        "ytick.color": slate,
        "axes.labelcolor": ink,
        "axes.titleweight": "bold",
        "axes.titlesize": 12,
        "axes.titlepad": 15,
    }
)
fig, (ax, bx) = plt.subplots(
    1, 2, figsize=(11.8, 4.1), gridspec_kw={"width_ratios": [1.48, 1.0]}, layout="constrained"
)
for design, label, color, marker in [
    ("windows", "Contiguous windows", orange, "s"),
    ("subsets", "All subsets", blue, "o"),
]:
    rows = [r for r in cases if r["design"] == design]
    x = np.arange(1, 17)
    y = np.array([r["limit"][0] for r in rows])
    ax.plot(x, y, color=color, lw=1.8, marker=marker, markersize=4.8, label=label)
    ax.annotate(
        f"{y[-2]:.5f}",
        (15, y[-2]),
        xytext=(14.7, y[-2] + 0.052),
        ha="right",
        color=color,
        weight="bold",
    )
ax.plot([15, 15], [0.02, 0.45], color=ink, lw=1, ls="--")
ax.text(14.8, 0.248, "64×", ha="right", va="center", weight="bold", fontsize=14)
ax.set(
    xticks=[1, 3, 5, 7, 9, 11, 13, 15, 16],
    xlim=(0.75, 16.4),
    ylim=(-0.045, 1.03),
    xlabel="Slots per marginal  r",
    ylabel="Worst gap in limiting error sum",
)
ax.legend(frameon=False, loc="upper right")
ax.set_title("A   What can local distributions miss?", loc="left")
bx.set_title("B   One event per background task", loc="left")
for y, key, name, color in [
    (1, "high", "Both edges shared or neither", blue),
    (0, "low", "Exactly one edge shared", orange),
]:
    r = cal[key]["result"]
    lo, hi = r["finite"]
    bx.text(0, y + 0.25, name, weight="bold", fontsize=10.5)
    bx.plot([lo, hi], [y, y], color=color, lw=6, solid_capstyle="butt")
    bx.text(
        0, y - 0.24, f"{r['hits']:,} / 10,000    [{lo:.3f}, {hi:.3f}]", color=color, weight="bold"
    )
bx.set(
    xticks=[0, 0.2, 0.4, 0.6],
    yticks=[],
    xlim=(-0.012, 0.64),
    ylim=(-0.5, 1.57),
    xlabel="Finite-sample error sum  ·  95% intervals",
)
bx.spines["left"].set_visible(False)
for p in (ax, bx):
    p.grid(axis="x" if p == bx else "y", lw=0.6, color="#dee7ec")
    p.set_axisbelow(True)
fig.savefig(out / "history.png", dpi=200, facecolor="white", bbox_inches="tight", pad_inches=0.15)
plt.close(fig)

# Equal-size designs. Each filled slot denotes one distinct leave-one-out marginal.
fig, (cx, dx) = plt.subplots(1, 2, figsize=(12, 3.25), gridspec_kw={"width_ratios": [1.27, 1.0]})
fig.subplots_adjust(left=0.035, right=0.967, top=0.78, bottom=0.21, wspace=0.14)
cx.set_title("A   Which slots are omitted?", loc="left")
dx.set_title("B   Worst gap in optimal error sum", loc="left")
for j, name, title, color in [(1, "cluster", "Clustered", orange), (0, "spread", "Spread", blue)]:
    entry = json.loads((out / f"{name}.report.json").read_text())
    omitted = entry["request"]["omissions"]
    r = entry["result"]
    edges = r["finite_witness"]["edges"]
    cx.text(0.75, j + 0.32, f"{title}     ·     c = {len(edges)}", color=color, weight="bold")
    for i in range(1, 17):
        cx.scatter(
            i, j, s=250, marker="s", color=color if i in omitted else "#e5ebef", edgecolor="none"
        )
        cx.text(
            i,
            j,
            str(i),
            color="white" if i in omitted else ink,
            ha="center",
            va="center",
            size=8.3,
            weight="bold",
        )
    for i in edges:
        cx.plot([i, i, i + 1, i + 1], [j - 0.19, j - 0.25, j - 0.25, j - 0.19], color=color, lw=1.3)
    l, h = r["finite"]
    z = r["limit"][0]
    dx.plot([l, h], [j, j], lw=7, color=color, alpha=0.32, solid_capstyle="butt")
    dx.plot([z], [j], marker="o", ms=9, markeredgecolor="white", color=color)
    dx.text(0.5 * (h + l), j + 0.27, f"Limit   {z:.5f}", weight="bold", color=color, ha="center")
    dx.text(
        0.5 * (h + l),
        j - 0.29,
        f"[{np.floor(1e4 * l) / 1e4:.4f}, {np.ceil(1e4 * h) / 1e4:.4f}]",
        color=slate,
        ha="center",
        size=9,
    )
cx.set(xlim=(0.3, 16.7), ylim=(-0.55, 1.62))
cx.axis("off")
dx.set(yticks=[], xticks=np.arange(0, 0.201, 0.05), xlim=(-0.008, 0.202), ylim=(-0.55, 1.62))
dx.spines["left"].set_visible(False)
dx.grid(axis="x", lw=0.6, color="#dee7ec")
dx.set_axisbelow(True)
fig.text(
    0.035,
    0.055,
    "Eight omissions per design   ·   Brackets mark witness edges",
    fontsize=9.4,
    color=slate,
)
fig.text(
    0.59, 0.055, "Shading gives analytical bounds at m = 10,000,000", fontsize=9.4, color=slate
)
fig.savefig(out / "panels.png", dpi=180, facecolor="white", bbox_inches="tight", pad_inches=0.19)
plt.close(fig)


# Same omission count at every slot, different interactions between masks.


fig, (a, b) = plt.subplots(1, 2, figsize=(11.6, 3.8), gridspec_kw={"width_ratios": [1, 1.24]})
fig.subplots_adjust(left=0.04, right=0.968, top=0.83, bottom=0.23, wspace=0.28)
a.set_title("A   Each slot is missing exactly once", loc="left")
b.set_title("B   Ratio of worst limiting gaps", loc="left")
a.set(xlim=(-0.35, 7.0), ylim=(-0.5, 7.75))
a.axis("off")
ratios = []
for name, title, offset, color in [
    ("chain", "Chain", 4.2, blue),
    ("triangle", "Triangle", 0, orange),
]:
    record = json.loads((out / f"{name}.report.json").read_text())
    rr = record["result"]
    factor = Fraction(rr["components"][0]["normalized"][0])
    ratios.append(factor)
    a.text(
        -0.28,
        offset + 2.95,
        f"{title}   ·   normalized gap  {factor}",
        color=color,
        weight="bold",
        fontsize=11,
    )
    for i, mask in enumerate(record["request"]["omissions"][:3]):
        a.text(-0.25, offset + 2 - i, "ABC"[i], va="center", color=slate, weight="bold")
        for x in range(1, 7):
            a.add_patch(
                plt.Rectangle(
                    (x - 0.39, offset + 2 - i - 0.37),
                    0.78,
                    0.74,
                    fc=color if x in mask else "#e4ecf2",
                    ec="none",
                )
            )
            a.text(
                x,
                offset + 2 - i,
                str(x),
                ha="center",
                va="center",
                color="white" if x in mask else slate,
                weight="bold" if x in mask else "normal",
                size=9,
            )
fig.text(
    0.03,
    0.066,
    "Rows are separate distributions. Dark cells mark missing slots.",
    size=9,
    color=slate,
)
q = np.arange(1, 21)
y = float(ratios[1] / ratios[0]) ** q
b.set_yscale("log")
b.set(
    xticks=[1, 4, 8, 12, 16, 20],
    xlim=(0.5, 21.5),
    ylim=(0.9, 590),
    yticks=[1, 4, 16, 64, 256],
    yticklabels=["1×", "4×", "16×", "64×", "256×"],
)
b.minorticks_off()
b.set_axisbelow(True)
b.grid(axis="y", lw=0.65, color="#d3dee6")
b.plot(q, y, lw=2.2, color=ink)
for ix in [0, 7, 15, 19]:
    b.scatter(q[ix], y[ix], s=36, color=orange, zorder=3)
    b.annotate(
        f"{y[ix]:.2f}×",
        (q[ix], y[ix]),
        xytext=(6, -12) if ix < 19 else (-6, 1),
        textcoords="offset points",
        ha="left" if ix < 19 else "right",
        color=ink,
        size=10,
        weight="bold",
    )
b.text(
    0.045,
    0.87,
    r"Triangle / Chain  =  $(4/3)^q$",
    transform=b.transAxes,
    color=ink,
    weight="bold",
    size=11,
)
b.set_xlabel("Copies  q   ·   one retained slot separates copies", labelpad=9)
fig.savefig(out / "masks.png", dpi=185, facecolor="white", bbox_inches="tight", pad_inches=0.20)
plt.close(fig)
