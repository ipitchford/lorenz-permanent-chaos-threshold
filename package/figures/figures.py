#!/usr/bin/env python3
"""Draw the two figures of the paper from data/. Requires NumPy and Matplotlib.

    python3 figures.py OUTPUT_DIRECTORY
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("pdf")
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
RC, RH = 24.0579003880, 470 / 19
BLUE, RED, GREEN, GREY = "#1f4e79", "#b03a2e", "#2e7d4f", "#777777"
plt.rcParams.update({"font.family": "serif", "mathtext.fontset": "cm", "font.size": 9, "axes.spines.top": False,
                     "axes.spines.right": False, "pdf.fonttype": 42})


def section(out):
    rows = [l.split() for l in (HERE / "data/section.txt").read_text().splitlines()]
    S, T, O = (np.array([list(map(float, l[1:])) for l in rows if l[0] == k]) for k in "STO")
    fig, ax = plt.subplots(1, 2, figsize=(6.3, 3.1), width_ratios=[1.25, 1], constrained_layout=True)
    r = np.linspace(23.6, 25, 300)
    eq = np.sqrt(8 / 3 * (r - 1))
    cycle = (np.append(S[:, 0], RH), np.append(S[:, 2], np.sqrt(8 / 3 * (RH - 1))))
    for a in ax:
        for m, c in ((O[:, 0] < RC, "#c9a39c"), (O[:, 0] >= RC, "#8fa8c2")):
            a.plot(O[m, 0], O[m, 1], ".", ms=1.1, mew=0, color=c, rasterized=True)
        a.plot(T[:, 0], T[:, 1], color=BLUE, lw=1.3)
        a.plot(*cycle, color=RED, lw=1.3, ls=(0, (5, 1.5)))
        a.plot(r[r <= RH], eq[r <= RH], color=GREEN, lw=1.5)
        a.plot(r[r >= RH], eq[r >= RH], color=GREEN, lw=1.2, ls=":")
        for v in (RC, RH):
            a.axvline(v, color=GREY, lw=.6)
        a.set_xlabel("$r$")
    ax[0].plot(T[:, 0], T[:, 2], color=BLUE, lw=1.3)
    ax[0].set(xlim=(23.6, 25), ylim=(-8.2, 10.4), ylabel="ordinate $y$ of downward hits (folded)")
    for x, s in ((23.83, "chaos\nis temporary"), (24.397, "permanent chaos and\ntwo stable equilibria"), (24.87, "equilibria\nunstable")):
        ax[0].text(x, 9.5, s, ha="center", va="center", fontsize=7.5)
    ax[1].set(xlim=(23.95, 24.17), ylim=(4.5, 5.1))
    ax[1].set_xticks([23.95, 24.0, 24.05, 24.1, 24.15])
    ax[1].text(24.163, 4.80, "largest ordinate\nof the chaotic set", color=BLUE, ha="right", va="top", fontsize=7.5)
    ax[1].text(24.054, 4.86, "saddle cycle", color=RED, ha="right", va="bottom", fontsize=7.5)
    ax[1].text(RC - .003, 4.52, "$r_*$", ha="right", fontsize=9)
    ax[0].text(RC - .015, -7.9, "$r_*$", ha="right", fontsize=9)
    ax[0].text(RH + .015, -7.9, "$470/19$", ha="left", fontsize=9)
    fig.savefig(out / "section.pdf", dpi=600, metadata={"CreationDate": None})


def lifetime(out):
    d = np.loadtxt(HERE / "data/lifetime.txt")
    g = 3 * (np.sqrt(81 + 40 * RC) - 11) / 16
    fig, ax = plt.subplots(figsize=(4.6, 3.3), constrained_layout=True)
    x = np.array([5e-6, .4])
    k = d[-1, 4] * d[-1, 0] ** g
    ax.loglog(x, k * x ** -g, color=GREY, lw=1, label=r"slope $-\gamma_*=-3.9938\ldots$")
    ax.loglog(d[:, 0], d[:, 4], "o", color=BLUE, ms=4, label="numerical estimate")
    ax.axvspan(5e-6, RC - 24.0578, color="#dbe5ef", lw=0)
    ax.text(5.8e-6, 1e6, "distances with\n$r\\geq\\mathregular{24.0578}$", fontsize=8, color=BLUE)
    ax.axhline(4.35e17, color=RED, lw=.8, ls=(0, (5, 2)))
    ax.text(.35, 6.5e17, "turns in the age of the universe,\none turn per second", ha="right", va="bottom", fontsize=7.5, color=RED)
    ax.set(xlim=(5e-6, .4), ylim=(1e4, 1e23), xlabel=r"distance $r_*-r$ below the threshold", ylabel="mean number of turns before escape")
    ax.legend(frameon=False, fontsize=8, loc="lower center", bbox_to_anchor=(.42, .0))
    fig.savefig(out / "lifetime.pdf", metadata={"CreationDate": None})


if __name__ == "__main__":
    out = Path(sys.argv[1] if len(sys.argv) > 1 else ".")
    section(out)
    lifetime(out)
