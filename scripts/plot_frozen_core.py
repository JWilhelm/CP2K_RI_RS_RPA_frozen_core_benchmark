# 0264: figures of the frozen-core RPA scans (Li bcc, Be hcp) from frozen_core_eos.txt of collect_frozen_core.py.
# usage: python3 plot_frozen_core.py frozen_core_eos.txt
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MultipleLocator

HA_MEV = 27211.386
plt.rcParams.update({"font.family": "serif", "font.serif": ["STIXGeneral"], "mathtext.fontset": "stix", "font.size": 10})
legend_style = dict(frameon=True, fancybox=False, edgecolor="black", facecolor="white", framealpha=1, fontsize=8)

li, be, block = [], [], None
for line in open(sys.argv[1]):
    if line.startswith("# Li bcc: geometry"):
        block = li
    elif line.startswith("# Be hcp: geometry"):
        block = be
    elif line.startswith("#") or not line[0].isdigit():
        block = None
    elif block is not None and len(line.split()) == (7 if block is li else 8):
        block.append([float(x) for x in line.split()])
li, be = np.array(li), np.array(be)


def style(ax, label):
    ax.grid(True, which="major", color="0.85", linewidth=0.5)
    ax.grid(True, which="minor", color="0.93", linewidth=0.4)
    ax.set_axisbelow(True)
    lo, hi = ax.get_ylim()
    ax.set_ylim(lo, hi + 0.18 * (hi - lo))
    ax.text(0.03, 0.95, label, transform=ax.transAxes, va="top", ha="left")


fig, axs = plt.subplots(2, 2, figsize=(7.0, 5.4))

# (a) Li E(a): each curve relative to its own energy at a = 3.44 Å
a = li[:, 0]
i0 = np.argmin(abs(a - 3.44))
af = np.linspace(a.min(), a.max(), 200)
ax = axs[0, 0]
for col, name, ls in ((5, "frozen 1s core", "-"), (6, "all electrons", "--")):
    E = (li[:, col] - li[i0, col]) * HA_MEV
    v = a**3 / 2
    p = np.polyfit(v, E, 3)
    ax.plot(af * 100, np.polyval(p, af**3 / 2), ls, color="k", lw=1)
    ax.plot(a * 100, E, "o" if ls == "-" else "s", color="k", mfc="white" if ls == "--" else "k", ms=4, label=name)
ax.set_xlabel(r"$a$ (pm)")
ax.set_ylabel(r"$E(a)-E(a=344\,\mathrm{pm})$ (meV)")
ax.xaxis.set_major_locator(MultipleLocator(5)); ax.xaxis.set_minor_locator(MultipleLocator(1))
ax.yaxis.set_major_locator(MultipleLocator(1)); ax.yaxis.set_minor_locator(MultipleLocator(0.5))
ax.legend(loc="upper right", **legend_style)
ax.set_title("Li bcc, RPA", fontsize=10)
style(ax, "(a)")

# (b) Li core correlation
ax = axs[0, 1]
ax.plot(a * 100, -li[:, 4], "o-", color="k", ms=4, lw=1)
ax.set_xlabel(r"$a$ (pm)")
ax.set_ylabel(r"$E_\mathrm{c}^\mathrm{frozen}-E_\mathrm{c}^\mathrm{all}$ (meV)")
ax.xaxis.set_major_locator(MultipleLocator(5)); ax.xaxis.set_minor_locator(MultipleLocator(1))
ax.yaxis.set_major_locator(MultipleLocator(2)); ax.yaxis.set_minor_locator(MultipleLocator(1))
ax.set_title("Li bcc, 1s core correlation", fontsize=10)
style(ax, "(b)")

# (c) Be core correlation vs a for the three c
ax = axs[1, 0]
for c, mk in ((3.520, "o"), (3.556, "s"), (3.592, "^")):
    s = abs(be[:, 1] - c) < 1e-6
    ax.plot(be[s, 0] * 100, -be[s, 5], mk + "-", color="k", ms=4, lw=1, label=rf"$c$ = {c * 100:.1f} pm")
ax.set_xlabel(r"$a$ (pm)")
ax.set_ylabel(r"$E_\mathrm{c}^\mathrm{frozen}-E_\mathrm{c}^\mathrm{all}$ (meV)")
ax.xaxis.set_major_locator(MultipleLocator(1)); ax.xaxis.set_minor_locator(MultipleLocator(0.5))
ax.yaxis.set_major_locator(MultipleLocator(5)); ax.yaxis.set_minor_locator(MultipleLocator(1))
ax.legend(loc="upper right", **legend_style)
ax.set_title("Be hcp, 1s core correlation", fontsize=10)
style(ax, "(c)")

# (d) Be E(a) at c = 355.6 pm, frozen core vs all electrons, each relative to a = 226.4 pm
ax = axs[1, 1]
s = abs(be[:, 1] - 3.556) < 1e-6
ab = be[s, 0]
j0 = np.argmin(abs(ab - 2.264))
for col, name, mk in ((6, "frozen 1s core", "o"), (7, "all electrons", "s")):
    E = (be[s, col] - be[s, col][j0]) * HA_MEV
    ax.plot(ab * 100, E, mk + ("-" if mk == "o" else "--"), color="k", mfc="white" if mk == "s" else "k", ms=4, lw=1, label=name)
ax.set_xlabel(r"$a$ (pm), $c$ = 355.6 pm")
ax.set_ylabel(r"$E(a)-E(a=226.4\,\mathrm{pm})$ (meV)")
ax.xaxis.set_major_locator(MultipleLocator(1)); ax.xaxis.set_minor_locator(MultipleLocator(0.5))
ax.yaxis.set_major_locator(MultipleLocator(2)); ax.yaxis.set_minor_locator(MultipleLocator(1))
ax.legend(loc="upper right", **legend_style)
ax.set_title("Be hcp, RPA", fontsize=10)
style(ax, "(d)")

fig.tight_layout()
fig.savefig("fig_frozen_core.pdf")
