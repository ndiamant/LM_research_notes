import os
import collections
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

S = os.environ.get("SMFNET_SCRATCH", ".")
BIN, HALF = 100, 2000
NB = 2 * HALF // BIN
EMB, S2 = "#257de0", "#f47230"
TXT, TXT2, GRID = "#191919", "#666666", "#dddddd"

centers = collections.defaultdict(list)
for line in open(f"{S}/top5_regions.txt"):
    _, c, m = line.split("\t")
    centers[c].append(int(m))
for c in centers:
    centers[c] = np.array(sorted(centers[c]))


def profile(path):
    cov = np.zeros(NB); met = np.zeros(NB)
    for line in open(path):
        f = line.split("\t")
        arr = centers.get(f[0])
        if arr is None: continue
        p = int(f[1]); i = np.searchsorted(arr, p); best = None
        for j in (i - 1, i):
            if 0 <= j < len(arr):
                d = p - arr[j]
                if best is None or abs(d) < abs(best): best = d
        if best is None or not (-HALF <= best < HALF): continue
        b = (best + HALF) // BIN
        cov[b] += float(f[3]); met[b] += float(f[4])
    r = np.divide(met, cov, out=np.zeros(NB), where=cov > 0)
    return r / np.concatenate([r[:5], r[-5:]]).mean()


x = np.arange(NB) * BIN - HALF + BIN / 2
prof = {k: profile(f"{S}/{k}_top5_raw.bed") for k in ("POL2", "S2POL2", "SMF", "S2SMF")}
tss_e = np.loadtxt(f"{S}/tss_pol2.tsv", usecols=4)
tss_s = np.loadtxt(f"{S}/s2_tss_pol2.tsv", usecols=4)

fig, axes = plt.subplots(1, 3, figsize=(12.0, 3.6))
for ax in axes:
    ax.set_facecolor("white")
    ax.grid(True, color=GRID, lw=0.6, zorder=0)
    ax.set_axisbelow(True)
    for s in ("top", "right"): ax.spines[s].set_visible(False)
    for s in ("left", "bottom"): ax.spines[s].set_color(GRID)
    ax.tick_params(colors=TXT2, labelsize=8.5, length=3)

def panel(ax, a, b, title, ylab):
    ax.axhline(1.0, color=TXT2, lw=0.9, ls=(0, (4, 3)), zorder=1)
    ax.plot(x, prof[a], color=EMB, lw=2.0, zorder=3)
    ax.plot(x, prof[b], color=S2, lw=2.0, zorder=3)
    ax.set_title(title, fontsize=10.5, color=TXT, loc="left", pad=8)
    ax.set_xlabel("distance from CAGE TSS (bp)", fontsize=9, color=TXT2)
    ax.set_ylabel(ylab, fontsize=9, color=TXT2)
    ax.set_xlim(-HALF, HALF)

panel(axes[0], "POL2", "S2POL2", "Pol II (DiMeLo, A methylation)", "fold over flank")
axes[0].set_ylim(0.9, 2.75)
axes[0].annotate("S2 cells  2.52x", (0, prof["S2POL2"].max()), xytext=(180, 2.42),
                 fontsize=9, color=S2, weight="bold")
axes[0].annotate("2-3 hr embryo  1.21x", (0, prof["POL2"].max()), xytext=(180, 1.30),
                 fontsize=9, color=EMB, weight="bold")

panel(axes[1], "SMF", "S2SMF", "SMF accessibility (CpG/GpC)", "fold over flank")
axes[1].set_ylim(0.9, 2.75)
axes[1].annotate("S2 cells  1.93x", (0, prof["S2SMF"].max()), xytext=(180, 1.86),
                 fontsize=9, color=S2, weight="bold")
axes[1].annotate("embryo  1.53x", (0, prof["SMF"].max()), xytext=(180, 1.36),
                 fontsize=9, color=EMB, weight="bold")

ax = axes[2]
for v, col in ((tss_e, EMB), (tss_s, S2)):
    sv = np.sort(v)
    ax.plot(sv, 1 - np.arange(len(sv)) / len(sv), color=col, lw=2.0, zorder=3)
ax.axvline(1.5, color=TXT2, lw=0.9, ls=(0, (4, 3)), zorder=1)
ax.set_xlim(0.5, 3.0); ax.set_ylim(0, 1)
ax.set_title("Per-TSS Pol II enrichment", fontsize=10.5, color=TXT, loc="left", pad=8)
ax.set_xlabel("core/flank enrichment", fontsize=9, color=TXT2)
ax.set_ylabel("fraction of TSSs above", fontsize=9, color=TXT2)
ax.annotate("S2  29.8% > 1.5x", (1.6, 0.30), fontsize=9, color=S2, weight="bold")
ax.annotate("embryo  5.6%", (1.6, 0.10), fontsize=9, color=EMB, weight="bold")

fig.tight_layout()
fig.savefig(f"{S}/pol2_signal.png", dpi=150, facecolor="white")
print("peaks:", {k: round(float(v.max()), 3) for k, v in prof.items()})
