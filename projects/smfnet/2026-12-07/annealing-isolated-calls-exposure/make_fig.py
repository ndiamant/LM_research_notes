"""Figure for annealing-isolated-calls-exposure.md: paired difference in the isolated accessible
call rate (101) at model-filled sites vs the share of calls the model fills (cosine schedule: cos(pi/2 (1 - t0))), from
$SCRATCH/smfnet_figwig/calibration/nbcal_*_r2000.tsv (neighbour_calibration.py)."""
import numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from PIL import Image
D = "/scratch/users/diamant/smfnet_figwig/calibration"
f = {n: pd.read_csv(f"{D}/nbcal_{n}_r2000.tsv", sep="\t").set_index("region")
     for n in ["runA_e125", "anneal25_e25", "original_e100", "original_e400"]}
T0 = ["0.125", "0.25", "0.5", "0.75", "1.0"]
pairs = [("anneal25_e25", "runA_e125", "anneal25 - run A (25-epoch anneal)", "#E69F00"),
         ("original_e400", "original_e100", "original e400 - e100 (300-epoch anneal)", "#0072B2")]
fig, ax = plt.subplots(figsize=(5.2, 3.2), dpi=130)
ax.axhline(0, color="#888", lw=1)
for a, b, label, col in pairs:
    m, s = [], []
    for t in T0:
        r = (f[a][f"inp{t}_gen_iso0"] - f[b][f"inp{t}_gen_iso0"]) / f[a][f"inp{t}_gen_n"].sum()
        m.append(1000 * r.sum()); s.append(1000 * r.std() * np.sqrt(len(r)))
    ax.errorbar([np.cos(np.pi / 2 * (1 - float(t))) for t in T0], m, yerr=s, color=col, lw=2, marker="o", ms=5, capsize=2, label=label)
ax.set_xlabel("share of each read's calls filled by the model (1 = full generation)")
ax.set_ylabel("isolated accessible calls\n(annealed - not), per 1000 sites")
ax.legend(frameon=False, fontsize=7.5, loc="upper left"); ax.grid(axis="y", color="#eee", lw=0.6)
for s in ("top", "right"): ax.spines[s].set_visible(False)
fig.tight_layout()
out = __file__.rsplit("/", 1)[0] + "/inpainting_isolated_accessible.png"
fig.savefig(out); Image.open(out).convert("RGB").quantize(256).save(out, optimize=True)
print(out)
