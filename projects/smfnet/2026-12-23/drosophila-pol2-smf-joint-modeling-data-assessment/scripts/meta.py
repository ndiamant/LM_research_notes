import os
import numpy as np, collections, sys
S = os.environ.get("SMFNET_SCRATCH", ".")

centers = collections.defaultdict(list)
for line in open(f"{S}/top5_regions.txt"):
    _, c, m = line.split("\t")
    centers[c].append(int(m))
for c in centers:
    centers[c] = np.array(sorted(centers[c]))

BIN, HALF = 100, 2000
nb = 2 * HALF // BIN

for mod in ("POL2", "SMF"):
    cov = np.zeros(nb); met = np.zeros(nb); nsite = np.zeros(nb)
    for line in open(f"{S}/{mod}_top5_raw.bed"):
        f = line.split("\t")
        c = f[0]
        arr = centers.get(c)
        if arr is None: continue
        p = int(f[1])
        i = np.searchsorted(arr, p)
        best = None
        for j in (i-1, i):
            if 0 <= j < len(arr):
                d = p - arr[j]
                if best is None or abs(d) < abs(best): best = d
        if best is None or not (-HALF <= best < HALF): continue
        b = (best + HALF) // BIN
        cov[b] += float(f[3]); met[b] += float(f[4]); nsite[b] += 1
    rate = np.divide(met, cov, out=np.zeros(nb), where=cov > 0)
    flank = np.concatenate([rate[:5], rate[-5:]])
    bg = flank[flank > 0].mean()
    print(f"\n=== {mod} metaprofile around top-5% Pol2 CAGE TSSs (100bp bins, +/-2kb) ===")
    print(f"flank(+/-1.5-2kb) mean rate = {bg:.5f}   peak = {rate.max():.5f}  "
          f"peak/flank = {rate.max()/bg:.2f}x   at offset {(rate.argmax()*BIN)-HALF:+d} bp")
    for b in range(nb):
        off = b*BIN - HALF
        if off % 200: continue
        bar = "#" * int(round(60 * rate[b] / max(rate.max(), 1e-9)))
        print(f"  {off:+6d} {rate[b]:.5f} n={int(nsite[b]):6d} {bar}")
