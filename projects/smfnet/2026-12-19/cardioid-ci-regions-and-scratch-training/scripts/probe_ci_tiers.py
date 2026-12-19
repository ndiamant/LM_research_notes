from pathlib import Path

import numpy as np
from pyfaidx import Fasta
from smf_net.figwig_data import MoleculeLanes

files = sorted(Path("/scratch/users/diamant/cardioid_peaks/peaks").glob("Ci_*_peaks_bpnet.narrowPeak"))
print(f"Found {len(files)} Ci_* files")


def load_summits(path, chrom="chr20"):
    vals = []
    with open(path, "rb") as fh:
        for line in fh:
            if not line.startswith(chrom.encode() + b"\t"):
                continue
            f = line.split(b"\t")
            if len(f) < 10:
                continue
            try:
                s, e, off = int(f[1]), int(f[2]), int(f[9])
            except ValueError:
                continue
            if e - s != 1000:
                continue
            vals.append(s + off)
    return np.sort(np.array(vals, dtype=np.int64))


sets = [load_summits(f, "chr20") for f in files]
pooled_pos = np.concatenate(sets)
pooled_sid = np.concatenate([np.full(len(s), i, dtype=np.int16) for i, s in enumerate(sets)])
order = np.argsort(pooled_pos, kind="stable")
pooled_pos, pooled_sid = pooled_pos[order], pooled_sid[order]

breaks = np.flatnonzero(np.diff(pooled_pos) > 250) + 1
groups = np.split(pooled_pos, breaks)
g_sids = np.split(pooled_sid, breaks)
spans = np.array([g[-1] - g[0] for g in groups])
n_sets = np.array([len(np.unique(s)) for s in g_sids])
centres = np.array([int(np.median(g)) for g in groups])
print(
    f"chr20 Ci-only single-linkage (250bp): {len(groups)} groups, "
    f"max span={spans.max()} bp, >500bp: {(spans > 500).sum()} ({(spans > 500).mean():.1%}), "
    f">1000bp: {(spans > 1000).sum()}"
)
for thr in [1, 2, 3, 4, 5, 6, 8, 10, 14, 20]:
    print(f"  n_sets >= {thr:2d}: {(n_sets >= thr).sum():6d} (chr20), est genome-wide ~{int((n_sets >= thr).sum() * 48):7d}")

lanes = MoleculeLanes(Path("/scratch/users/diamant/fiberseq/002_3/figwig/chr20.fw"))
seq = str(Fasta("/scratch/groups/btrippe/ndiamant/reference/hg38.fa", as_raw=True)["chr20"][:]).upper()
rng = np.random.default_rng(0)
tiers = [(1, 1), (2, 2), (3, 4), (5, 7), (8, 11), (12, 17), (18, 23), (24, 28)]
print("\nchr20 Ci-only (28 sets) — CONTIGUOUS +/-150bp flank null (+2000bp) vs core:")
print(f"{'tier':>7} {'n_chr20':>7} {'core_mean':>9} {'flk_mean':>9} {'excess':>7} | {'core>0.5':>8} {'contig_flk>0.5':>14} {'ratio':>6} {'open/reg':>8}")
for lo_t, hi_t in tiers:
    idx = np.flatnonzero((n_sets >= lo_t) & (n_sets <= hi_t))
    sub = rng.choice(idx, 2000, replace=False) if len(idx) > 2000 else idx
    c_fracs, f_fracs = [], []
    for s_pos in centres[sub]:
        lo, hi = s_pos - 2500, s_pos + 2500
        if lo < 0 or hi > lanes.chrom_length:
            continue
        w = np.frombuffer(seq[lo:hi].encode(), dtype=np.uint8)
        at = (w == ord("A")) | (w == ord("T"))
        off = np.arange(lo, hi) - s_pos
        core_sites = np.flatnonzero(at & (np.abs(off) <= 150))
        flk_sites = np.flatnonzero(at & (off >= 1850) & (off <= 2150))
        mols = lanes.overlapping(s_pos - 150, s_pos + 2150, 2300)
        if len(mols) < 5 or len(core_sites) < 20 or len(flk_sites) < 20:
            continue
        calls = lanes.calls(mols, lo, hi - lo).numpy()
        calls = np.where(calls == -1, -1, 1 - calls)
        c = calls[:, core_sites]
        co = (c != -1).sum(1)
        f = calls[:, flk_sites]
        fo = (f != -1).sum(1)
        ok = (co >= 20) & (fo >= 20)
        if ok.sum() < 5:
            continue
        c_fracs.append((c == 1).sum(1)[ok] / co[ok])
        f_fracs.append((f == 1).sum(1)[ok] / fo[ok])
    cf = np.concatenate(c_fracs)
    ff = np.concatenate(f_fracs)
    c50, f50 = (cf > 0.5).mean(), (ff > 0.5).mean()
    print(f"{lo_t:2d}-{hi_t:<2d}   {len(idx):7d} {cf.mean():9.4f} {ff.mean():9.4f} {cf.mean() - ff.mean():+7.4f} | {c50:7.2%} {f50:13.2%} {c50 / max(f50, 1e-9):6.2f}x {c50 * 50:8.1f}")
