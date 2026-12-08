"""Summarise neighbour_calibration.py outputs: nbcal_*_r{N}.tsv -> printed tables.
Part 1: per neighbour class and noise bin, mean predicted P(accessible) - real rate (pooled ratio of
sums), +/- SE over regions (delta method via per-region residual sums), and log loss per site.
Part 2: per start level t, generated - real rate at filled sites (isolated accessible, isolated
occupied, switch, accessible), pooled, +/- SE over regions."""
import glob, sys
import numpy as np, pandas as pd
N = sys.argv[1] if len(sys.argv) > 1 else "2000"
D = "/scratch/users/diamant/smfnet_figwig/calibration"
order = ["runA_e125", "anneal25_e25", "original_e100", "original_e400", "recipe_e100"]
frames = {f.split("nbcal_")[1].rsplit(f"_r{N}", 1)[0]: pd.read_csv(f, sep="\t")
          for f in glob.glob(f"{D}/nbcal_*_r{N}.tsv")}
names = [n for n in order if n in frames] + [n for n in frames if n not in order]

def ratio_diff(df, num, ref, den):
    """sum(num - ref) / sum(den), with SE over regions."""
    n = df[den].sum()
    r = (df[num] - df[ref]) / n
    return r.sum(), r.std() * np.sqrt(len(df))

cls = ["11", "00", "mixed"]
tbins = sorted({c.split("_t")[1].split("_")[0] for c in frames[names[0]].columns if c.startswith("cal_")})
print("=== Part 1: real context. P(accessible) predicted - real, x1000 (+/- SE); [real rate]; log loss")
for c in cls:
    print(f"-- neighbours {c}")
    for tb in tbins:
        k = f"cal_{c}_t{tb}"
        line = f"  t {tb}-  "
        for n in names:
            df = frames[n]
            d, se = ratio_diff(df, k + "_p", k + "_y", k + "_n")
            line += f"{n} {1000 * d:+6.2f}±{1000 * se:4.2f} [{df[k + '_y'].sum() / df[k + '_n'].sum():.4f}] ll {df[k + '_ll'].sum() / df[k + '_n'].sum():.4f}   "
        print(line)
starts = sorted({c.split("_")[0][3:] for c in frames[names[0]].columns if c.startswith("inp")}, key=float)
print("=== Part 2: inpainting. generated - real at filled sites, x1000 (+/- SE); [real rate]")
for stat in ("iso0", "iso1", "switch", "acc"):
    print(f"-- {stat}")
    for t0 in starts:
        line = f"  t0 {t0:5s} "
        for n in names:
            df = frames[n]
            d, se = ratio_diff(df, f"inp{t0}_gen_{stat}", f"inp{t0}_real_{stat}", f"inp{t0}_gen_n")
            line += f"{n} {1000 * d:+6.2f}±{1000 * se:4.2f} [{df[f'inp{t0}_real_{stat}'].sum() / df[f'inp{t0}_real_n'].sum():.4f}]   "
        print(line)
