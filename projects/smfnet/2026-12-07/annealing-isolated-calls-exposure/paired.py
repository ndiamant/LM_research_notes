"""Paired checkpoint differences (same regions; part 1 uses identical masks): anneal25 - run A,
original e400 - e100. Part 1 pooled over noise bins t < 0.6; x1000, +/- SE over regions."""
import numpy as np, pandas as pd
D = "/scratch/users/diamant/smfnet_figwig/calibration"
f = {n: pd.read_csv(f"{D}/nbcal_{n}_r2000.tsv", sep="\t").set_index("region") for n in
     ["runA_e125", "anneal25_e25", "original_e100", "original_e400"]}
pairs = [("anneal25_e25", "runA_e125"), ("original_e400", "original_e100")]
def pd_(a, b, num, den):
    n = a[den].sum(); r = (a[num] - b[num]) / n
    return 1000 * r.sum(), 1000 * r.std() * np.sqrt(len(r))
print("Part 1, predicted P(accessible) difference at masked sites, t < 0.6")
for c in ["11", "00", "mixed"]:
    line = f"  neighbours {c:6s}"
    for a, b in pairs:
        A, B = f[a].copy(), f[b].copy()
        for X in (A, B):
            X["p"] = sum(X[f"cal_{c}_t{t}_p"] for t in ("0.0", "0.2", "0.4"))
            X["n"] = sum(X[f"cal_{c}_t{t}_n"] for t in ("0.0", "0.2", "0.4"))
            X["ll"] = sum(X[f"cal_{c}_t{t}_ll"] for t in ("0.0", "0.2", "0.4"))
        d, se = pd_(A, B, "p", "n"); dl, sel = pd_(A, B, "ll", "n")
        line += f"   {a} - {b}: P {d:+.2f}±{se:.2f}, log loss {dl:+.2f}±{sel:.2f}"
    print(line)
print("Part 2, isolated accessible (101) and accessible fraction at filled sites, generated difference")
for stat in ("iso0", "iso1", "switch", "acc"):
    for t0 in ("0.125", "0.25", "0.5", "0.75", "1.0"):
        line = f"  {stat:6s} t0 {t0:5s}"
        for a, b in pairs:
            d, se = pd_(f[a], f[b], f"inp{t0}_gen_{stat}", f"inp{t0}_gen_n")
            line += f"   {a} - {b}: {d:+.2f}±{se:.2f}"
        print(line)
