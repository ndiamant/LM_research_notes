"""Occupancy targets for the SMF option-B runs from the pilot's MAP group shares (2026-11-27).
Recipe as for Fiber-seq: open, other_long, histone = MAP shares; TF = MAP share / 3, the difference added to open.
Fails (non-zero exit, so the dependent training jobs never start) if the shares look implausible."""
import sys
import pandas as pd
seg = pd.read_csv(sys.argv[1], sep="\t")
share = seg.groupby("state").length.sum() / seg.length.sum()
s = {g: float(share.get(g, 0.0)) for g in ("open", "TF", "other_long", "histone")}
print("pilot MAP shares:", {k: round(v, 4) for k, v in s.items()})
checks = [abs(sum(s.values()) - 1) < 1e-6, 0.05 < s["open"] < 0.9, 0.05 < s["histone"] < 0.95,
          0.0005 < s["TF"] < 0.2, s["other_long"] < 0.5]
if not all(checks):
    sys.exit(f"implausible MAP shares {s}; not writing targets")
tf = s["TF"] / 3
t = dict(OPEN=s["open"] + (s["TF"] - tf), TF=tf, OL=s["other_long"], HIST=s["histone"])
t = {k: round(v, 4) for k, v in t.items()}
t["OPEN"] = round(1 - t["TF"] - t["OL"] - t["HIST"], 4)
print("targets:", t)
open(sys.argv[2], "w").write("".join(f"{k}={v}\n" for k, v in t.items()))
