"""MAP group shares and TF call stats from viterbi segment tables (2026-11-28 SMF v2 check)."""
import sys, pandas as pd
for path in sys.argv[1:]:
    s = pd.read_csv(path, sep="\t")
    share = (s.groupby("state").length.sum() / s.length.sum()).round(4).to_dict()
    tf = s[(s.state == "TF") & s.interior]
    reads = s.groupby(["chrom", "window_id", "read"]).ngroups
    print(path.split("/")[-1], share, f"TF calls per 1000 reads {1000 * (s.state == 'TF').sum() / reads:.1f}, interior TF length median {tf.length.median()}")
