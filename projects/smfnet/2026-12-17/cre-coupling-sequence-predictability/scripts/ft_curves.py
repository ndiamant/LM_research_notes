"""Epoch curves of the partner-only and control fine-tunes of flow e25: val/loss (first 150 val batches),
val CRE/background losses, and for the partner run the train pair losses (per target call, partner
visible vs control with the partner hidden) and the share of reads used.
Usage: python ft_curves.py"""

import glob

import pandas as pd

M = "/scratch/users/diamant/smf_models/GM12878_fiberseq_figwig_16kb_flank1024_alphagenome_unet_attn_muon_ema_k9_dilated_recipe85_25ep_b2095_flow_ft"


def epochs(run):
    frames = [pd.read_csv(p) for p in sorted(glob.glob(f"{run}/csv*/**/metrics.csv", recursive=True))]
    t = pd.concat(frames)
    cols = [c for c in t.columns if c.startswith("val/") and not c.endswith("time") or c.endswith("_epoch")]
    t = t.groupby("epoch")[cols].last()
    t.index = t.index + 1
    return t


tabs = {k: epochs(f"{M}_{k}") for k in ("control", "partner")}
for col in ("val/loss", "val/loss_cre", "val/loss_bg", "train/loss_main_epoch"):
    if all(col in t for t in tabs.values()) or col == "train/loss_main_epoch":
        v = pd.DataFrame({k: t[col] for k, t in tabs.items() if col in t})
        print(col)
        print(v.round(5).to_string(), "\n")
p = tabs["partner"]
p = p[[c for c in ("train/loss_pair_epoch", "train/xent_pair_partner_epoch", "train/xent_pair_none_epoch",
                   "train/pair_read_fraction_epoch") if c in p]].copy()
p["none_minus_partner"] = p["train/xent_pair_none_epoch"] - p["train/xent_pair_partner_epoch"]
print("partner run, train pair terms (per target call)")
print(p.round(4).to_string())
