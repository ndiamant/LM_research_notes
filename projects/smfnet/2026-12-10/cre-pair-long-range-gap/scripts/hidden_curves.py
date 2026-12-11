"""Epoch curves of the hidden-span runs (w1, w8) vs the e25 flow run: val/loss, train hidden-span losses
(per call on hidden CREs and hidden random spans) and the hidden term's share. Reads every csv*/
metrics.csv of each run (resumed runs keep the pre-resume log in csv_before_resume_*).
Usage: python hidden_curves.py"""

import glob

import pandas as pd

M = "/scratch/users/diamant/smf_models/GM12878_fiberseq_figwig_16kb_flank1024_alphagenome_unet_attn_muon_ema_k9_dilated_recipe85_25ep_b2095"
RUNS = {"flow": f"{M}_flow", "w1": f"{M}_flow_hidden50_w1", "w8": f"{M}_flow_hidden50_w8"}


def epochs(run):
    frames = [pd.read_csv(p) for p in sorted(glob.glob(f"{run}/csv*/**/metrics.csv", recursive=True))]
    t = pd.concat(frames)
    cols = [c for c in ("val/loss", "train/loss_epoch", "train/loss_main_epoch", "train/loss_hidden_epoch",
                        "train/xent_hidden_cre_epoch", "train/xent_hidden_random_epoch") if c in t]
    return t.groupby("epoch")[cols].last()


tabs = {k: epochs(v) for k, v in RUNS.items()}
print("val/loss by epoch (1-based)")
v = pd.DataFrame({k: t["val/loss"] for k, t in tabs.items()})
v.index = v.index + 1
print(v.round(5).to_string())
for k in ("w1", "w8"):
    t = tabs[k].copy()
    t.index = t.index + 1
    t["cre_minus_random"] = t["train/xent_hidden_cre_epoch"] - t["train/xent_hidden_random_epoch"]
    t["hidden_share"] = t["train/loss_hidden_epoch"] * (1 if k == "w1" else 8) / t["train/loss_epoch"]
    print(f"\n{k}: train hidden-span losses per call (CRE, random, difference) and the hidden term's share of the loss")
    print(t[["train/xent_hidden_cre_epoch", "train/xent_hidden_random_epoch", "cre_minus_random", "hidden_share"]]
          .iloc[[0, 1, 2, 4, 9, 14, 19, 24]].round(4).to_string())
