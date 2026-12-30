"""Evaluate Cardioid 8 kb Flow Matching (Exp 10a no-SC or Exp 10b +SC, 25 ep floor85)
on the 338 2-7 kb val pairs (R=512: ODE-32, ODE-64, SDE-64 eta=0.5) and 1,500 lineage peaks."""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import pandas as pd
import torch
from pyfaidx import Fasta

from smf_net.cli import load_model_for_inference
from smf_net.long_range_dna import LongRangeDNAStore

sys.path.insert(0, "/scratch/users/diamant/smfnet_condition/exp8_anneal_span")
from eval_exp8c_selfcond import FASTA_PATH, LR_DIR, sample_native_r512

sys.path.insert(0, "/scratch/users/diamant/smfnet_condition/exp9_8kb_selfcond_scratch")
from eval_exp9_cardioid import eval_1500_peaks

sys.path.insert(0, "/scratch/users/diamant/smfnet_condition/exp7_8kb_pairs50_scratch")
from eval_decoding_ablation import report_arm

WORK = Path("/scratch/users/diamant/smfnet_condition/exp10_flow_matching")
R512_BASE = Path("/scratch/users/diamant/smfnet_condition/exp9_8kb_selfcond_scratch/r512_val338_exp9.tsv")


def print_curve(run_dir: Path, label: str) -> None:
    p = run_dir / "csv/metrics.csv"
    if not p.exists():
        return
    df = pd.read_csv(p)
    cols = [
        c
        for c in (
            "epoch",
            "step",
            "val/loss",
            "val/loss_self_cond",
            "val/loss_cre",
            "val/loss_cre_self_cond",
            "val/loss_uncond",
        )
        if c in df.columns
    ]
    v = df[df["val/loss"].notna()][cols].copy()
    if "val/loss_self_cond" in v.columns:
        v["sc_gain_mn"] = (v["val/loss"] - v["val/loss_self_cond"]) * 1e3
    if "val/loss_cre_self_cond" in v.columns:
        v["cre_sc_mn"] = (v["val/loss_cre"] - v["val/loss_cre_self_cond"]) * 1e3
    print(f"\n=== {label} Val Curve ===", flush=True)
    print(v.to_string(index=False), flush=True)


@torch.no_grad()
def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--tag", required=True, help="e.g. exp10a_flow_nosc or exp10b_flow_sc")
    ap.add_argument("--run-dir", required=True)
    args = ap.parse_args()

    run_dir = Path(args.run_dir)
    ckpt = run_dir / "periodic/epoch24.ckpt"
    tag = args.tag
    out_tsv = WORK / f"r512_val338_{tag}.tsv"

    print_curve(run_dir, tag)
    model = load_model_for_inference(str(ckpt), "cuda")
    fasta = Fasta(FASTA_PATH, as_raw=True, sequence_always_upper=True)
    lr_store = LongRangeDNAStore(LR_DIR, rc_mode="strand")
    sub = pd.read_csv(out_tsv if out_tsv.exists() else R512_BASE, sep="\t").copy()

    print(f"\n================ {tag}: R=512 ON 338 2-7 kb VAL PAIRS ================", flush=True)
    report_arm(sub, "REAL (r_b3_pool)", "r_b3_pool", ("n11", "n10", "n01", "n00"))
    if "exp9_s1_par32_r512" in sub.columns:
        report_arm(
            sub,
            "Exp9 S1 Masked+SC par32",
            "exp9_s1_par32_r512",
            ("exp9_s1_par32_n11", "exp9_s1_par32_n10", "exp9_s1_par32_n01", "exp9_s1_par32_n00"),
        )

    for key, lbl, steps, stoch in [
        ("ode32", f"{tag} ODE-32", 32, 0.0),
        ("ode64", f"{tag} ODE-64", 64, 0.0),
        ("sde64_e05", f"{tag} SDE-64 (eta=0.5)", 64, 0.5),
    ]:
        col = f"{tag}_{key}_r512"
        if col not in sub.columns:
            r, n11, n10, n01, n00, mp, mq, dt = sample_native_r512(
                model, sub, fasta, lr_store, steps=steps, remask=stoch, R=512
            )
            add = {
                f"{tag}_{key}_r512": r,
                f"{tag}_{key}_n11": n11,
                f"{tag}_{key}_n10": n10,
                f"{tag}_{key}_n01": n01,
                f"{tag}_{key}_n00": n00,
                f"{tag}_{key}_mp": mp,
                f"{tag}_{key}_mq": mq,
            }
            sub = pd.concat([sub, pd.DataFrame(add)], axis=1)
            sub.to_csv(out_tsv, sep="\t", index=False)
            print(f"  [{lbl} done in {dt:.1f}s]", flush=True)
        report_arm(
            sub,
            lbl,
            col,
            (f"{tag}_{key}_n11", f"{tag}_{key}_n10", f"{tag}_{key}_n01", f"{tag}_{key}_n00"),
            ref_col="exp9_s1_par32_r512" if "exp9_s1_par32_r512" in sub.columns else None,
            mp=sub[f"{tag}_{key}_mp"].to_numpy(),
            mq=sub[f"{tag}_{key}_mq"].to_numpy(),
        )

    eval_1500_peaks(model, tag, fasta, lr_store)


if __name__ == "__main__":
    main()
