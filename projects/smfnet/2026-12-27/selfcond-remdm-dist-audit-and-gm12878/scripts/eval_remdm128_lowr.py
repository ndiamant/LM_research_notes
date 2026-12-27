"""Evaluate Cardioid Exp 8c at (128 steps, r=0.15) and (128 steps, r=0.25) on 338 2-7 kb val pairs (R=512)
to test whether smaller per-step remask x more steps preserves clean local RL0/RL1 W1 & CovAll
while achieving strong long-range CRE pair coupling."""

from __future__ import annotations

import sys

import pandas as pd
import torch
from pyfaidx import Fasta

from smf_net.cli import load_model_for_inference
from smf_net.long_range_dna import LongRangeDNAStore

sys.path.insert(0, "/scratch/users/diamant/smfnet_condition/exp8_anneal_span")
from eval_exp8c_selfcond import CKPT, FASTA_PATH, LR_DIR, OUT_DIR, sample_native_r512

sys.path.insert(0, "/scratch/users/diamant/smfnet_condition/exp7_8kb_pairs50_scratch")
from eval_decoding_ablation import report_arm

R512_8C = OUT_DIR / "r512_val338_exp8c.tsv"


@torch.no_grad()
def main() -> None:
    sub = pd.read_csv(R512_8C, sep="\t").copy()
    model = load_model_for_inference(CKPT, "cuda")
    fasta = Fasta(FASTA_PATH, as_raw=True, sequence_always_upper=True)
    lr_store = LongRangeDNAStore(LR_DIR, rc_mode="strand")

    print("\n================ Exp8c 128-STEP LOW-REMASK ON 338 2-7 kb VAL PAIRS (R=512) ================", flush=True)
    report_arm(sub, "REAL (r_b3_pool)", "r_b3_pool", ("n11", "n10", "n01", "n00"))
    report_arm(sub, "Exp8c par 32", "exp8c_par32_r512", ("exp8c_par32_n11", "exp8c_par32_n10", "exp8c_par32_n01", "exp8c_par32_n00"))
    report_arm(sub, "Exp8c ReMDM-64 r=0.6", "exp8c_remask64_r512", ("exp8c_remask64_n11", "exp8c_remask64_n10", "exp8c_remask64_n01", "exp8c_remask64_n00"))

    for key, lbl, steps, remask in [
        ("r015_128", "Exp8c ReMDM-128 r=0.15", 128, 0.15),
        ("r025_128", "Exp8c ReMDM-128 r=0.25", 128, 0.25),
    ]:
        col = f"exp8c_{key}_r512"
        if col not in sub.columns:
            r, n11, n10, n01, n00, mp, mq, dt = sample_native_r512(
                model, sub, fasta, lr_store, steps=steps, remask=remask, R=512
            )
            add = {
                f"exp8c_{key}_r512": r,
                f"exp8c_{key}_n11": n11,
                f"exp8c_{key}_n10": n10,
                f"exp8c_{key}_n01": n01,
                f"exp8c_{key}_n00": n00,
                f"exp8c_{key}_mp": mp,
                f"exp8c_{key}_mq": mq,
            }
            sub = pd.concat([sub, pd.DataFrame(add)], axis=1)
            sub.to_csv(R512_8C, sep="\t", index=False)
            print(f"  [{lbl} done in {dt:.1f}s]", flush=True)
        report_arm(
            sub, lbl, f"exp8c_{key}_r512",
            (f"exp8c_{key}_n11", f"exp8c_{key}_n10", f"exp8c_{key}_n01", f"exp8c_{key}_n00"),
            ref_col="exp8c_remask64_r512",
            mp=sub[f"exp8c_{key}_mp"].to_numpy(),
            mq=sub[f"exp8c_{key}_mq"].to_numpy(),
        )


if __name__ == "__main__":
    main()
