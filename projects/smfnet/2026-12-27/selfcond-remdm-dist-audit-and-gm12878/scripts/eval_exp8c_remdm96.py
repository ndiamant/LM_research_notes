"""Evaluate Exp 8c (self-conditioning) with ReMDM-96 (r=0.6) at R=512 on the 338 2-7 kb val pairs."""

from __future__ import annotations

import sys
from pathlib import Path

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
    if "exp8c_remask96_r512" not in sub.columns:
        model = load_model_for_inference(CKPT, "cuda")
        fasta = Fasta(FASTA_PATH, as_raw=True, sequence_always_upper=True)
        lr_store = LongRangeDNAStore(LR_DIR, rc_mode="strand")
        r, n11, n10, n01, n00, mp, mq, dt = sample_native_r512(
            model, sub, fasta, lr_store, steps=96, remask=0.6, R=512
        )
        add = {
            "exp8c_remask96_r512": r,
            "exp8c_remask96_n11": n11,
            "exp8c_remask96_n10": n10,
            "exp8c_remask96_n01": n01,
            "exp8c_remask96_n00": n00,
            "exp8c_remask96_mp": mp,
            "exp8c_remask96_mq": mq,
        }
        sub = pd.concat([sub, pd.DataFrame(add)], axis=1)
        sub.to_csv(R512_8C, sep="\t", index=False)
        print(f"  [Exp8c ReMDM-96 r=0.6 done in {dt:.1f}s]", flush=True)

    print("\n================ Exp8c ReMDM-96 (R=512 ON 338 2-7 kb VAL PAIRS) ================", flush=True)
    report_arm(sub, "REAL (r_b3_pool)", "r_b3_pool", ("n11", "n10", "n01", "n00"))
    report_arm(sub, "Exp8b par 32", "exp8b_par32_r512", ("exp8b_par32_n11", "exp8b_par32_n10", "exp8b_par32_n01", "exp8b_par32_n00"))
    report_arm(sub, "Exp8b ReMDM-48 r=0.4", "exp8b_remask48_r512", ("exp8b_remask48_n11", "exp8b_remask48_n10", "exp8b_remask48_n01", "exp8b_remask48_n00"))
    report_arm(sub, "Exp8b ReMDM-64 r=0.6", "exp8b_remask64_r512", ("exp8b_remask64_n11", "exp8b_remask64_n10", "exp8b_remask64_n01", "exp8b_remask64_n00"))
    report_arm(sub, "Exp8c par 32", "exp8c_par32_r512", ("exp8c_par32_n11", "exp8c_par32_n10", "exp8c_par32_n01", "exp8c_par32_n00"), ref_col="exp8b_par32_r512")
    report_arm(sub, "Exp8c ReMDM-48 r=0.4", "exp8c_remask48_r512", ("exp8c_remask48_n11", "exp8c_remask48_n10", "exp8c_remask48_n01", "exp8c_remask48_n00"), ref_col="exp8b_remask48_r512")
    report_arm(sub, "Exp8c ReMDM-64 r=0.6", "exp8c_remask64_r512", ("exp8c_remask64_n11", "exp8c_remask64_n10", "exp8c_remask64_n01", "exp8c_remask64_n00"), ref_col="exp8b_remask64_r512")
    report_arm(
        sub,
        "Exp8c ReMDM-96 r=0.6",
        "exp8c_remask96_r512",
        ("exp8c_remask96_n11", "exp8c_remask96_n10", "exp8c_remask96_n01", "exp8c_remask96_n00"),
        ref_col="exp8c_remask64_r512",
        mp=sub["exp8c_remask96_mp"].to_numpy(),
        mq=sub["exp8c_remask96_mq"].to_numpy(),
    )


if __name__ == "__main__":
    main()
