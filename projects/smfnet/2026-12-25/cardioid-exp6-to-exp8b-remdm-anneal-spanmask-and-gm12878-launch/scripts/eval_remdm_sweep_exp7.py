"""Stage 1: Quick ReMDM schedule sweep on Exp 7 ep24 (338 held-out 2-7 kb val pairs, R=512).
Tests remask=0.6 at 64 and 96 steps vs already-computed par 32 (r=0) and ReMDM-48 (r=0.4).
"""

from __future__ import annotations

import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
import torch
from pyfaidx import Fasta

from smf_net.cli import load_model_for_inference
from smf_net.data import dna_str_to_tensor, dna_tensor_to_one_hot, get_valid_mask
from smf_net.diffusion_schedule import MASK_TOKEN
from smf_net.long_range_dna import LongRangeDNAStore

sys.path.insert(0, "/scratch/users/diamant/smfnet_condition/exp7_8kb_pairs50_scratch")
from eval_decoding_ablation import (
    CKPT_EXP7,
    CORE_HW,
    DNA_FLANK,
    FASTA_PATH,
    LR_DIR,
    MODEL_INPUT_LEN,
    OPEN_THR_B0,
    SMF_WIDTH,
    _run_diffusion_stage,
    report_arm,
)

IN_TSV = Path("/scratch/users/diamant/smfnet_condition/exp7_8kb_pairs50_scratch/decoding_ablation_r512_val338.tsv")
OUT_DIR = Path("/scratch/users/diamant/smfnet_condition/exp8_anneal_span")
OUT_DIR.mkdir(parents=True, exist_ok=True)


@torch.no_grad()
def eval_remdm_config(model, sub: pd.DataFrame, fasta: Fasta, lr_store: LongRangeDNAStore, steps: int, remask: float, R: int = 512):
    t0 = time.time()
    B = 8
    n = len(sub)
    r_arr = np.full(n, np.nan, dtype=np.float64)
    n11 = np.zeros(n, dtype=np.int64)
    n10 = np.zeros(n, dtype=np.int64)
    n01 = np.zeros(n, dtype=np.int64)
    n00 = np.zeros(n, dtype=np.int64)
    mp_arr = np.full(n, np.nan, dtype=np.float64)
    mq_arr = np.full(n, np.nan, dtype=np.float64)

    for s0 in range(0, n, B):
        s1 = min(s0 + B, n)
        chunk = sub.iloc[s0:s1]
        dna_list, lr_list, at_list, p_sl, q_sl = [], [], [], [], []
        for row in chunk.itertuples(index=False):
            ws, we = int(row.win_start), int(row.win_end)
            smf_lo = ws + DNA_FLANK
            seq = str(fasta[row.chrom][ws:we])
            dna_list.append(dna_str_to_tensor(seq))
            lr_list.append(lr_store.slice_window(row.chrom, ws, MODEL_INPUT_LEN, reverse_complement=False))
            sb = np.frombuffer(seq[DNA_FLANK : DNA_FLANK + SMF_WIDTH].encode(), dtype=np.uint8)
            at_list.append((sb == ord("A")) | (sb == ord("T")))
            p_sl.append((int(row.p) - CORE_HW - smf_lo, int(row.p) + CORE_HW - smf_lo))
            q_sl.append((int(row.q) - CORE_HW - smf_lo, int(row.q) + CORE_HW - smf_lo))

        dna_b = torch.stack(dna_list, dim=0)
        lr_b = torch.stack(lr_list, dim=0)
        bsz, L = dna_b.shape
        smf_L = L - 2 * model.cfg.cnn_config.dna_flank
        one_hot_dna = dna_tensor_to_one_hot(dna_b).to(device=model.device, dtype=model.dtype)
        valid_base = model._center_crop_smf(get_valid_mask(dna_b, model.cfg.assay_type), L)
        with torch.autocast("cuda", dtype=torch.bfloat16):
            dna_embed = model.model.dna_encoder(
                one_hot_dna, long_range_dna=lr_b.to(device=model.device, dtype=model.dtype)
            )

        parts = []
        for c in range(R // 128):
            gen = torch.Generator(device="cuda").manual_seed(77000 + s0 * 10 + c)
            valid_mask = valid_base.unsqueeze(1).expand(-1, 128, -1).to(model.device)
            condition = model._sampling_condition(None, bsz, 128, 1.0)
            efficiency = torch.zeros((bsz, 128), dtype=torch.float32, device=model.device)
            x_t = torch.full((bsz, 128, smf_L), MASK_TOKEN, device=model.device, dtype=torch.long)
            x_t = _run_diffusion_stage(
                model, x_t, one_hot_dna, dna_embed, efficiency, condition, valid_mask, steps, generator=gen, remask=remask
            )
            x_t = torch.where(x_t == MASK_TOKEN, -1, x_t)
            parts.append(x_t.cpu().numpy())
        out = np.concatenate(parts, axis=1)

        for j in range(s1 - s0):
            acc = np.where(out[j] == -1, -1, 1 - out[j])
            at = at_list[j]
            p0, p1 = p_sl[j]
            q0, q1 = q_sl[j]
            vp = (acc[:, p0:p1] != -1) & at[None, p0:p1]
            vq = (acc[:, q0:q1] != -1) & at[None, q0:q1]
            npc, nqc = vp.sum(1), vq.sum(1)
            ok = (npc >= 10) & (nqc >= 10)
            if ok.sum() < 40:
                continue
            yp = ((acc[:, p0:p1] == 1) & vp).sum(1)[ok] / npc[ok]
            yq = ((acc[:, q0:q1] == 1) & vq).sum(1)[ok] / nqc[ok]
            mp_arr[s0 + j] = float(yp.mean())
            mq_arr[s0 + j] = float(yq.mean())
            if yp.std() > 1e-9 and yq.std() > 1e-9:
                r_arr[s0 + j] = float(np.corrcoef(yp, yq)[0, 1])
            op, oq = yp > OPEN_THR_B0, yq > OPEN_THR_B0
            n11[s0 + j] = int((op & oq).sum())
            n10[s0 + j] = int((op & (~oq)).sum())
            n01[s0 + j] = int(((~op) & oq).sum())
            n00[s0 + j] = int(((~op) & (~oq)).sum())

    return r_arr, n11, n10, n01, n00, mp_arr, mq_arr, time.time() - t0


def main() -> None:
    sub = pd.read_csv(IN_TSV, sep="\t").copy()
    fasta = Fasta(FASTA_PATH, as_raw=True, sequence_always_upper=True)
    lr_store = LongRangeDNAStore(LR_DIR, rc_mode="strand")

    print("================ STAGE 1: EXP 7 ReMDM SCHEDULE SWEEP (338 VAL PAIRS, R=512) ================", flush=True)
    report_arm(sub, "REAL (r_b3_pool)", "r_b3_pool", ("n11", "n10", "n01", "n00"))
    report_arm(sub, "Exp7 par 32 (r=0.0)", "exp7_r512", ("exp7_n11_512", "exp7_n10_512", "exp7_n01_512", "exp7_n00_512"))
    report_arm(sub, "Exp7 ReMDM-48 (r=0.4)", "exp7_remask48_r512", ("exp7_remask48_n11", "exp7_remask48_n10", "exp7_remask48_n01", "exp7_remask48_n00"), ref_col="exp7_r512")

    m7 = load_model_for_inference(CKPT_EXP7, "cuda")
    for steps, remask, key, lbl in [
        (64, 0.6, "remask64_r06", "Exp7 ReMDM-64 (r=0.6)"),
        (96, 0.6, "remask96_r06", "Exp7 ReMDM-96 (r=0.6)"),
    ]:
        r, n11, n10, n01, n00, mp, mq, dt = eval_remdm_config(m7, sub, fasta, lr_store, steps=steps, remask=remask, R=512)
        new_cols = {
            f"exp7_{key}_r512": r,
            f"exp7_{key}_n11": n11,
            f"exp7_{key}_n10": n10,
            f"exp7_{key}_n01": n01,
            f"exp7_{key}_n00": n00,
            f"exp7_{key}_mp": mp,
            f"exp7_{key}_mq": mq,
        }
        sub = pd.concat([sub, pd.DataFrame(new_cols)], axis=1)
        sub.to_csv(OUT_DIR / "remdm_sweep_exp7_r512_val338.tsv", sep="\t", index=False)
        print(f"  [{lbl} done in {dt:.1f}s]", flush=True)
        report_arm(
            sub,
            lbl,
            f"exp7_{key}_r512",
            (f"exp7_{key}_n11", f"exp7_{key}_n10", f"exp7_{key}_n01", f"exp7_{key}_n00"),
            ref_col="exp7_r512",
            mp=mp,
            mq=mq,
        )


if __name__ == "__main__":
    main()
