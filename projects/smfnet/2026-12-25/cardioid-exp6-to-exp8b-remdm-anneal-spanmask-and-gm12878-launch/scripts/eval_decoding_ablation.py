"""Inference-time decoding ablation on 338 held-out 2-7 kb val pairs (169 Same J>=0.5, 169 Disj J=0), R=512:
Tests whether long-range under-coupling in sampled reads is caused by parallel tau-leap decoding
(simultaneous independent commitment of CRE A and CRE B) vs the learned joint distribution P(B | A).

Arms (compared against already-computed 32-step parallel remask=0.0 baseline):
  1. All\\B -> B (32+16 steps): Stage 1 samples entire 8 kb EXCEPT a 1,000 bp exclusion zone around
     CRE B (q +- 500 bp, zero local nucleosome leakage); Stage 2 samples B conditioned on fully revealed A + context.
  2. ReMDM-48 (48 steps, remask=0.4): Label-free, 100% in-distribution iterative re-masking/revision.
  3. Half-Seq (24+24 steps): Label-free 2-block autoregressive P(left 4 kb) * P(right 4 kb | left 4 kb).

Evaluates Exp 6b (all 3 arms) and Exp 7 (All\\B -> B and ReMDM-48), plus marginal openness calibration check.
"""

from __future__ import annotations

import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
import torch
from pyfaidx import Fasta
from scipy import stats

from smf_net.cli import load_model_for_inference
from smf_net.data import dna_str_to_tensor, dna_tensor_to_one_hot, get_valid_mask
from smf_net.diffusion_schedule import MASK_TOKEN
from smf_net.long_range_dna import LongRangeDNAStore

sys.path.insert(0, "/scratch/users/diamant/smfnet_condition/exp5_pairs_ft")
from summarize_exp5 import paired_boot_diff

M = Path("/scratch/users/diamant/smf_models")
CKPT_EXP6B = str(M / "cardioid_002_cond_8kb_exp6b_ft_pairs50/periodic/epoch3.ckpt")
CKPT_EXP7 = str(
    M
    / "cardioid_002_cond_fiberseq_figwig_8kb_alphagenome_1mb_bm_minrate02_pairs50_j1536_unet_attn_muon_ema_k9_dilated_scratch_floor85_25ep/periodic/epoch24.ckpt"
)
R512_IN = Path("/scratch/users/diamant/smfnet_condition/exp7_8kb_pairs50_scratch/confirm_r512_val_338_with_exp7.tsv")
OUT_DIR = Path("/scratch/users/diamant/smfnet_condition/exp7_8kb_pairs50_scratch")
FASTA_PATH = "/scratch/groups/btrippe/ndiamant/reference/hg38.fa"
LR_DIR = "/scratch/users/diamant/alphagenome_1mb_hg38_bf16"

SMF_WIDTH = 8192
DNA_FLANK = 512
MODEL_INPUT_LEN = SMF_WIDTH + 2 * DNA_FLANK
CORE_HW = 150
B_EXCL_HW = 500  # 1,000 bp around CRE B so zero local flanking nucleosomes leak B in Stage 1
OPEN_THR_B0 = 0.35


@torch.no_grad()
def _run_diffusion_stage(
    model,
    x_t: torch.Tensor,
    one_hot_dna: torch.Tensor,
    dna_embed: torch.Tensor,
    efficiency: torch.Tensor,
    condition: torch.Tensor | None,
    stage_valid_mask: torch.Tensor,
    sample_steps: int,
    generator: torch.Generator,
    remask: float = 0.0,
) -> torch.Tensor:
    for step_idx in range(sample_steps):
        x_t_onehot = model._encode_smf_tokens(x_t)
        with torch.autocast("cuda", dtype=torch.bfloat16):
            logits = model._predict(
                x_t_onehot, one_hot_dna, efficiency, dna_embed=dna_embed, condition=condition
            )
        x_t = model.tau_leap_sample_step(
            step_idx,
            valid_mask=stage_valid_mask,
            x_t=x_t,
            model_logits=logits,
            sample_steps=sample_steps,
            generator=generator,
            remask=remask,
        )
    return x_t


@torch.no_grad()
def sample_chunk_mode(
    model,
    dna_b: torch.Tensor,
    lr_b: torch.Tensor,
    q_centers: list[int],
    reads_per_chunk: int,
    mode: str,
    generator: torch.Generator,
) -> np.ndarray:
    bsz, L = dna_b.shape
    smf_L = L - 2 * model.cfg.cnn_config.dna_flank
    one_hot_dna = dna_tensor_to_one_hot(dna_b).to(device=model.device, dtype=model.dtype)
    valid_base = model._center_crop_smf(get_valid_mask(dna_b, model.cfg.assay_type), L)
    valid_mask = valid_base.unsqueeze(1).expand(-1, reads_per_chunk, -1).to(model.device)
    condition = model._sampling_condition(None, bsz, reads_per_chunk, 1.0)
    efficiency = torch.zeros((bsz, reads_per_chunk), dtype=torch.float32, device=model.device)

    with torch.autocast("cuda", dtype=torch.bfloat16):
        dna_embed = model.model.dna_encoder(
            one_hot_dna, long_range_dna=lr_b.to(device=model.device, dtype=model.dtype)
        )

    x_t = torch.full((bsz, reads_per_chunk, smf_L), MASK_TOKEN, device=model.device, dtype=torch.long)

    if mode == "remask48":
        x_t = _run_diffusion_stage(
            model, x_t, one_hot_dna, dna_embed, efficiency, condition, valid_mask, 48, generator, remask=0.4
        )
    elif mode == "half_seq":
        left_m = torch.zeros((bsz, 1, smf_L), dtype=torch.bool, device=model.device)
        left_m[:, :, : smf_L // 2] = True
        x_t = _run_diffusion_stage(
            model, x_t, one_hot_dna, dna_embed, efficiency, condition, valid_mask & left_m, 24, generator, remask=0.0
        )
        x_t = _run_diffusion_stage(
            model, x_t, one_hot_dna, dna_embed, efficiency, condition, valid_mask & (~left_m), 24, generator, remask=0.0
        )
    elif mode == "all_minus_b":
        b_zone = torch.zeros((bsz, 1, smf_L), dtype=torch.bool, device=model.device)
        for j, qc in enumerate(q_centers):
            lo = max(0, qc - B_EXCL_HW)
            hi = min(smf_L, qc + B_EXCL_HW)
            b_zone[j, :, lo:hi] = True
        x_t = _run_diffusion_stage(
            model, x_t, one_hot_dna, dna_embed, efficiency, condition, valid_mask & (~b_zone), 32, generator, remask=0.0
        )
        x_t = _run_diffusion_stage(
            model, x_t, one_hot_dna, dna_embed, efficiency, condition, valid_mask & b_zone, 16, generator, remask=0.0
        )
    else:
        raise ValueError(f"Unknown mode: {mode}")

    x_t = torch.where(x_t == MASK_TOKEN, -1, x_t)
    return x_t.cpu().numpy()


@torch.no_grad()
def eval_mode_r512(model, sub: pd.DataFrame, fasta: Fasta, lr_store: LongRangeDNAStore, mode: str, R: int = 512):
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
        dna_list, lr_list, at_list, p_sl, q_sl, q_centers = [], [], [], [], [], []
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
            q_centers.append(int(row.q) - smf_lo)

        dna_b = torch.stack(dna_list, dim=0)
        lr_b = torch.stack(lr_list, dim=0)
        parts = []
        for c in range(R // 128):
            gen = torch.Generator(device="cuda").manual_seed(77000 + s0 * 10 + c)
            parts.append(sample_chunk_mode(model, dna_b, lr_b, q_centers, 128, mode, gen))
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


def report_arm(sub: pd.DataFrame, lbl: str, col: str, or_cols: tuple[str, str, str, str], ref_col: str | None = None, mp=None, mq=None) -> None:
    s_same = sub[sub["jaccard"] >= 0.50]
    s_disj = sub[sub["jaccard"] == 0]
    def or_of(g):
        a, b, c, d = or_cols
        return (g[a].sum() * g[d].sum()) / max(g[b].sum() * g[c].sum(), 1)

    vs = s_same[col].dropna()
    vd = s_disj[col].dropna()
    gap = vs.mean() - vd.mean()
    pv = stats.ttest_ind(vs, vd, equal_var=False).pvalue
    sp = stats.spearmanr(sub[col], sub["r_b3_pool"], nan_policy="omit").statistic
    cal = sub[col].mean() / sub["r_b3_pool"].mean()
    marg = ""
    if mp is not None and mq is not None:
        marg = f" | mean(A/B)={np.nanmean(mp):.4f}/{np.nanmean(mq):.4f}"
    print(
        f"  {lbl:26s}: Same={vs.mean():+.4f} (OR={or_of(s_same):.2f}) | "
        f"Disj={vd.mean():+.4f} (OR={or_of(s_disj):.2f}) | "
        f"Gap={gap:+.4f} (p={pv:.2e}) | Sp={sp:+.4f} | cal={cal:.3f}x{marg}",
        flush=True,
    )
    if ref_col is not None:
        ok = sub.dropna(subset=[col, ref_col])
        obs, lo, hi = paired_boot_diff(
            ok[col].to_numpy(),
            ok[ref_col].to_numpy(),
            (ok["jaccard"] >= 0.50).to_numpy(),
            lambda x, s: x[s].mean() - x[~s].mean(),
        )
        obs_s, lo_s, hi_s = paired_boot_diff(
            ok[col].to_numpy(),
            ok[ref_col].to_numpy(),
            (ok["jaccard"] >= 0.50).to_numpy(),
            lambda x, s: x[s].mean(),
        )
        print(
            f"     Paired boot vs base    : dGap={obs:+.4f} [{lo:+.4f}, {hi:+.4f}] | "
            f"dSame={obs_s:+.4f} [{lo_s:+.4f}, {hi_s:+.4f}]",
            flush=True,
        )


def main() -> None:
    sub = pd.read_csv(R512_IN, sep="\t")
    fasta = Fasta(FASTA_PATH, as_raw=True, sequence_always_upper=True)
    lr_store = LongRangeDNAStore(LR_DIR, rc_mode="strand")

    print("================ INFERENCE-TIME DECODING ABLATION (338 2-7 kb VAL PAIRS, R=512) ================", flush=True)
    report_arm(sub, "REAL (r_b3_pool)", "r_b3_pool", ("n11", "n10", "n01", "n00"))
    report_arm(sub, "Exp6b base (par 32, r=0)", "exp6b_r512", ("exp6b_n11_512", "exp6b_n10_512", "exp6b_n01_512", "exp6b_n00_512"))
    report_arm(sub, "Exp7  base (par 32, r=0)", "exp7_r512", ("exp7_n11_512", "exp7_n10_512", "exp7_n01_512", "exp7_n00_512"))

    # --- Exp 6b ---
    print("\n--- Loading Exp 6b ---", flush=True)
    m6b = load_model_for_inference(CKPT_EXP6B, "cuda")
    for mode, tag in [("all_minus_b", "All\\B->B 32+16"), ("remask48", "ReMDM-48 r=0.4"), ("half_seq", "Half-Seq 24+24")]:
        r, n11, n10, n01, n00, mp, mq, dt = eval_mode_r512(m6b, sub, fasta, lr_store, mode=mode, R=512)
        col = f"exp6b_{mode}_r512"
        sub[col] = r
        sub[f"exp6b_{mode}_n11"], sub[f"exp6b_{mode}_n10"] = n11, n10
        sub[f"exp6b_{mode}_n01"], sub[f"exp6b_{mode}_n00"] = n01, n00
        sub[f"exp6b_{mode}_mp"], sub[f"exp6b_{mode}_mq"] = mp, mq
        sub.to_csv(OUT_DIR / "decoding_ablation_r512_val338.tsv", sep="\t", index=False)
        print(f"  [Exp6b {tag} done in {dt:.1f}s]", flush=True)
        report_arm(
            sub,
            f"Exp6b {tag}",
            col,
            (f"exp6b_{mode}_n11", f"exp6b_{mode}_n10", f"exp6b_{mode}_n01", f"exp6b_{mode}_n00"),
            ref_col="exp6b_r512",
            mp=mp,
            mq=mq,
        )
    del m6b
    torch.cuda.empty_cache()

    # --- Exp 7 ---
    print("\n--- Loading Exp 7 ---", flush=True)
    m7 = load_model_for_inference(CKPT_EXP7, "cuda")
    for mode, tag in [("all_minus_b", "All\\B->B 32+16"), ("remask48", "ReMDM-48 r=0.4")]:
        r, n11, n10, n01, n00, mp, mq, dt = eval_mode_r512(m7, sub, fasta, lr_store, mode=mode, R=512)
        col = f"exp7_{mode}_r512"
        sub[col] = r
        sub[f"exp7_{mode}_n11"], sub[f"exp7_{mode}_n10"] = n11, n10
        sub[f"exp7_{mode}_n01"], sub[f"exp7_{mode}_n00"] = n01, n00
        sub[f"exp7_{mode}_mp"], sub[f"exp7_{mode}_mq"] = mp, mq
        sub.to_csv(OUT_DIR / "decoding_ablation_r512_val338.tsv", sep="\t", index=False)
        print(f"  [Exp7 {tag} done in {dt:.1f}s]", flush=True)
        report_arm(
            sub,
            f"Exp7  {tag}",
            col,
            (f"exp7_{mode}_n11", f"exp7_{mode}_n10", f"exp7_{mode}_n01", f"exp7_{mode}_n00"),
            ref_col="exp7_r512",
            mp=mp,
            mq=mq,
        )
    print("\n=== DECODING ABLATION ALL DONE ===", flush=True)


if __name__ == "__main__":
    main()
