"""Generalized 8 kb CRE-pair scorer (works on any pairs TSV: val chr8+chr20 or train chr12+chr18).
Uses shared deterministic seeds (10000+idx for Part 1 likelihood, 50000+s0 for Part 2 sampling)
so paired differences across Exp 4 ep24, Exp 5 control, and Exp 5 pairs cancel sampling noise.
"""

from __future__ import annotations

import argparse
import math
import time
from pathlib import Path

import numpy as np
import pandas as pd
import torch
import torch.nn.functional as F
from pyfaidx import Fasta
from scipy import stats
from sklearn.metrics import roc_auc_score

from smf_net.cli import load_model_for_inference
from smf_net.data import dna_str_to_tensor, dna_tensor_to_one_hot
from smf_net.figwig_data import MoleculeLanes
from smf_net.long_range_dna import LongRangeDNAStore
from smf_net.model import MASK_TOKEN

FASTA_PATH = "/scratch/groups/btrippe/ndiamant/reference/hg38.fa"
LR_DIR = "/scratch/users/diamant/alphagenome_1mb_hg38_bf16"
FIGWIG_ROOT = Path("/scratch/users/diamant/fiberseq")
EFF_ROOT = Path("/scratch/users/diamant/fiberseq/cardioid_pooled_eff")

CORE_HW = 150
SMF_WIDTH = 8192
DNA_FLANK = 512
MODEL_INPUT_LEN = SMF_WIDTH + 2 * DNA_FLANK  # 9216
OPEN_THR_B0 = 0.35


@torch.no_grad()
def part1_likelihood(
    model,
    df: pd.DataFrame,
    fasta: Fasta,
    lr_store: LongRangeDNAStore,
    n_draws: int = 4,
    max_mols_per_pair: int = 64,
) -> pd.DataFrame:
    t0 = time.time()
    chroms = sorted(df["chrom"].unique().tolist())
    lanes = {(c, s): MoleculeLanes(FIGWIG_ROOT / s / "figwig" / f"{c}.fw") for c in chroms for s in ("002_3", "002_1")}
    effs = {(c, s): np.load(EFF_ROOT / s / f"{c}.efficiency.npz")["efficiency"].astype(np.float32) for c in chroms for s in ("002_3", "002_1")}

    deltas = np.full(len(df), np.nan, dtype=np.float64)
    n_used = np.zeros(len(df), dtype=np.int32)
    rng = np.random.default_rng(0)

    for idx, row in enumerate(df.itertuples(index=False)):
        chrom = row.chrom
        ws, we = int(row.win_start), int(row.win_end)
        smf_lo = ws + DNA_FLANK
        p_lo, p_hi = int(row.p) - CORE_HW - smf_lo, int(row.p) + CORE_HW - smf_lo
        q_lo, q_hi = int(row.q) - CORE_HW - smf_lo, int(row.q) + CORE_HW - smf_lo

        call_list, b_list, c_list = [], [], []
        for c_id, s in ((0, "002_3"), (1, "002_1")):
            ln = lanes[(chrom, s)]
            ef = effs[(chrom, s)]
            lo_span, hi_span = int(row.p) - CORE_HW, int(row.q) + CORE_HW
            mols = ln.overlapping(lo_span, hi_span, hi_span - lo_span)
            if len(mols) == 0:
                continue
            b = ef[mols]
            ok = np.isfinite(b)
            mols, b = mols[ok], b[ok]
            if len(mols) == 0:
                continue
            if len(mols) > max_mols_per_pair // 2:
                pick = rng.choice(len(mols), max_mols_per_pair // 2, replace=False)
                mols, b = mols[pick], b[pick]
            calls = ln.calls(mols, smf_lo, SMF_WIDTH).numpy()
            call_list.append(calls)
            b_list.append(b)
            c_list.append(np.full(len(mols), c_id, dtype=np.int64))

        if not call_list:
            continue
        x0_np = np.concatenate(call_list, axis=0)
        b_np = np.concatenate(b_list, axis=0)
        c_np = np.concatenate(c_list, axis=0)
        R = len(x0_np)
        n_used[idx] = R

        seq = str(fasta[chrom][ws:we])
        dna_tok = dna_str_to_tensor(seq).unsqueeze(0)
        dna_oh = dna_tensor_to_one_hot(dna_tok).to(device="cuda", dtype=torch.bfloat16)
        lr = lr_store.slice_window(chrom, ws, MODEL_INPUT_LEN, reverse_complement=False).unsqueeze(0).to(device="cuda", dtype=torch.bfloat16)

        with torch.autocast("cuda", dtype=torch.bfloat16):
            dna_embed = model.model.dna_encoder(dna_oh, long_range_dna=lr)

        x_0 = torch.from_numpy(x0_np).to(device="cuda", dtype=torch.long).unsqueeze(0)
        valid = x_0 != -1
        eff_t = torch.from_numpy(b_np).to(device="cuda", dtype=torch.float32).unsqueeze(0)
        cond_t = torch.from_numpy(c_np).to(device="cuda", dtype=torch.long).unsqueeze(0)

        mask_p = torch.zeros(SMF_WIDTH, dtype=torch.bool, device="cuda")
        mask_p[p_lo:p_hi] = True
        mask_q = torch.zeros(SMF_WIDTH, dtype=torch.bool, device="cuda")
        mask_q[q_lo:q_hi] = True

        gen = torch.Generator(device="cuda").manual_seed(10000 + idx)
        tot_delta = 0.0
        tot_sites = 0.0
        for _ in range(n_draws):
            t = torch.rand(1, R, device="cuda", generator=gen) * 0.8 + 0.1
            x_t = model._noise(x_0, t, gen, model.schedule)
            with torch.autocast("cuda", dtype=torch.bfloat16):
                logits_vis = model._predict(model._encode_smf_tokens(x_t), dna_oh, eff_t, dna_embed=dna_embed, condition=cond_t).float().squeeze(2)
                x_t_hp = x_t.masked_fill(mask_p[None, None, :], MASK_TOKEN)
                logits_hp = model._predict(model._encode_smf_tokens(x_t_hp), dna_oh, eff_t, dna_embed=dna_embed, condition=cond_t).float().squeeze(2)
                x_t_hq = x_t.masked_fill(mask_q[None, None, :], MASK_TOKEN)
                logits_hq = model._predict(model._encode_smf_tokens(x_t_hq), dna_oh, eff_t, dna_embed=dna_embed, condition=cond_t).float().squeeze(2)

            x0_f = x_0.float()
            bce_vis = F.binary_cross_entropy_with_logits(logits_vis, x0_f, reduction="none")
            bce_hp = F.binary_cross_entropy_with_logits(logits_hp, x0_f, reduction="none")
            bce_hq = F.binary_cross_entropy_with_logits(logits_hq, x0_f, reduction="none")
            mq = valid & (x_t == MASK_TOKEN) & mask_q[None, None, :]
            mp = valid & (x_t == MASK_TOKEN) & mask_p[None, None, :]
            tot_delta += float(((bce_hp - bce_vis) * mq).sum().item() + ((bce_hq - bce_vis) * mp).sum().item())
            tot_sites += float(mq.sum().item() + mp.sum().item())

        if tot_sites > 0:
            deltas[idx] = tot_delta / tot_sites
        if (idx + 1) % 300 == 0 or (idx + 1) == len(df):
            print(f"  [LL] {idx+1}/{len(df)} pairs ({time.time()-t0:.1f}s)", flush=True)

    out = df.copy()
    out["ll_delta_nats"] = deltas
    out["ll_n_mols"] = n_used
    return out


@torch.no_grad()
def part2_sampled(
    model,
    panel: pd.DataFrame,
    fasta: Fasta,
    lr_store: LongRangeDNAStore,
    reads_per_pair: int = 128,
    batch_size: int = 16,
) -> pd.DataFrame:
    t0 = time.time()
    n = len(panel)
    r_samp = np.full(n, np.nan, dtype=np.float64)
    r_open = np.full(n, np.nan, dtype=np.float64)
    s_n11 = np.zeros(n, dtype=np.int64)
    s_n10 = np.zeros(n, dtype=np.int64)
    s_n01 = np.zeros(n, dtype=np.int64)
    s_n00 = np.zeros(n, dtype=np.int64)
    mean_p = np.full(n, np.nan, dtype=np.float64)
    mean_q = np.full(n, np.nan, dtype=np.float64)

    for s0 in range(0, n, batch_size):
        s1 = min(s0 + batch_size, n)
        sub = panel.iloc[s0:s1]
        dna_list, lr_list, at_list, p_slices, q_slices = [], [], [], [], []
        for row in sub.itertuples(index=False):
            ws, we = int(row.win_start), int(row.win_end)
            smf_lo = ws + DNA_FLANK
            seq = str(fasta[row.chrom][ws:we])
            dna_list.append(dna_str_to_tensor(seq))
            lr_list.append(lr_store.slice_window(row.chrom, ws, MODEL_INPUT_LEN, reverse_complement=False))
            s_bytes = np.frombuffer(seq[DNA_FLANK : DNA_FLANK + SMF_WIDTH].encode(), dtype=np.uint8)
            at_list.append((s_bytes == ord("A")) | (s_bytes == ord("T")))
            p_slices.append((int(row.p) - CORE_HW - smf_lo, int(row.p) + CORE_HW - smf_lo))
            q_slices.append((int(row.q) - CORE_HW - smf_lo, int(row.q) + CORE_HW - smf_lo))

        gen = torch.Generator(device="cuda").manual_seed(50000 + s0)
        out = model.sample(
            torch.stack(dna_list, dim=0),
            reads_per_region=reads_per_pair,
            sample_steps=32,
            generator=gen,
            compute_dtype=torch.bfloat16,
            condition=None,
            efficiency=0.0,
            long_range_dna=torch.stack(lr_list, dim=0),
        ).cpu().numpy()

        for j in range(s1 - s0):
            acc = np.where(out[j] == -1, -1, 1 - out[j])
            at = at_list[j]
            p0, p1 = p_slices[j]
            q0, q1 = q_slices[j]
            vp = (acc[:, p0:p1] != -1) & at[None, p0:p1]
            vq = (acc[:, q0:q1] != -1) & at[None, q0:q1]
            np_c, nq_c = vp.sum(axis=1), vq.sum(axis=1)
            ok = (np_c >= 10) & (nq_c >= 10)
            if ok.sum() < 20:
                continue
            yp = ((acc[:, p0:p1] == 1) & vp).sum(axis=1)[ok] / np_c[ok]
            yq = ((acc[:, q0:q1] == 1) & vq).sum(axis=1)[ok] / nq_c[ok]
            idx_g = s0 + j
            mean_p[idx_g], mean_q[idx_g] = float(yp.mean()), float(yq.mean())
            if yp.std() > 1e-9 and yq.std() > 1e-9:
                r_samp[idx_g] = float(np.corrcoef(yp, yq)[0, 1])
            op, oq = yp > OPEN_THR_B0, yq > OPEN_THR_B0
            if op.std() > 1e-9 and oq.std() > 1e-9:
                r_open[idx_g] = float(np.corrcoef(op.astype(np.float64), oq.astype(np.float64))[0, 1])
            s_n11[idx_g] = int((op & oq).sum())
            s_n10[idx_g] = int((op & (~oq)).sum())
            s_n01[idx_g] = int(((~op) & oq).sum())
            s_n00[idx_g] = int(((~op) & (~oq)).sum())

        if (s1 % 320 == 0) or s1 == n:
            print(f"  [Samp R={reads_per_pair}] {s1}/{n} pairs ({time.time()-t0:.1f}s)", flush=True)

    res = panel.copy()
    res["samp_r_uncond"] = r_samp
    res["samp_r_open_uncond"] = r_open
    res["samp_mean_p_uncond"] = mean_p
    res["samp_mean_q_uncond"] = mean_q
    res["samp_n11_uncond"] = s_n11
    res["samp_n10_uncond"] = s_n10
    res["samp_n01_uncond"] = s_n01
    res["samp_n00_uncond"] = s_n00
    return res


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--checkpoint", required=True)
    ap.add_argument("--pairs-tsv", required=True)
    ap.add_argument("--out-prefix", required=True)
    ap.add_argument("--reads", type=int, default=128)
    ap.add_argument("--skip-ll", action="store_true")
    args = ap.parse_args()

    out_prefix = Path(args.out_prefix)
    out_prefix.parent.mkdir(parents=True, exist_ok=True)
    df_all = pd.read_csv(args.pairs_tsv, sep="\t")
    panel = df_all[df_all["in_sample_panel"]].reset_index(drop=True)
    print(f"Scoring {args.checkpoint} on {args.pairs_tsv} (panel={len(panel):,})", flush=True)

    model = load_model_for_inference(args.checkpoint, "cuda")
    fasta = Fasta(FASTA_PATH, as_raw=True, sequence_always_upper=True)
    lr_store = LongRangeDNAStore(LR_DIR, rc_mode="strand")

    if not args.skip_ll:
        ll = part1_likelihood(model, panel, fasta, lr_store)
        ll.to_csv(f"{out_prefix}_likelihood.tsv", sep="\t", index=False)

    sp = part2_sampled(model, panel, fasta, lr_store, reads_per_pair=args.reads)
    sp.to_csv(f"{out_prefix}_sampled.tsv", sep="\t", index=False)
    print(f"Done: {out_prefix}", flush=True)


if __name__ == "__main__":
    main()
