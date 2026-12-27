"""Test two-phase ReMDM (remask=r only while t >= t_off, then remask=0 for t < t_off)
and low-remask (r=0.05) on Cardioid Exp 8c:
  1. 127-region Cardioid Val distribution-matching audit (R=256, b_m=0, unconditional)
     matching samples_exp8c_*.h5 exact regions & observed reads!
  2. 338 2-7 kb Cardioid Val pairs (R=512, b_m=0, unconditional) appended to r512_val338_exp8c.tsv!
"""

from __future__ import annotations

import sys
import time
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
import torch
from pyfaidx import Fasta

from smf_net.cli import load_model_for_inference
from smf_net.data import dna_str_to_tensor, dna_tensor_to_one_hot, get_valid_mask
from smf_net.diffusion_schedule import MASK_TOKEN
from smf_net.long_range_dna import LongRangeDNAStore

sys.path.insert(0, "/scratch/users/diamant/smfnet_condition/exp8_anneal_span")
from audit_distribution_metrics import bin_decay, score_h5
from eval_exp8c_selfcond import CKPT, CORE_HW, DNA_FLANK, FASTA_PATH, LR_DIR, MODEL_INPUT_LEN, OPEN_THR_B0, OUT_DIR, SMF_WIDTH

sys.path.insert(0, "/scratch/users/diamant/smfnet_condition/exp7_8kb_pairs50_scratch")
from eval_decoding_ablation import report_arm

AUDIT_DIR = OUT_DIR / "dist_audit_cardioid128"
R512_8C = OUT_DIR / "r512_val338_exp8c.tsv"


@torch.no_grad()
def sample_twophase(
    model,
    dna: torch.Tensor,
    *,
    reads_per_region: int,
    sample_steps: int,
    remask: float,
    t_off: float,
    generator: torch.Generator,
    long_range_dna: torch.Tensor,
) -> torch.Tensor:
    """Identical to model.sample(..., efficiency=0.0, condition=None), except
    remask is applied only while t >= t_off (so final steps t < t_off anneal
    with remask=0.0 and never saturate unmask_prob=1.0)."""
    bsz, L = dna.shape
    smf_L = L - 2 * model.cfg.cnn_config.dna_flank
    x_t = torch.full((bsz, reads_per_region, smf_L), MASK_TOKEN, device=model.device, dtype=torch.long)
    one_hot_dna = dna_tensor_to_one_hot(dna).to(device=model.device, dtype=model.dtype)
    valid_mask = model._center_crop_smf(get_valid_mask(dna, model.cfg.assay_type), L)
    valid_mask = valid_mask.unsqueeze(1).expand(-1, reads_per_region, -1).to(model.device)
    condition = model._sampling_condition(None, bsz, reads_per_region, 1.0)
    efficiency = torch.zeros((bsz, reads_per_region), dtype=torch.float32, device=model.device)

    with model._autocast_context(torch.bfloat16):
        lr = long_range_dna.to(device=model.device, dtype=model.dtype)
        dna_embed = model.model.dna_encoder(one_hot_dna, long_range_dna=lr)

    self_cond = None
    delta_t = 1.0 / sample_steps
    for step_idx in range(sample_steps):
        t_val = max(1.0 - step_idx * delta_t, delta_t)
        step_remask = remask if t_val >= t_off else 0.0
        x_t_onehot = model._encode_smf_tokens(x_t)
        with model._autocast_context(torch.bfloat16):
            model_logits = model._predict(
                x_t_onehot,
                one_hot_dna,
                efficiency,
                dna_embed=dna_embed,
                condition=condition,
                self_cond=self_cond,
            )
        if model._self_conditioning:
            self_cond = model._logits_to_self_cond(model_logits, valid_mask)
        x_t = model.tau_leap_sample_step(
            step_idx,
            valid_mask=valid_mask,
            x_t=x_t,
            model_logits=model_logits,
            sample_steps=sample_steps,
            generator=generator,
            remask=step_remask,
        )
    return x_t


@torch.no_grad()
def resample_audit_h5(model, ref_h5: Path, dst_h5: Path, fasta: Fasta, lr_store: LongRangeDNAStore, steps: int, remask: float, t_off: float) -> None:
    if dst_h5.exists():
        print(f"Skipping existing {dst_h5}", flush=True)
        return
    dst_h5.parent.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    # Copy schema/observed from ref_h5 and overwrite predicted/smf with two-phase samples
    with h5py.File(ref_h5, "r") as src, h5py.File(dst_h5, "w") as dst:
        for k, v in src.attrs.items():
            dst.attrs[k] = v
        for top in ("sources", "region_ids"):
            if top in src:
                src.copy(top, dst)
        rg_src = src["regions"]
        rg_dst = dst.create_group("regions")
        keys = sorted(rg_src.keys())
        B = 8
        for s0 in range(0, len(keys), B):
            s1 = min(s0 + B, len(keys))
            batch_keys = keys[s0:s1]
            dna_list, lr_list, pos_list = [], [], []
            for k in batch_keys:
                g = rg_src[k]
                rid = str(g.attrs["region_id"])
                chrom, span = rid.split(":", 1)
                ws, we = [int(x) for x in span.split("-", 1)]
                d_h5 = g["dna"][:]
                # figwig region_id uses 1-based start (or 0-based); auto-align & assert exact DNA match
                seq = str(fasta[chrom][ws - 1 : we - 1])
                dt = dna_str_to_tensor(seq)
                if not np.array_equal(dt[DNA_FLANK : DNA_FLANK + SMF_WIDTH].numpy(), d_h5):
                    seq = str(fasta[chrom][ws:we])
                    dt = dna_str_to_tensor(seq)
                    ws_use = ws
                else:
                    ws_use = ws - 1
                assert np.array_equal(dt[DNA_FLANK : DNA_FLANK + SMF_WIDTH].numpy(), d_h5), f"DNA mismatch for {rid}"
                dna_list.append(dt)
                lr_list.append(lr_store.slice_window(chrom, ws_use, MODEL_INPUT_LEN, reverse_complement=False))
                pos_list.append(g["predicted/positions"][:])
            dna_b = torch.stack(dna_list, dim=0)
            lr_b = torch.stack(lr_list, dim=0)
            parts = []
            for c in range(2):  # 2 x 128 = 256 reads
                gen = torch.Generator(device="cuda").manual_seed(99000 + s0 * 10 + c)
                parts.append(
                    sample_twophase(
                        model, dna_b, reads_per_region=128, sample_steps=steps,
                        remask=remask, t_off=t_off, generator=gen, long_range_dna=lr_b,
                    ).cpu().to(torch.int8).numpy()
                )
            reads = np.concatenate(parts, axis=1)  # [B, 256, 8192]
            for j, k in enumerate(batch_keys):
                g_in = rg_src[k]
                g_out = rg_dst.create_group(k)
                for ak, av in g_in.attrs.items():
                    g_out.attrs[ak] = av
                for sub_k in ("dna", "observed"):
                    if sub_k in g_in:
                        g_in.copy(sub_k, g_out)
                pg = g_out.create_group("predicted")
                pos = pos_list[j]
                pg.create_dataset("positions", data=pos)
                vals = reads[j][:, pos]
                pg.create_dataset("smf", data=vals, compression="gzip", shuffle=True)
    print(f"  Wrote {dst_h5} in {time.time()-t0:.1f}s", flush=True)


@torch.no_grad()
def eval_pairs_twophase(model, sub: pd.DataFrame, fasta: Fasta, lr_store: LongRangeDNAStore, steps: int, remask: float, t_off: float, R: int = 512):
    t0 = time.time()
    B = 4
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
        parts = []
        for c in range(R // 128):
            gen = torch.Generator(device="cuda").manual_seed(77000 + s0 * 10 + c)
            parts.append(
                sample_twophase(
                    model, dna_b, reads_per_region=128, sample_steps=steps,
                    remask=remask, t_off=t_off, generator=gen, long_range_dna=lr_b,
                ).cpu().numpy()
            )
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
    model = load_model_for_inference(CKPT, "cuda")
    fasta = Fasta(FASTA_PATH, as_raw=True, sequence_always_upper=True)
    lr_store = LongRangeDNAStore(LR_DIR, rc_mode="strand")

    # 1. Distribution audit on the exact same 127 val regions (t_off=0.40 & t_off=0.50)
    ref_h5 = AUDIT_DIR / "samples_exp8c_par32/samples.h5"
    tp40_h5 = AUDIT_DIR / "samples_exp8c_tp64_r06_t040/samples.h5"
    tp50_h5 = AUDIT_DIR / "samples_exp8c_tp64_r06_t050/samples.h5"
    resample_audit_h5(model, ref_h5, tp40_h5, fasta, lr_store, steps=64, remask=0.6, t_off=0.40)
    resample_audit_h5(model, ref_h5, tp50_h5, fasta, lr_store, steps=64, remask=0.6, t_off=0.50)

    print("\n================ TWO-PHASE ReMDM DISTRIBUTION AUDIT (127 Val Regions, R=256) ================", flush=True)
    arms = [
        ("exp8c_par32", AUDIT_DIR / "samples_exp8c_par32/samples.h5"),
        ("exp8c_remdm64_r005", AUDIT_DIR / "samples_exp8c_remdm64_r005/samples.h5"),
        ("exp8c_tp64_r06_t050", tp50_h5),
        ("exp8c_tp64_r06_t040", tp40_h5),
        ("exp8c_remdm64_full", AUDIT_DIR / "samples_exp8c_remdm64/samples.h5"),
    ]
    print(f"{'Arm':22s} | {'Prof_r':>6s} {'SD_rat':>6s} | {'RL0_W1':>6s} {'RL0_bp':>6s} | {'RL1_W1':>6s} {'RL1_bp':>6s} | {'CovAll':>6s} {'Cov_m':>6s} | {'r10-50':>6s}", flush=True)
    for name, path in arms:
        df, dec = score_h5(str(path), crop_width=2048, workers=8, seed=0)
        print(
            f"{name:22s} | {df['full_prof_r'].median():6.4f} {df['full_prof_sd_ratio'].median():6.3f} | "
            f"{df['full_rl0_w1'].median():6.2f} {df['full_rl0_mean_pred'].median():6.1f} | "
            f"{df['full_rl1_w1'].median():6.2f} {df['full_rl1_mean_pred'].median():6.1f} | "
            f"{df['c2k_cov_all'].median():6.4f} {df['c2k_cov_m'].median():6.4f} | "
            f"{bin_decay(dec, 'model', 10, 50):6.4f}",
            flush=True,
        )

    # 2. Long-range 338 val pairs (R=512): r=0.05, two-phase t_off=0.50, two-phase t_off=0.40
    print("\n================ TWO-PHASE & LOW-REMASK ReMDM ON 338 2-7 kb VAL PAIRS (R=512) ================", flush=True)
    sub = pd.read_csv(R512_8C, sep="\t").copy()
    report_arm(sub, "REAL (r_b3_pool)", "r_b3_pool", ("n11", "n10", "n01", "n00"))
    report_arm(sub, "Exp8c par 32", "exp8c_par32_r512", ("exp8c_par32_n11", "exp8c_par32_n10", "exp8c_par32_n01", "exp8c_par32_n00"))
    report_arm(sub, "Exp8c ReMDM-64 r=0.6", "exp8c_remask64_r512", ("exp8c_remask64_n11", "exp8c_remask64_n10", "exp8c_remask64_n01", "exp8c_remask64_n00"))

    for key, lbl, steps, remask, t_off in [
        ("r005_64", "Exp8c ReMDM-64 r=0.05", 64, 0.05, 0.0),
        ("tp64_t050", "Exp8c TP-64 r=0.6 t>=0.50", 64, 0.6, 0.50),
        ("tp64_t040", "Exp8c TP-64 r=0.6 t>=0.40", 64, 0.6, 0.40),
    ]:
        col = f"exp8c_{key}_r512"
        if col not in sub.columns:
            r, n11, n10, n01, n00, mp, mq, dt = eval_pairs_twophase(model, sub, fasta, lr_store, steps=steps, remask=remask, t_off=t_off, R=512)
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
