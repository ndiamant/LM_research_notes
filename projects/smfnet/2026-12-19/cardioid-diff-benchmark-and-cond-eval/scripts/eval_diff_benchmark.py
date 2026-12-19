"""Benchmark the trained conditional SMFNet on held-out val chroms (chr8 + chr20):

Part 1: Exact CRE vs background and mask-rate-binned decomposition of val/loss_uncond - val/loss.
Part 2: Sampled differential accessibility (cond=0 vs cond=1 at w=1.0 and CFG w=3.0) across
        2,500 active val windows (all 28 Ci_* clusters + top hits + top-open quintile), scored
        against the b_m-matched observed benchmark (val_diff_benchmark_chr8_chr20.tsv) on:
          - Global m6A rate calibration
          - Cross-cluster (28 Ci_* clusters) cell-state shift correlation
          - Per-region correlation (window mean, core mean, and labelling-free core - 1kb excess)
"""

from pathlib import Path

import numpy as np
import pandas as pd
import torch
import torch.nn.functional as F
from pyfaidx import Fasta
from scipy.stats import pearsonr, spearmanr

from smf_net.cli import load_model_for_inference
from smf_net.data import dna_str_to_tensor
from smf_net.figwig_data import FigwigDataModuleConfig, FigwigSMFDataModule
from smf_net.model import MASK_TOKEN

CKPT = (
    "/scratch/users/diamant/smf_models/"
    "cardioid_002_cond_fiberseq_figwig_alphagenome_unet_attn_muon_ema_k9_dilated_ci_n10_scratch_floor85_100ep/"
    "epoch97-step104370.ckpt"
)
FASTA = "/scratch/groups/btrippe/ndiamant/reference/hg38.fa"
REG = "/scratch/users/diamant/smfnet_condition/regions_ci_v1"
BENCH_TSV = "/scratch/users/diamant/smfnet_condition/diff_bench/val_diff_benchmark_chr8_chr20.tsv"
CONS_NPZ = "/scratch/users/diamant/smfnet_condition/cardioid/consensus.npz"
OUT_DIR = Path("/scratch/users/diamant/smfnet_condition/eval_v1")


@torch.no_grad()
def part1_val_loss_decomp(model):
    print("\n================ PART 1: CRE vs BG & MASK-RATE DECOMPOSITION ================", flush=True)
    dm = FigwigSMFDataModule(
        FigwigDataModuleConfig(
            fasta_path=FASTA,
            figwig_dir="/scratch/users/diamant/fiberseq/002_3/figwig",
            condition_figwig_dirs=["/scratch/users/diamant/fiberseq/002_1/figwig"],
            regions_bed=f"{REG}/kept_n10/kept_windows.bed",
            cre_bed=f"{REG}/ci_n10.bed",
            assay_type="fiberseq_m6a",
            region_length=2114,
            model_input_length=2048,
            min_overlap=500,
            min_spanning_molecules=32,
            min_spanning_per_condition=10,
            train_chrm=["chr21"],
            val_chrm=["chr8", "chr20"],
            test_chrm=["chr1"],
            batch_size=128,
            num_workers=4,
            reads_per_region=32,
        )
    )
    dm.setup("validate")
    loader = dm.val_dataloader()

    edges = np.array([0.0, 0.2, 0.4, 0.6, 0.8, 1.0001])
    # Accumulators: [cre/bg (0=bg, 1=cre), bin 0..4]
    sum_cond = np.zeros((2, 5), dtype=np.float64)
    sum_uncond = np.zeros((2, 5), dtype=np.float64)
    sum_valid = np.zeros((2, 5), dtype=np.float64)
    sum_cond_c = np.zeros((2, 2), dtype=np.float64)  # [cond 0/1, bg/cre]
    sum_uncond_c = np.zeros((2, 2), dtype=np.float64)
    sum_valid_c = np.zeros((2, 2), dtype=np.float64)

    for batch_idx, batch in enumerate(loader):
        batch = batch.to("cuda", torch.float32)
        dna = batch.dna
        bsz, _, dna_len = dna.shape
        x_0 = model._center_crop_smf(batch.smf.long(), dna_len)
        cre = model._center_crop_smf(batch.cre, dna_len).unsqueeze(1)  # (B, 1, L)
        valid_mask = x_0 != -1
        R = x_0.shape[1]

        gen = torch.Generator(device="cuda").manual_seed(batch_idx)
        base = torch.linspace(0, 1 - 1 / R, steps=R, device="cuda")
        t = (base + torch.rand(bsz, 1, device="cuda", generator=gen)) % 1
        x_t = model._noise(x_0, t, gen, model.schedule)
        loss_mask = valid_mask & (x_t == MASK_TOKEN)
        x_t_oh = model._encode_smf_tokens(x_t)
        x_0f = x_0.float().unsqueeze(2)
        lw = model.schedule.cross_entropy_loss_weight(t)
        cond = batch.condition.long()

        with torch.autocast("cuda", dtype=torch.bfloat16):
            logits_c = model._predict(x_t_oh, dna, None, dna=dna, condition=cond)
            logits_u = model._predict(x_t_oh, dna, None, dna=dna, condition=torch.full_like(cond, -1))

        w_c = (F.binary_cross_entropy_with_logits(logits_c.float(), x_0f, reduction="none").squeeze(2) * lw * loss_mask.float())
        w_u = (F.binary_cross_entropy_with_logits(logits_u.float(), x_0f, reduction="none").squeeze(2) * lw * loss_mask.float())

        mask_rate = (1.0 - model.schedule.alpha_t(t)).cpu().numpy()  # (B, R)
        bin_id = np.clip(np.searchsorted(edges, mask_rate, side="right") - 1, 0, 4)

        for reg_idx, reg_mask in ((0, ~cre), (1, cre)):
            vm = (valid_mask & reg_mask)
            wc_r = (w_c * vm).sum(-1).cpu().numpy()  # (B, R)
            wu_r = (w_u * vm).sum(-1).cpu().numpy()
            nv_r = vm.sum(-1).cpu().numpy()
            for b in range(5):
                sel = bin_id == b
                sum_cond[reg_idx, b] += wc_r[sel].sum()
                sum_uncond[reg_idx, b] += wu_r[sel].sum()
                sum_valid[reg_idx, b] += nv_r[sel].sum()
            cond_np = cond.cpu().numpy()
            for c_lbl in (0, 1):
                sel = cond_np == c_lbl
                sum_cond_c[c_lbl, reg_idx] += wc_r[sel].sum()
                sum_uncond_c[c_lbl, reg_idx] += wu_r[sel].sum()
                sum_valid_c[c_lbl, reg_idx] += nv_r[sel].sum()

    for label, idx in [("OVERALL", None), ("BACKGROUND (outside ci_n10)", 0), ("CRE (inside ci_n10)", 1)]:
        if idx is None:
            lc = sum_cond.sum() / sum_valid.sum()
            lu = sum_uncond.sum() / sum_valid.sum()
        else:
            lc = sum_cond[idx].sum() / sum_valid[idx].sum()
            lu = sum_uncond[idx].sum() / sum_valid[idx].sum()
        print(f"  {label:30s}: cond={lc:.5f}, uncond={lu:.5f}, gain={(lu - lc) * 1000:+.4f} mnats")

    print("\n  By condition (0=father, 1=proband) x region:")
    for c_lbl, cname in ((0, "father "), (1, "proband")):
        for r_idx, rname in ((0, "BG "), (1, "CRE")):
            lc = sum_cond_c[c_lbl, r_idx] / sum_valid_c[c_lbl, r_idx]
            lu = sum_uncond_c[c_lbl, r_idx] / sum_valid_c[c_lbl, r_idx]
            print(f"    {cname} {rname}: cond={lc:.5f}, uncond={lu:.5f}, gain={(lu - lc) * 1000:+.4f} mnats")

    print("\n  By mask-rate bin (gain = uncond - cond, mnats):")
    print(f"  {'mask_bin':10s} | {'BG cond':>8s} {'BG gain':>9s} | {'CRE cond':>8s} {'CRE gain':>9s} | {'CRE - BG gain':>13s}")
    for b in range(5):
        bg_c = sum_cond[0, b] / sum_valid[0, b]
        bg_g = (sum_uncond[0, b] - sum_cond[0, b]) / sum_valid[0, b] * 1000
        cr_c = sum_cond[1, b] / sum_valid[1, b]
        cr_g = (sum_uncond[1, b] - sum_cond[1, b]) / sum_valid[1, b] * 1000
        print(f"  {edges[b]:.1f}-{edges[b+1]:.1f}    | {bg_c:8.5f} {bg_g:+9.4f} | {cr_c:8.5f} {cr_g:+9.4f} | {cr_g - bg_g:+13.4f}")


@torch.no_grad()
def part2_sampled_diff_benchmark(model):
    print("\n================ PART 2: SAMPLED DIFFERENTIAL BENCHMARK (chr8 + chr20) ================", flush=True)
    bench = pd.read_csv(BENCH_TSV, sep="\t")
    rng = np.random.default_rng(0)
    # Take all FDR<10% hits + random sample up to 2,500 active windows total
    any_hit = (bench.q_win_match < 0.10) | (bench.q_core_match < 0.10) | (bench.q_win_ols < 0.10) | (bench.q_core_ols < 0.10)
    hit_idx = np.flatnonzero(any_hit.values)
    rest_idx = np.flatnonzero(~any_hit.values)
    pick = np.sort(np.concatenate([hit_idx, rng.choice(rest_idx, min(2500 - len(hit_idx), len(rest_idx)), replace=False)]))
    sub = bench.iloc[pick].reset_index(drop=True)
    print(f"Sampling {len(sub)} active val windows (incl {len(hit_idx)} FDR<10% hits) x R=64 reads...", flush=True)

    fasta = Fasta(FASTA, as_raw=True, sequence_always_upper=True)
    dna_tensors = []
    at_masks = []
    for _, r in sub.iterrows():
        mid = (int(r["start"]) + int(r["end"])) // 2
        seq = str(fasta[r["chrom"]][mid - 1024 : mid + 1024])
        dna_tensors.append(dna_str_to_tensor(seq))
        s = np.frombuffer(seq[512:1536].encode(), dtype=np.uint8)
        at_masks.append((s == ord("A")) | (s == ord("T")))
    dna_all = torch.stack(dna_tensors, dim=0)
    at_all = np.stack(at_masks, axis=0)  # (N, 1024)
    core_mask = np.zeros(1024, dtype=bool)
    core_mask[512 - 150 : 512 + 151] = True

    R = 64
    B = 64
    res = {}
    for key, cond, w in [("f_w1", 0, 1.0), ("p_w1", 1, 1.0), ("f_w3", 0, 3.0), ("p_w3", 1, 3.0)]:
        win_means = np.zeros(len(sub), dtype=np.float64)
        core_means = np.zeros(len(sub), dtype=np.float64)
        for s0 in range(0, len(sub), B):
            s1 = min(s0 + B, len(sub))
            gen = torch.Generator(device="cuda").manual_seed(1000 + s0)
            out = model.sample(
                dna_all[s0:s1],
                reads_per_region=R,
                sample_steps=32,
                generator=gen,
                compute_dtype=torch.bfloat16,
                condition=cond,
                guidance_scale=w,
            ).cpu().numpy()
            acc = np.where(out == -1, -1, 1 - out)  # 1=accessible
            at_b = at_all[s0:s1][:, None, :]
            v = (acc != -1) & at_b
            win_means[s0:s1] = ((acc == 1) & v).sum((1, 2)) / np.maximum(v.sum((1, 2)), 1)
            vc = v & core_mask[None, None, :]
            core_means[s0:s1] = ((acc == 1) & vc).sum((1, 2)) / np.maximum(vc.sum((1, 2)), 1)
        res[key] = (win_means, core_means)
        print(f"  {key:5s}: global mean_win={win_means.mean():.4f}, mean_core={core_means.mean():.4f}", flush=True)

    for tag, fk, pk in [("w=1.0", "f_w1", "p_w1"), ("CFG w=3.0", "f_w3", "p_w3")]:
        fw, fc = res[fk]
        pw, pc = res[pk]
        sub[f"pred_dw_{tag}"] = pw - fw
        sub[f"pred_dc_{tag}"] = pc - fc
        sub[f"pred_dex_{tag}"] = (pc - pw) - (fc - fw)
        print(
            f"\n--- Sampled {tag} vs Observed b_m-matched (n={len(sub)}) ---\n"
            f"  Mean predicted shift: d_win={(pw - fw).mean():+.4f} (SD {(pw - fw).std():.4f}), "
            f"d_core={(pc - fc).mean():+.4f} (SD {(pc - fc).std():.4f}), "
            f"d_excess={( (pc-pw) - (fc-fw) ).mean():+.4f} (SD {( (pc-pw)-(fc-fw) ).std():.4f})"
        )
        obs_ex = (sub.mean_core1 - sub.mean_win1) - (sub.mean_core0 - sub.mean_win0)
        for subset_name, m in [
            ("ALL active", np.ones(len(sub), dtype=bool)),
            ("Excl 20q/8q domains", ~sub.in_dom.values),
            ("Top 20% open (excl dom)", (~sub.in_dom.values) & (0.5 * (sub.mean_core0 + sub.mean_core1) >= np.quantile(0.5 * (sub.mean_core0 + sub.mean_core1), 0.8))),
        ]:
            ok = m & sub.d_win_match.notna() & sub.d_core_match.notna() & obs_ex.notna()
            rw = pearsonr(sub.loc[ok, f"pred_dw_{tag}"], sub.loc[ok, "d_win_match"])
            rc = pearsonr(sub.loc[ok, f"pred_dc_{tag}"], sub.loc[ok, "d_core_match"])
            rex = pearsonr(sub.loc[ok, f"pred_dex_{tag}"], obs_ex[ok])
            rsex = spearmanr(sub.loc[ok, f"pred_dex_{tag}"], obs_ex[ok])
            print(
                f"  {subset_name:24s} (n={ok.sum():4d}): "
                f"r(d_win)={rw[0]:+.4f} (p={rw[1]:.2g})  "
                f"r(d_core)={rc[0]:+.4f} (p={rc[1]:.2g})  "
                f"r(d_excess)={rex[0]:+.4f} (p={rex[1]:.2g}, rho={rsex[0]:+.4f})"
            )

    # Cross-cluster cell-state shift (28 Ci_* clusters, excl domains)
    cons = np.load(CONS_NPZ, allow_pickle=True)
    names = list(cons["names"])
    ci_idx = [i for i, n in enumerate(names) if n.startswith("Ci_")]
    ci_names = [names[i] for i in ci_idx]
    mask_rows = np.zeros((len(sub), len(ci_idx)), dtype=bool)
    matched = np.zeros(len(sub), dtype=bool)
    for chrom in ["chr8", "chr20"]:
        cc = cons["chrom"] == chrom
        pos = cons["centre"][cc]
        cmask = cons["mask"][cc][:, ci_idx]
        sel = np.flatnonzero(sub.chrom.values == chrom)
        mids = ((sub.start.values[sel] + sub.end.values[sel]) // 2)
        idx = np.searchsorted(pos, mids)
        il = np.clip(idx - 1, 0, len(pos) - 1)
        ir = np.clip(idx, 0, len(pos) - 1)
        use = np.where(np.abs(pos[il] - mids) < np.abs(pos[ir] - mids), il, ir)
        near = np.abs(pos[use] - mids) <= 1057
        mask_rows[sel[near]] = cmask[use[near]]
        matched[sel[near]] = True

    ok_c = matched & (~sub.in_dom.values) & sub.d_core_match.notna().values
    n_ci = mask_rows.sum(1)
    obs_ex = ((sub.mean_core1 - sub.mean_win1) - (sub.mean_core0 - sub.mean_win0)).values
    print("\n--- Cross-cluster (28 Ci_* clusters) predicted vs observed shift (excl domains) ---")
    for tag in ("w=1.0", "CFG w=3.0"):
        obs_c, pred_c, obs_e, pred_e, cl_names = [], [], [], [], []
        for j, nm in enumerate(ci_names):
            s = ok_c & mask_rows[:, j] & (n_ci <= 20)
            if s.sum() >= 25:
                obs_c.append(sub.d_core_match.values[s].mean())
                pred_c.append(sub[f"pred_dc_{tag}"].values[s].mean())
                obs_e.append(obs_ex[s].mean())
                pred_e.append(sub[f"pred_dex_{tag}"].values[s].mean())
                cl_names.append(nm)
        rc = pearsonr(obs_c, pred_c)
        sc = spearmanr(obs_c, pred_c)
        re = pearsonr(obs_e, pred_e)
        se = spearmanr(obs_e, pred_e)
        print(
            f"  {tag:9s} (n_clusters={len(cl_names)}): "
            f"d_core r={rc[0]:+.3f} (p={rc[1]:.3g}, rho={sc[0]:+.3f})  |  "
            f"d_excess r={re[0]:+.3f} (p={re[1]:.3g}, rho={se[0]:+.3f})"
        )

    sub.to_csv(OUT_DIR / "sampled_diff_benchmark_2500.tsv", sep="\t", index=False)
    print(f"\nSaved per-region predictions to {OUT_DIR / 'sampled_diff_benchmark_2500.tsv'}", flush=True)


def main():
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    model = load_model_for_inference(CKPT, "cuda")
    part1_val_loss_decomp(model)
    part2_sampled_diff_benchmark(model)


if __name__ == "__main__":
    main()
