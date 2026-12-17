"""Element embeddings for the supervised pair-coupling test (2026-12-17). For every element centre in the
given CRE pair tables: an 18,432 bp window centred on it through flow e25's frozen AlphaGenome trunk, then
- ag1:  1 bp map (768 ch), mean over +-100 bp (the element itself)
- ag16: 16 bp map (1280 ch), mean over +-100 bp
- ag64: 64 bp map (1536 ch), mean over +-1 kb (local context)
- smf:  SMFNet's own trained DNA projection at 1 bp (512 ch), mean over +-100 bp
Incremental: keeps the elements already in OUT.
Usage: python embed.py OUT.npz PAIRS.tsv [PAIRS.tsv ...]"""

import os
import sys

import numpy as np
import pandas as pd
import pyfaidx
import torch

from smf_net.data import dna_str_to_tensor, dna_tensor_to_one_hot
from smf_net.model import load_model

CK = "/scratch/users/diamant/smf_models/GM12878_fiberseq_figwig_16kb_flank1024_alphagenome_unet_attn_muon_ema_k9_dilated_recipe85_25ep_b2095_flow/periodic/epoch24.ckpt"
out, tables = sys.argv[1], sys.argv[2:]
keys = set()
for path in tables:
    t = pd.read_csv(path, sep="\t", usecols=["chrom", "p", "q"])
    keys |= {f"{c}:{p}" for c, p in zip(t.chrom, t.p)} | {f"{c}:{q}" for c, q in zip(t.chrom, t.q)}
have = {}
if os.path.exists(out):
    z = np.load(out, allow_pickle=True)
    have = {k: i for i, k in enumerate(z["keys"])}
    old = {n: z[n] for n in ("ag1", "ag16", "ag64", "smf")}
todo = sorted(keys - have.keys())
print(f"{len(keys)} elements, {len(todo)} to embed", flush=True)

model = load_model(CK).cuda().eval()
enc = model.model.dna_encoder
L = model.cfg.input_length
fa = pyfaidx.Fasta("/scratch/groups/btrippe/ndiamant/reference/hg38.fa")


def window(key):
    chrom, pos = key.split(":")
    pos, n = int(pos), len(fa[chrom])
    lo, hi = pos - L // 2, pos + L // 2
    seq = str(fa[chrom][max(lo, 0) : min(hi, n)])
    return "N" * max(0, -lo) + seq + "N" * max(0, hi - n)


res = {"ag1": [], "ag16": [], "ag64": [], "smf": []}
mid = L // 2
B = 16
with torch.no_grad():
    for s in range(0, len(todo), B):
        batch = todo[s : s + B]
        dna = torch.stack([dna_str_to_tensor(window(k)) for k in batch]).cuda()
        one_hot = dna_tensor_to_one_hot(dna).to(device="cuda", dtype=model.dtype)
        with model._autocast_context(torch.bfloat16):
            feats = enc.alphagenome(one_hot, no_grad_stages=enc.frozen_stages, channels_last=True)
            proj = enc.project_channels_last(feats)
        res["ag1"].append(feats[0][:, mid - 100 : mid + 100].float().mean(1).cpu())
        res["ag16"].append(feats[4][:, (mid - 100) // 16 : (mid + 100) // 16].float().mean(1).cpu())
        res["ag64"].append(feats[6][:, (mid - 1000) // 64 : (mid + 1000) // 64].float().mean(1).cpu())
        # SMFNet's projection is channels-first over the SMF length (input minus the flanks)
        p0 = proj[0]
        c0 = p0.shape[-1] // 2
        res["smf"].append(p0[:, :, c0 - 100 : c0 + 100].float().mean(-1).cpu())
        if s % (B * 100) == 0:
            print(s, flush=True)
new = {n: torch.cat(v).numpy().astype(np.float16) if v else None for n, v in res.items()}
if have:
    keys_all = list(have) + todo
    arrays = {n: np.concatenate([old[n]] + ([new[n]] if new[n] is not None else [])) for n in new}
else:
    keys_all = todo
    arrays = new
np.savez(out, keys=np.array(keys_all), **arrays)
print("saved", len(keys_all), {n: a.shape for n, a in arrays.items()})
