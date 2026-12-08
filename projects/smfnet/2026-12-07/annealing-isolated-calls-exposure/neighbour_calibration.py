"""Where does the masked models' excess of isolated accessible calls come from: the conditionals on
real reads, or compounding over the model's own calls during sampling?

Fiber-seq val reads (2 kb windows, chr8/chr20; the dataset's 32 reads per region; seeded per region).
Neighbours of a called site are the read's previous and next called sites. 1 = occupied.

Part 1, calibration on real context (one forward pass). Training noise (low-discrepancy noise level
per read, a mask per site). For masked called sites whose two neighbours are visible, the mean
predicted P(accessible) vs the real accessible rate, by neighbour class (11 = both occupied,
00 = both accessible, mixed) and noise-level bin; also the log loss.

Part 2, inpainting. Real reads masked at level t (each called site masked with prob 1 - alpha_t);
the masked called sites are filled with the 32-step sampler from step (1 - t) * 32 (tau-leap
steps as SMFNet.sample, bf16), only called sites generated (donated missingness). At filled sites
with both neighbours called: the isolated-accessible rate (neighbours 1, site 0), the
isolated-occupied rate (0, 1, 0), the switch rate to the next called site, and the accessible
fraction, in the completed read vs the real read at the same sites. t = 1 is full generation.

Writes per-(checkpoint, region) sums to --out (TSV). Usage:
  neighbour_calibration.py --out OUT.tsv --regions N NAME=CKPT ...
"""
import argparse, os, sys
import numpy as np, pandas as pd, torch, torch.nn.functional as F

sys.path.insert(0, os.environ["SCRATCH"] + "/smfnet_figwig/coupling")
from short_range_coupling import dataset_for  # noqa: E402
from smf_net.data import dna_tensor_to_one_hot  # noqa: E402
from smf_net.diffusion_schedule import MASK_TOKEN  # noqa: E402
from smf_net.model import load_model  # noqa: E402

T_EDGES = (0.0, 0.2, 0.4, 0.6, 0.8, 1.0)
STARTS = (0.125, 0.25, 0.5, 0.75, 1.0)
STEPS = 32


def neighbours(called):
    """Indices of each site's previous and next called site (-1 / L if none), (B, R, L)."""
    L = called.shape[-1]
    ar = torch.arange(L, device=called.device).expand_as(called)
    last = torch.cummax(torch.where(called, ar, -1), dim=-1).values
    prev = torch.cat([torch.full_like(last[..., :1], -1), last[..., :-1]], dim=-1)
    first = torch.flip(torch.cummin(torch.flip(torch.where(called, ar, L), [-1]), dim=-1).values, [-1])
    nxt = torch.cat([first[..., 1:], torch.full_like(first[..., :1], L)], dim=-1)
    return prev, nxt


def at(x, idx):
    L = x.shape[-1]
    return x.gather(-1, idx.clamp(0, L - 1))


@torch.no_grad()
def score_checkpoint(name, ckpt, dataset, args):
    model = load_model(ckpt).cuda().eval()
    model.cfg.variable_input_length = True
    flank, length = model.cfg.cnn_config.dna_flank, model.cfg.input_length
    offset = dataset.centred_offset(length)
    rows = []
    for start in range(0, len(dataset), args.batch_size):
        idx = list(range(start, min(start + args.batch_size, len(dataset))))
        items = []
        for i in idx:
            g = torch.Generator(); g.manual_seed(i)
            items.append(dataset.get_item(i, offset, g))
        x0 = torch.stack([it.smf for it in items])[..., flank:length - flank].long().cuda()
        dna = dna_tensor_to_one_hot(torch.stack([it.dna for it in items])).cuda()
        with model._autocast_context(torch.bfloat16):
            dna_embed = model.model.dna_encoder(dna)

        def logits_of(x_in):
            with model._autocast_context(torch.bfloat16):
                out = model._predict(model._encode_smf_tokens(x_in), dna, None, dna_embed=dna_embed)
            return out.float().squeeze(2)

        called = x0 != -1
        prev, nxt = neighbours(called)
        has_both = called & (prev >= 0) & (nxt < x0.shape[-1])
        bsz, reads, L = x0.shape
        out = {}
        g = torch.Generator(device="cuda").manual_seed(1_000_003 + start)

        # Part 1: calibration on real context.
        base = torch.linspace(0, 1 - 1 / reads, steps=reads, device="cuda")
        t = (base + torch.rand(bsz, 1, device="cuda", generator=g)) % 1
        keep = called & (torch.rand(x0.shape, device="cuda", generator=g)
                         < model.schedule.alpha_t(t.float())[..., None])
        x_t = torch.where(keep, x0, MASK_TOKEN)
        p_acc = 1 - torch.sigmoid(logits_of(x_t))
        y_acc = (x0 == 0).float()
        vis = has_both & ~keep & at(keep, prev) & at(keep, nxt)
        lv, rv = at(x0, prev), at(x0, nxt)
        classes = {"11": (lv == 1) & (rv == 1), "00": (lv == 0) & (rv == 0), "mixed": lv != rv}
        tb = torch.bucketize(t, torch.tensor(T_EDGES[1:-1], device="cuda"))[..., None].expand_as(x0)
        ll = -(y_acc * p_acc.clamp_min(1e-6).log() + (1 - y_acc) * (1 - p_acc).clamp_min(1e-6).log())
        for cname, cmask in classes.items():
            for k in range(len(T_EDGES) - 1):
                w = (vis & cmask & (tb == k)).float()
                key = f"cal_{cname}_t{T_EDGES[k]:.1f}"
                out[key + "_n"] = (w).sum((1, 2))
                out[key + "_p"] = (p_acc * w).sum((1, 2))
                out[key + "_y"] = (y_acc * w).sum((1, 2))
                out[key + "_ll"] = (ll * w).sum((1, 2))

        # Part 2: inpainting from level t.
        for t0 in STARTS:
            s0 = int(round((1 - t0) * STEPS))
            keep = called & (torch.rand(x0.shape, device="cuda", generator=g)
                             < model.schedule.alpha_t(torch.tensor(t0, device="cuda")))
            x = torch.where(keep, x0, MASK_TOKEN)
            for step in range(s0, STEPS):
                x = model.tau_leap_sample_step(step, valid_mask=called, x_t=x, model_logits=logits_of(x)[:, :, None],
                                               sample_steps=STEPS, generator=g)
            filled = called & ~keep
            sites = filled & has_both
            for tag, xc in (("gen", x), ("real", x0)):
                l, c, r = at(xc, prev), xc, at(xc, nxt)
                w = sites.float()
                key = f"inp{t0}_{tag}"
                out[key + "_n"] = w.sum((1, 2))
                out[key + "_iso0"] = (((l == 1) & (c == 0) & (r == 1)).float() * w).sum((1, 2))
                out[key + "_iso1"] = (((l == 0) & (c == 1) & (r == 0)).float() * w).sum((1, 2))
                out[key + "_switch"] = (((c != r)).float() * w).sum((1, 2))
                out[key + "_acc"] = (((c == 0)).float() * w).sum((1, 2))
        for b, region in enumerate(idx):
            rows.append({"checkpoint": name, "region": region, **{k: float(v[b]) for k, v in out.items()}})
        print(f"{name}: {start + len(idx)}/{len(dataset)} regions", flush=True)
    del model
    torch.cuda.empty_cache()
    return rows


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    ap.add_argument("--regions", type=int, default=2000)
    ap.add_argument("--batch-size", type=int, default=16)
    ap.add_argument("checkpoints", nargs="+", help="NAME=CKPT")
    args = ap.parse_args()
    dataset = dataset_for("2kb", args.regions)
    rows = []
    for spec in args.checkpoints:
        name, ckpt = spec.split("=", 1)
        rows += score_checkpoint(name, ckpt, dataset, args)
        pd.DataFrame(rows).to_csv(args.out, sep="\t", index=False)
    print("wrote", args.out, flush=True)
