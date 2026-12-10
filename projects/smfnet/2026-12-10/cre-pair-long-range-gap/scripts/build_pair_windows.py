"""Pair-dense 16 kb val windows: greedy cover of the val CRE pairs (cre_pairs.tsv; 2-15 kb, >= 50
molecules) by windows the loader keeps (>= 32 molecules covering 75% of the 16 kb SMF window).
Selection uses only positions and molecule counts, never the pairs' correlations.

Geometry (region_length 18498, model input 18432, dna_flank 1024): a BED interval centred at c gives
the scored window [c - 8192, c + 8192). Candidates per pair: the window starting 200 bp before its
first element, the one ending 200 bp after its second, and the one centred on the pair.

Usage: python build_pair_windows.py CRE_PAIRS.tsv OUT_DIR [MAX_WINDOWS]"""
import os
import sys
import numpy as np, pandas as pd
from smf_net.figwig_data import FigwigDataModuleConfig, FigwigSMFDataModule

W, HALF = 16384, 100
pairs_path, out, max_windows = sys.argv[1], sys.argv[2], int(sys.argv[3]) if len(sys.argv) > 3 else 1000
t = pd.read_csv(pairs_path, sep="\t")
starts = set()
for r in t.itertuples():
    for s in (r.p - 200, r.q + 200 - W, (r.p + r.q) // 2 - W // 2):
        starts.add((r.chrom, int(s)))
cand = pd.DataFrame(sorted(starts), columns=["chrom", "s"])
cand["c"] = cand.s + W // 2
bed = f"{out}/candidates.bed"
pd.DataFrame({"chrom": cand.chrom, "a": cand.c, "b": cand.c + 1, "name": cand.chrom + ":" + cand.c.astype(str),
              "cls": "active", "score": 0}).to_csv(bed, sep="\t", header=False, index=False)
F = "/scratch/users/diamant/fiberseq/GM12878"
cfg = FigwigDataModuleConfig(fasta_path="/scratch/groups/btrippe/ndiamant/reference/hg38.fa", figwig_dir=f"{F}/figwig",
                             regions_bed=bed, region_length=18498, model_input_length=18432, dna_flank=1024,
                             min_read_fraction=0.75, min_overlap=500, min_spanning_molecules=32)
ds = FigwigSMFDataModule(cfg).build_dataset(os.environ.get("CHROMS", "chr8,chr20").split(","), "val", False)
kept = set()
for name in ds.regions:  # chrom:{region_start+1}-{end}
    chrom, span = name.split(":"); rs = int(span.split("-")[0]) - 1
    kept.add((chrom, rs + 18498 // 2 - W // 2))
cand = cand[[(c, s) in kept for c, s in zip(cand.chrom, cand.s)]].reset_index(drop=True)
print(f"{len(starts)} candidate windows, {len(cand)} kept by the coverage rule")
members = []
for r in cand.itertuples():
    u = t[(t.chrom == r.chrom) & (t.p - HALF >= r.s) & (t.q + HALF <= r.s + W)]
    members.append(u.index.values)
covered = np.zeros(len(t), bool); chosen = []
while len(chosen) < max_windows:
    gains = np.array([(~covered[m]).sum() for m in members])
    i = int(gains.argmax())
    if gains[i] == 0: break
    covered[members[i]] = True; chosen.append(i)
sel = cand.iloc[chosen]
print(f"{len(sel)} windows cover {covered.sum()} of {len(t)} pairs ({int((t.n_molecules[covered] >= 75).sum())} with >= 75 molecules)")
pd.DataFrame({"chrom": sel.chrom, "a": sel.c, "b": sel.c + 1, "name": sel.chrom + ":" + sel.c.astype(str),
              "cls": "active", "score": 0}).sort_values(["chrom", "a"]).to_csv(f"{out}/pair_windows.bed", sep="\t", header=False, index=False)
