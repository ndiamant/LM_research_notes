import os
import numpy as np
S = os.environ.get("SMFNET_SCRATCH", ".")
d=np.load(f"{S}/bins.npz", allow_pickle=True)
enr,is_tss,chrom,start=d["enr"],d["is_tss"],d["chrom"],d["start"]
smf_dep,pol_dep,pol_rate=d["smf_dep"],d["pol_dep"],d["pol_rate"]
base=is_tss.mean()
print(f"baseline TSS-overlap rate for all bins: {100*base:.1f}%\n")
print(f"{'top N by Pol2 enr':>18} {'%% at CAGE TSS':>14} {'fold':>6}")
for n in (50,100,200,500,1000,2000,5000):
    idx=np.argsort(-enr)[:n]
    f=is_tss[idx].mean()
    print(f"{n:>18} {100*f:>13.1f}% {f/base:>6.2f}")
print("\n--- top 25 Pol2 bins ---")
print(f"{'chrom':6} {'start':>10} {'enr':>6} {'rate':>7} {'poldep':>7} {'smfdep':>7} {'TSS':>4}")
for i in np.argsort(-enr)[:25]:
    print(f"{chrom[i]:6} {start[i]:>10d} {enr[i]:>6.1f} {pol_rate[i]:>7.4f} "
          f"{pol_dep[i]:>7.0f} {smf_dep[i]:>7.0f} {'yes' if is_tss[i] else '-':>4}")
# are top bins just low-coverage noise?
idx=np.argsort(-enr)[:500]
print(f"\ntop-500 bins: median Pol2 depth {np.median(pol_dep[idx]):.0f} "
      f"vs genome median {np.median(pol_dep):.0f}")
print(f"top-500 bins: median SMF depth  {np.median(smf_dep[idx]):.0f} "
      f"vs genome median {np.median(smf_dep):.0f}")
