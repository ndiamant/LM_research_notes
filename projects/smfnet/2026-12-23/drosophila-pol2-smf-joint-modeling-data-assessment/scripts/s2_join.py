import os
S = os.environ.get("SMFNET_SCRATCH", ".")
MAIN=["chr2L","chr2R","chr3L","chr3R","chr4","chrX"]
def load(p):
    d={}
    for line in open(p):
        f=line.rstrip("\n").split("\t")
        if f[0] not in MAIN: continue
        ns=float(f[2]); d[(f[0],int(f[1]))]=(float(f[3])/ns if ns>0 else 0.0)
    return d
smf=load(f"{S}/s2_smf_bins.tsv"); pol=load(f"{S}/s2_pol2_bins.tsv")
keys=sorted(set(smf)&set(pol))
print(f"bins present in both: {len(keys)}")
print(f"{'chrom':6} {'bins':>7} {'SMFdep':>7} {'Pol2dep':>8} {'usable>=50x':>12} {'%':>7}")
T=O=0
for c in MAIN:
    k=[x for x in keys if x[0]==c]
    ok=[x for x in k if smf[x]>=50 and pol[x]>=50]
    T+=len(k); O+=len(ok)
    sd=sum(smf[x] for x in k)/len(k); pd=sum(pol[x] for x in k)/len(k)
    print(f"{c:6} {len(k):7d} {sd:7.0f} {pd:8.0f} {len(ok):12d} {100*len(ok)/len(k):6.1f}%")
print(f"{'TOTAL':6} {T:7d} {'':7} {'':8} {O:12d} {100*O/T:6.1f}%  = {O*1024/1e6:.1f} Mb")
