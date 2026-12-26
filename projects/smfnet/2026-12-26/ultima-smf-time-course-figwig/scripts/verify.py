from data_preparation.ultima.convert import MOLECULE,decode
from figwig import FigWigReader
import numpy as np,os,subprocess as sp,csv,re
from collections import Counter
from pathlib import Path
out=Path(os.environ['OUT'])/'merged'
tab=np.memmap(out/'chr21.molecules.bin',dtype=MOLECULE,mode='r')
left,right=int(tab['start'].min()),int(tab['end'].max())
reader=FigWigReader(str(out/'chr21.fw'))
mat=reader.read('chr21',[left],right-left,tracks=list(range(int(tab['lane'].max())+1)),n_jobs=2).reshape(-1,right-left)
ref=''.join(sp.check_output(['samtools','faidx',os.environ['GROUP_SCRATCH']+'/ndiamant/reference/hg38.fa',f'chr21:{left+1}-{right}'],text=True).splitlines()[1:]).upper()
manifest=list(csv.DictReader((out/'samples.tsv').open(),delimiter='\t'))
for trim,cut,radius in [(0,0,0),(50,10,3),(75,10,3),(25,20,3)]:
 got=Counter();counts=[0,0]
 lookup=decode(np.arange(256),trim=trim,min_quality=cut,mask_radius=radius)
 for a,z,l,s,r in tab:
  a=int(a);z=int(z)
  v=lookup[mat[l,a-left:z-left].astype('uint8')]
  got[int(s),a,z,bool(r),v.tobytes()]+=1
  counts[0]+=int((v>=0).sum());counts[1]+=int((v==1).sum())
 if trim==0:
  alignments=[]
  for sample in manifest:
   data=sp.check_output(['samtools','view','-F','3844','-q','30',sample['bam'],'chr21:30000001-30010000'],text=True)
   for line in data.splitlines():
    x=line.split('\t');a=int(x[3])-1;p=a;q=0;read=x[9];rev=bool(int(x[1])&16)
    ranges=[];gaps=set()
    for m,op in re.findall(r'(\d+)([A-Z=])',x[5]):
     m=int(m)
     if op in 'M=X':ranges.append((p,q,m))
     if op in 'ID':gaps.update(range(q-3,q+3+(m if op=='I' else 0)))
     if op in 'MDN=X':p+=m
     if op in 'MIS=X':q+=m
    obs=[]
    for j,i,m in ranges:
     for h in range(m):
      if ref[j+h-left]!=('G' if rev else 'C'):continue
      idx=i+h;b=read[idx]
      if b not in ('GA' if rev else 'CT'):continue
      obs.append((j+h-a,int(b in 'AT'),ord(x[10][idx])-33,idx if rev else len(read)-1-idx,idx in gaps))
    alignments.append((int(sample['sample_id']),a,p,rev,obs))
 for s,a,z,r,obs in alignments:
  calls=bytearray([255])*(z-a)
  for pos,v,bq,tail,gap in obs:
   if bq>=cut and tail>=trim and not (radius and gap):calls[pos]=v
  got[s,a,z,r,bytes(calls)]-=1
 assert not any(got.values()),sum(abs(v) for v in got.values())
 print(trim,cut,radius,len(alignments),counts,flush=True)
