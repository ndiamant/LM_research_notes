import os,glob,subprocess as sp, re,csv
from concurrent.futures import ProcessPoolExecutor
import numpy as np
out=os.environ['OUT']
files=sorted(glob.glob(os.environ['RUN']+'/*_SMF_*bam'))
assert len(files)==144
ref=os.environ['GROUP_SCRATCH']+'/ndiamant/reference/hg38.fa'
def call(*args):return sp.check_output(['samtools',*args],text=True)
W=1024;N=320
chrom=['chr'+str(i) for i in range(1,23)]+['chrX']
sizes={l.split()[0]:int(l.split()[1]) for l in open(ref+'.fai')}
total=sum(sizes[c] for c in chrom)
rng=np.random.default_rng(7313)
# Stratified by equal lengths of concatenated reference
ends=np.cumsum([sizes[c] for c in chrom])
windows=[]
for p in ((np.arange(N)+rng.random(N))*total/N).astype(int):
 j=np.searchsorted(ends,p,side='right');c=chrom[j];x=int(p-ends[j]+sizes[c])
 assert x>=1500 and x+W+1500<sizes[c]
 windows.append((c,x))
assert all(c!=d or b-a>5000 for (c,a),(d,b) in zip(windows,windows[1:]))
regions=[f'{c}:{x+1}-{x+W}' for c,x in windows]
seq=[''.join(z.splitlines()[1:]).upper() for z in call('faidx',ref,*[f'{c}:{x-1499}-{x+W+1500}' for c,x in windows]).split('>')[1:]]
assert all(len(z)==W+3000 for z in seq)
grid={(c,p):j for j,(c,x) in enumerate(windows) for p in range((x-1500)//2000,(x+W)//2000+1)}
tab=str.maketrans('ACGT','TGCA')
pat=re.compile(r'(\d+)([A-Z=])')
def analyze(f):
 name=os.path.basename(f).split('.')[0];cell,t,rep=name.split('-')[-1].replace('_SMF_','_').split('_')
 t=int(t.rstrip('smin'))*(60 if t.endswith('min') else 1)
 data=call('view','-M','-F','3844','-q','30',f,*regions)
 refs=[];reads=[];quals=[];idx=[];cy=[];dist=bytearray();meta=[];ind=[]
 for line in data.splitlines():
  x=line.split('\t');c=x[2];p=int(x[3])-1;j=grid[c,p//2000];a=p-windows[j][1];s=seq[j];p=a+1500
  rev=bool(int(x[1])&16);L=len(x[9]);q=0;gaps=[];parts=[]
  assert ('YD:Z:r' if rev else 'YD:Z:f') in x
  for m,op in pat.findall(x[5]):
   m=int(m)
   if op in 'M=X':parts.append((p,q,m))
   if op in 'ID':gaps.extend([q-1,q+(m if op=='I' else 0)])
   if op in 'MDN=X':p+=m
   if op in 'MIS=X':q+=m
  assert 0<=a+1500 and p<=len(s) and q==L
  rid=len(meta);meta.append((j,a,p-1500,L,rev))
  d=bytearray([11])*L
  for g in gaps:
   for k in range(max(0,g-3),min(L,g+4)):d[k]=min(d[k],abs(k-g))
  for p,q,m in parts:
   refs.append(s[p:p+m].translate(tab) if rev else s[p:p+m]);reads.append(x[9][q:q+m].translate(tab) if rev else x[9][q:q+m]);quals.append(x[10][q:q+m]);dist.extend(d[q:q+m])
   idx.append((rid,p-1500,q,m))
 if not meta:return name,cell,t,rep,None
 j,start,stop,L,rev=np.array(meta,np.int32).T
 rid,p,q,m=np.array(idx,np.int32).T
 u=np.repeat(np.arange(len(m),dtype=np.int32),m)
 shift=np.arange(len(u),dtype=np.int32)-np.repeat(np.cumsum(m,dtype=np.int32)-m,m)
 pos=p[u]+shift;cycle=q[u]+shift;id=rid[u]
 cycle=np.where(rev[id],L[id]-1-cycle,cycle);end=L[id]-1-cycle
 r,b,Q=[np.frombuffer(''.join(z).encode(),'u1') for z in (refs,reads,quals)]
 d=np.frombuffer(dist,'u1');C=r==67;T=b==84;ok=C&(T|(b==67));other=~C&(r!=78)&(b!=78)
 inside=(pos>=0)&(pos<W);Q=Q-33
 other&=inside;err=other&(r!=b)
 rows={};hist={};depth={};counts={}
 base=j*(W+1)
 def span(k,a,z,keep):
  keep=keep&(z>0)&(a<W)
  depth[k]=(np.bincount((base+a.clip(0,W))[keep],minlength=N*(W+1))-np.bincount((base+z.clip(0,W))[keep],minlength=N*(W+1))).reshape(N,W+1)[:,:W].cumsum(1,dtype=np.int32)
  counts[k]=np.bincount(j[keep],minlength=N)
 def histo(k,v):hist[k]=np.bincount(v,minlength=1501)
 anchor=(start>=0)&(start<W)
 span('raw',start,stop,start<stop)
 histo('length',L[anchor]);histo('raw', (stop-start)[anchor])
 def qc(k,y):
  a=y&inside&ok
  rows[k]=[int(a.sum()),int((a&T).sum()),int((y&other).sum()),int((y&err).sum())]
 qc('all',inside);qc('q20',Q>=20)
 for k,h in [('first',cycle<75),('last',end<75)]:
  for cut in (0,20):qc(k+str(cut),h&(L[id]>=200)&(Q>=cut)&(d>=3))
 qc('near',(Q>=20)&(d<3));qc('far',(Q>=20)&(d>=3))
 for trim in (50,75):
  for cutoff in (0,10,20):
   k=f't{trim}q{cutoff}';y=(end>=trim)&(Q>=cutoff)&(d>=3);qc(k,y)
   if cutoff!=10:continue
   a=y&ok;ids=id[a];pp=pos[a]
   n=np.bincount(ids,minlength=len(j));valid=n>0
   lo=np.zeros(len(j),np.int32);hi=lo.copy()
   ix=n.cumsum()[valid];lo[valid]=pp[ix-n[valid]];hi[valid]=pp[ix-1]+1
   span(k,lo,hi,valid);histo(k,(hi-lo)[anchor&valid]);histo(k+'calls',n[anchor])
   h=a&inside
   depth[k+'site']=np.bincount(j[id[h]]*W+pos[h],minlength=N*W).reshape(N,W).astype(np.int32)
   counts[k+'3']=np.bincount(j[np.bincount(id[h],minlength=len(j))>=3],minlength=N)
   counts[k+'10']=np.bincount(j[np.bincount(id[h],minlength=len(j))>=10],minlength=N)
   counts[k+'start']=np.bincount(j[anchor&valid],minlength=N)
 return name,cell,t,rep,(rows,hist,depth,counts)

if __name__=='__main__':
 print('bases',total,'windows',N,flush=True)
 with open(out+'/windows.bed','x') as fo:
  for c,x in windows:print(c,x,x+W,sep='\t',file=fo)
 acc={};labs=[];mask=np.frombuffer(''.join(s[1500:1500+W] for s in seq).encode(),'u1').reshape(N,W)
 with open(out+'/qc.tsv','x') as fo, ProcessPoolExecutor(3) as ex:
  w=csv.writer(fo,delimiter='\t');w.writerow('library cell seconds rep filter callable converted other mismatches'.split())
  for i,(name,cell,t,rep,result) in enumerate(ex.map(analyze,files)):
   if result is None:print('empty',name);continue
   rows,hist,depth,counts=result;labs.append(name)
   for k,v in rows.items():w.writerow([name,cell,t,rep,k,*v])
   for k,v in depth.items():
    if k not in acc:acc[k]=np.zeros_like(v)
    acc[k]+=v
    if k in ['t75q10','t75q10site']:
     key=cell+'_'+str(t)+'_'+k
     if key not in acc:acc[key]=np.zeros_like(v,dtype=np.uint16)
     acc[key]+=v.astype(np.uint16)
   for k,v in {**{'hist'+k:v for k,v in hist.items()},**{'count'+k:v for k,v in counts.items()}}.items():acc.setdefault(k,[]).append(v)
   if i%36==0:print(i,name,flush=True)
 np.savez_compressed(out+'/audit.npz',mask=mask,labs=labs,**acc)
 print('done',len(labs))
