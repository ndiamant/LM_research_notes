import os, numpy as np, csv, collections
out=os.environ['OUT']
a=dict(np.load(out+'/audit.npz'));mask=a['mask'];good=mask!=78;site=(mask==67)|(mask==71)
assert len(a['labs'])>=143
print('libraries',len(a['labs']),'N',1-good.mean(),'no sequence',sum(~good.any(1)))
rng=np.random.default_rng(53)
boot=rng.integers(0,len(mask),(3000,len(mask)))
def ci(x):
 return np.round(np.percentile(x[boot].mean(1),[2.5,97.5]),3)
P=[1,5,10,25,50,75,90,95,99,100]
with open(out+'/distributions.tsv','w') as fo:
 def emit(*x):print(*x,sep='\t',file=fo);print(*x)
 emit('metric','n','mean',*['p'+str(p) for p in P])
 def stats(k,x):
  emit(k,x.size,round(x.mean(),2),*np.round(np.percentile(x,P),2).tolist())
 for k in ['length','raw','t50q10','t50q10calls','t75q10','t75q10calls']:
  h=a['hist'+k].sum(0); x=np.repeat(np.arange(len(h)),h);stats('hist_'+k,x)
  if 'calls' in k:print(k,'fraction >=1,3,5,10,20',*[round((x>=i).mean(),4) for i in [1,3,5,10,20]])
  else:print(k,'fraction >=100,150,200,250,500',*[round((x>=i).mean(),4) for i in [100,150,200,250,500]])
 for k in ['raw','t50q10','t75q10']:
  v=a[k];stats(k+'_depth',v.ravel());stats(k+'_depth_nonN',v[good]);stats(k+'_per_region',v.mean(1))
  print(k,'coverage interval',ci(v.mean(1)),'over 512,1024,2048 and lost fractions',[(round((v>n).mean(),4),round((v-n).clip(0).sum()/v.sum(),4)) for n in [512,1024,2048]])
  if k=='raw':continue
  c=a[k+'site'];assert np.all(c<=v) and not np.any(c[~site])
  stats(k+'_calls_site',c[site])
  for suffix in ['','3','10']:stats(k+'_win'+suffix,a['count'+k+suffix].sum(0))
  mult=3031042417/1024/1e9
  starts=a['count'+k+'start'].sum(0)
  assert starts.sum()==a['hist'+k].sum()
  print('predicted billion',starts.mean()*mult,ci(starts*mult))
  print('max row',v.max(1).argmax(),'zero windows',sum(v.max(1)==0))
 for cell in ['GM12878','HEK293','HeLaS3','HepG2','K562']:
  keys=[k for k in a if k.startswith(cell+'_') and k.endswith('q10site')]
  assert len(keys)==12
  x=np.array([a[k][site] for k in keys])
  stats(cell+'_site',x.ravel())
  print('pct zero, <3, <10',*[round((x<n).mean(),4) for n in (1,3,10)])
  ix=np.array([cell in l for l in a['labs']]);g=collections.defaultdict(list)
  for r in np.flatnonzero(ix):g[a['labs'][r].split('_')[2]].append(r)
  stats(cell+'_win10',np.array([a['countt75q1010'][i].sum(0) for i in g.values()]).ravel())
q=collections.defaultdict(lambda:np.zeros(4,np.int64)); libs=collections.defaultdict(dict)
for row in list(csv.reader(open(out+'/qc.tsv'),delimiter='\t'))[1:]:
 name,cell,t,rep,k=row[:5]; vals=np.array(row[5:],int)
 for key in [0,int(t)]:q[key,k]+=vals
 libs[name][k]=vals
def pct(x,y):return round(x*100/max(1,y),4)
with open(out+'/filters.tsv','w') as fo:
 print('seconds filter retention_pct conversion_pct mismatch_pct'.replace(' ','\t'),file=fo)
 for (t,k),(n,y,b,e) in sorted(q.items()):
  row=[t or 'all',k,pct(n,q[t,'all'][0]),pct(y,n),pct(e,b)]
  print(*row,sep='\t',file=fo)
  if t in [0,10,900]:print(*row)
print('reads overlapping',a['countraw'].sum())
for k,l in [('near','far'),('last20','first20'),('last0','first0')]:
 for t in ['10s','15min']:
  pairs=[(v[k],v[l]) for name,v in libs.items() if '_'+t+'_' in name]
  print(k,t,sum(x[1]*y[0]>y[1]*x[0] for x,y in pairs),len(pairs))

# Reproduce the time strata originally calculated separately from audit.npz.
with open(out+'/by_time.tsv','w') as fo:
    w=csv.writer(fo,delimiter='\t',lineterminator='\n')
    w.writerow('time n median_raw median_trim50 median_trim75 median_calls75 frac_ge10 median_site_depth_across_cells'.split())
    for t in '10s 20s 30s 45s 60s 90s 2min 3min 5min 7min 10min 15min'.split():
        ix=['_'+t+'_' in label for label in a['labs']]
        vals=[]
        for k in ['length','t50q10','t75q10','t75q10calls']:
            h=a['hist'+k][ix].sum(0)
            vals.append(int(np.searchsorted(h.cumsum(),h.sum()/2)))
        ts=int(t.rstrip('smin'))*(60 if 'min' in t else 1)
        depth=sum(v for k,v in a.items() if k.endswith('_'+str(ts)+'_t75q10site'))
        w.writerow([t,sum(ix),*vals,round(h[10:].sum()/h.sum(),3),np.median(depth[site])])
