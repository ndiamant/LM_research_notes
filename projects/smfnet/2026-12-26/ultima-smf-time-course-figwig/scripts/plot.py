import os,csv
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
out=os.environ['OUT']
a=dict(np.load(out+'/audit.npz'))
site=np.isin(a['mask'],[67,71])
plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#b3c1cd','text.color':'#183448','axes.labelcolor':'#183448','xtick.color':'#425f70','ytick.color':'#425f70','pdf.fonttype':42})
fig,axs=plt.subplots(2,2,figsize=(12,8))
fig.subplots_adjust(left=.08,right=.965,top=.83,bottom=.14,hspace=.52,wspace=.23)
fig.text(.065,.935,'Ultima SMF    /    Read lengths and coverage',size=21,weight='bold')
fig.text(.065,.89,'320 stratified random windows of 1,024 bp across hg38 chromosomes 1–22 and X   •   All time-series libraries   •   MAPQ ≥ 30',size=11)
colors=['#53667c','#ca5e1b','#007a78']
def cdf(ax,x,label,color):
 v,c=np.unique(x,return_counts=True)
 ax.step(v,c.cumsum()*100/c.sum(),where='post',color=color,label=label+f'   ({np.median(x):,.0f})',lw=2)
def setup(ax,title,xlabel):
 ax.set_title(title,loc='left',fontweight='bold',pad=10)
 ax.set_xlabel(xlabel);ax.set_ylabel('Cumulative fraction (%)')
 ax.set_ylim(0,101);ax.grid(axis='y',color='#e6eaed');ax.set_axisbelow(True)
 ax.legend(loc='lower right',frameon=True,edgecolor='white',fontsize=9,title='Series (median)',title_fontsize=9)
for k,label,col in zip(['raw','t50q10','t75q10'],['Untrimmed','Trim 50','Trim 75'],colors):
 h=a['hist'+k].sum(0)
 cdf(axs[0,0],np.repeat(np.arange(len(h)),h),label,col)
 cdf(axs[0,1],a[k].ravel(),label,col)
 if k!='raw':
  h=a['hist'+k+'calls'].sum(0)
  cdf(axs[1,0],np.repeat(np.arange(len(h)),h),label,col)
for cell,col in zip(['GM12878','HEK293','HeLaS3','HepG2','K562'],['#007a78','#ca5e1b','#53667c','#943958','#7668b2']):
 x=np.concatenate([v[site] for k,v in a.items() if k.startswith(cell+'_') and k.endswith('q10site')])
 cdf(axs[1,1],x,cell,col)
for ax,title,xlabel,xlim in zip(axs.flat,['A    Genomic span per read','B    Pooled span depth per base','C    Callable cytosines per input read','D    Site depth within one condition, trim 75'],['Span (bp)','Overlapping molecules','C or T observations','Calls per strand-specific cytosine'],[400,3000,100,60]):
 ax.set_xlim(0,xlim);setup(ax,title,xlabel)
fig.text(.065,.064,'Trimmed reads use Q10 and exclude the 3 bases flanking each indel. Span runs from first to last callable cytosine. Panel C includes zero-call reads.',fontsize=9)
fig.text(.065,.037,'Panel B includes assembly gaps. Panel D pools replicates within each time point, then weights all 12 time points equally. Curves include all data before axis limits.',fontsize=9)
fig.savefig(out+'/coverage.pdf')
fig.savefig(out+'/coverage.png',dpi=130)
