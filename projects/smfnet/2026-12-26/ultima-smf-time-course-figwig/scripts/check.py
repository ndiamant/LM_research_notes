import os,json,numpy as np
from pathlib import Path
from figwig import FigWigReader
from data_preparation.ultima.convert import MOLECULE
out=Path(os.environ['OUT'])
folder=out/'merged'
pilot=Path(os.environ['PILOT'])
assert (pilot/'samples.tsv').read_bytes()==(folder/'samples.tsv').read_bytes()
meta=json.loads((folder/'chr21.meta.json').read_text())
def table(d):return np.memmap(d/'chr21.molecules.bin',dtype=MOLECULE,mode='r')
rows=table(folder)
assert len(rows)==meta['n_molecules']
assert np.all(rows['start'][1:]>=rows['start'][:-1])
assert np.all(rows['end']>rows['start'])
assert rows['lane'].max()<4096 and rows['sample_id'].max()<144
old=table(pilot)
idx=rows['start'].searchsorted(30010000)
assert np.array_equal(rows[:idx],old)
def read(d,lo,width,lanes):
 reader=FigWigReader(str(d/'chr21.fw'))
 return reader.read('chr21',[lo],width,tracks=lanes,n_jobs=2).reshape(len(lanes),width)
lanes=list(range(int(old['lane'].max())+1))
assert np.array_equal(read(pilot,30000000,10000,lanes),read(folder,30000000,10000,lanes))
depth=np.zeros(1000001,dtype=np.int32)
np.add.at(depth,rows['start'].clip(30000000,31000000)-30000000,1)
np.add.at(depth,rows['end'].clip(30000000,31000000)-30000000,-1)
v=depth.cumsum()[:-1]
assert v.max()==meta['peak_lanes']
summary={'molecules':len(rows),'libraries_with_reads':int(np.count_nonzero(np.bincount(rows['sample_id']))),'depth_percentiles_0_50_95_99_100':np.percentile(v,[0,50,95,99,100]).tolist(),'mean_depth':v.mean(),'sizes':{f.name:f.stat().st_size for f in folder.iterdir()},'pilot_matching_rows':len(old)}
print(summary)
(out/'summary.json').write_text(json.dumps(summary,indent=2)+'\n')
