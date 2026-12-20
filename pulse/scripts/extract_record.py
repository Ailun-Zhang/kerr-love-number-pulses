"""Keep the aligned trace and unit reference used in the residual-pulse plot."""
import csv
from pathlib import Path
import numpy as np
d=Path(__file__).resolve().parents[1]/'build'/'data'
with (d/'waveforms.csv').open(encoding='utf8') as f:
    a=np.asarray([[float(r[k]) for k in ('v','C','unit')] for r in csv.DictReader(f)
                  if r['profile']=='broad' and int(r['spin_offset'])==0 and int(r['L'])==65536])
assert a.shape==(1179,3) and np.all(np.diff(a[:,0])>0)
np.savetxt(d/'nullwave.csv',a,delimiter=',',header='v,C,unit',comments='')

