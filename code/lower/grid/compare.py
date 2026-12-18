"""Check logged diagnostic coverage, not rigorous integration."""
from pathlib import Path
from collections import Counter
import numpy as np
from atlas import nodes,slopes
import csv
g=nodes()
required=[(i,j) for i,a in enumerate(g) for j,b in enumerate(g[:i+1]) if max(abs(a),abs(b))>=.02]
assert len(required)==6993
prior=None
for n in (10,16,24):
 a=np.loadtxt(f'nodes{n}.csv',delimiter=',')
 assert np.all(np.isfinite(a)) and a.shape==(6993,5)
 assert (a[:,1:3]==np.array(required)).all()
 v=a[:,0]*(a[:,3]**2+a[:,4]**2)
 assert max(v)<0
 print(n,'max W',max(v),'max ratio',max(a[:,0]))
 if prior is not None:print('largest change in ratio',max(abs(prior-a[:,0])))
 prior=a[:,0]
for n in (10,24):
 with Path(f'sparse{n}.tsv').open() as fp:
  rows=list(csv.DictReader(fp,delimiter='\t'))
 assert [(int(s['i']),int(s['j'])) for s in rows]==required
 assert all(float(s['score'])<-.007 for s in rows)
 print(n,'selected combined support counts',dict(sorted(Counter(int(s['count']) for s in rows).items())))
