from math import comb
import pandas as pd,numpy as np
from bisect import bisect_left
d=pd.read_csv('pannelli.csv')
w=[sum(comb(k,j)*comb(198-k,99-j) for j in range(5))/comb(198,99) for k in range(199)]
assert abs(sum(w)/199-.05)<1e-14
n=0
for row in pd.read_csv('risultati.csv').itertuples():
 if row.rho=='alto' or row.scenario=='media':continue
 for m,p in [('Whittle_EWMA',row.completa),('split_EWMA',row.alternata)]:
  g=d[(d.rho==float(row.rho))&(d.scenario==row.scenario)&(d.metodo==m)]
  s=1 if row.alternativa=='concorde' else -1
  x=s*g.costante.to_numpy()
  a=sorted(x)
  v=[w[199-bisect_left(a,y)-int(xx>=y)] for xx,y in zip(x,s*g[row.alternativa])]
  assert abs(np.mean(v)-p)<1e-12
  n+=1
print(n,'potenze verificate')
