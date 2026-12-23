from math import comb
from bisect import bisect_left
import pandas as pd,numpy as np
w=[sum(comb(k,j)*comb(198-k,99-j) for j in range(5))/comb(198,99) for k in range(199)]
a=pd.read_csv('curve.csv')
d=pd.read_csv('repliche.csv')
r93=pd.read_csv('ref93.csv');r97=pd.read_csv('ref97.csv')
lookup=a.set_index(['rho','scenario','metodo','alternativa','delta']).potenza
n=q=0
for (r,s,m,de),g in d.groupby(['rho','scenario','metodo','delta']):
 for sign,alt in [(1,'concorde'),(-1,'discorde')]:
  x=sign*g.costante.to_numpy()
  y=sign*g[alt].to_numpy()
  t=sorted(x)
  v=np.mean([w[199-bisect_left(t,b)-int(a>=b)] for a,b in zip(x,y)])
  assert abs(v-lookup[str(r),s,m,alt,de])<1e-12
  n+=1
  if de==.02:
   if m=='VAR_EWMA':
    if r<.9:continue
    val=r97[(r97.rho==str(r))&(r97.scenario==s)&(r97.alternativa==alt)].P97.item()
   else:
    val=r93[(r93.rho==str(r).removesuffix('.0'))&(r93.scenario==s)&(r93.alternativa==alt)]['completa' if m=='Whittle_EWMA' else 'alternata'].item()
   assert abs(v-val)<1e-12
   q+=1
print(n,'potenze ricalcolate,',q,'confronti confermati')
assert n==756 and q==84
