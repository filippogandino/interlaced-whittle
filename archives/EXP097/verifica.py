from math import comb
from bisect import bisect_left
import pandas as pd,numpy as np
w=[sum(comb(k,j)*comb(198-k,99-j) for j in range(5))/comb(198,99) for k in range(199)]
a=pd.read_csv('risultati.csv');d=pd.read_csv('pannelli.csv');b=pd.read_csv('confronto93.csv')
n=q=0
for z in a.itertuples():
 if z.rho=='media' or z.scenario=='media':continue
 g=d[(d.rho==float(z.rho))&(d.metodo==z.metodo)&(d.scenario==z.scenario)].sort_values('replica')
 s=1 if z.alternativa=='concorde' else -1
 x=s*g['costante' if z.nullo=='C' else 'indipendente'].values
 t=sorted(x)
 for y,p,f in [(x,z.FP97,z.FP92),(s*g[z.alternativa].values,z.P97,z.P92)]:
  val=np.mean([w[199-bisect_left(t,v)-int(u>=v)] for u,v in zip(x,y)])
  assert abs(val-p)<1e-12
  assert abs(np.mean(y[99:]>sorted(x[:99])[-5])-f)<1e-12
 n+=1
 if z.nullo=='C' and z.metodo in ['Whittle_EWMA','split_EWMA']:
  v=b[(b.rho==z.rho)&(b.scenario==z.scenario)&(b.alternativa==z.alternativa)]
  assert abs(v['completa' if z.metodo=='Whittle_EWMA' else 'alternata'].item()-z.P97)<1e-12
  q+=1
assert n==384 and q==24
print(n,'potenze e FPR verificati per ciascuna procedura, EXP-092 e EXP-097;',q,'potenze EXP-093 confermate')
