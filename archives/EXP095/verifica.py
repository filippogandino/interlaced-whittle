from math import comb
from bisect import bisect_left
import pandas as pd,numpy as np,sys
from pathlib import Path
out=Path(sys.argv[1] if len(sys.argv)>1 else 'risultati')
w=[sum(comb(k,j)*comb(198-k,99-j) for j in range(5))/comb(198,99) for k in range(199)]
def p(x,y):
 a=sorted(x)
 return np.mean([w[199-bisect_left(a,v)-int(u>=v)] for u,v in zip(x,y)])
d=pd.read_csv(out/'repliche.csv',dtype={'caso':str})
t=pd.read_csv(out/'sintesi.csv',dtype={'caso':str})
b=pd.read_csv('riferimento93.csv')
n=q=0
for (r,s,m),g in d.groupby(['rho','scenario','metodo']):
 a=t[(t.rho==str(r))&(t.scenario==s)&(t.metodo==m)].set_index('caso')
 z=g[g.caso=='0'].sort_values('replica').costante.to_numpy()
 for c,v in g.groupby('caso'):
  v=v.sort_values('replica')
  x=v.costante.to_numpy()
  for sign,alt,tail in [(1,'concorde','pos'),(-1,'discorde','neg')]:
   y=v[alt].to_numpy()
   for h,value in [('P',p(sign*x,sign*y)),('FP0',p(sign*z,sign*x)),('P0',p(sign*z,sign*y))]:
    assert abs(value-a.loc[c,h+'_'+tail])<1e-12
    n+=1
   if c=='0':
    ref=b[(b.rho==str(r).removesuffix('.0'))&(b.scenario==s)&(b.alternativa==alt)]
    assert abs(ref['completa' if m=='Whittle_EWMA' else 'alternata'].item()-a.loc[c,'P_'+tail])<1e-12
    q+=1
print(n,'tassi verificati,',q,'potenze confermate rispetto a EXP-093')
