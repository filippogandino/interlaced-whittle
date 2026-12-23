import numpy as np,pandas as pd
from scipy.stats import hypergeom
d=pd.read_csv('pannelli.csv')
d=d[d.metodo.isin(['Whittle_EWMA','split_EWMA'])]
assert len(d)==7164
idx=np.arange(199)
P=hypergeom.cdf(4,198,idx,99)
Q=hypergeom.cdf(4,197,idx[:-1],99)
def power(x,y):
 b=x[None,:]>=y[:,None]
 np.fill_diagonal(b,False)
 k=b.sum(1)
 a=P[k].mean()
 v=Q[np.minimum(k[:,None]-b,197)]
 np.fill_diagonal(v,0)
 return np.r_[a,v.sum(0)/198]
data={}
for key,g in d.groupby(['rho','scenario','metodo']):
 g=g.sort_values('replica')
 assert np.array_equal(g.replica,idx)
 x=g.costante.to_numpy()
 assert len(set(x))==199
 for sign,target in [(1,'concorde'),(-1,'discorde')]:
  assert np.allclose(power(sign*x,sign*x),.05)
  data[key+(target,)]=power(sign*x,sign*g[target].to_numpy())
rows=[]
for r in [0,.25,.5,.75,.9,.99,'alto']:
 for sc in ['gauss','vol','salti','media']:
  for t in ['concorde','discorde']:
   a,b=[np.mean([v for (rr,s,m,u),v in data.items() if (rr==r or (r=='alto' and rr>=.9)) and sc in [s,'media'] and m==name and u==t],axis=0) for name in ['Whittle_EWMA','split_EWMA']]
   z=b-a
   se=z[1:].std()*np.sqrt(198)
   rows.append([r,sc,t,a[0],b[0],z[0],se,z[0]-1.96*se,z[0]+1.96*se])
out=pd.DataFrame(rows,columns='rho scenario alternativa completa alternata delta se low high'.split())
out.to_csv('risultati.csv',index=False)
print(out[out.scenario=='media'].round(4).to_string(index=False))
