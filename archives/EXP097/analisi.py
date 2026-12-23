import numpy as np,pandas as pd
from scipy.stats import hypergeom
d=pd.read_csv('pannelli.csv')
base=pd.read_csv('confronto92.csv').set_index(['rho','scenario','metodo'])
idx=np.arange(199)
P=hypergeom.cdf(4,198,idx,99)
Q=hypergeom.cdf(4,197,idx[:-1],99)
def power(x,y):
 b=x[None,:]>=y[:,None]
 np.fill_diagonal(b,False)
 k=b.sum(1)
 v=Q[np.minimum(k[:,None]-b,197)]
 np.fill_diagonal(v,0)
 return np.r_[P[k].mean(),v.sum(0)/198]
data={}
for (r,s,m),g in d.groupby(['rho','scenario','metodo']):
 g=g.sort_values('replica')
 assert np.array_equal(g.replica,idx)
 for null,col in [('C','costante'),('B','indipendente')]:
  x=g[col].to_numpy()
  assert len(set(x))==199
  for sign,target in [(1,'concorde'),(-1,'discorde')]:
   f=power(sign*x,sign*x)
   assert np.allclose(f,.05)
   data[str(r),s,m,null,target]=power(sign*x,sign*g[target].to_numpy())
assert len(data)==384
def stats(v):
 se=np.sqrt(198)*np.std(v[1:])
 return [v[0],se,v[0]-1.96*se,v[0]+1.96*se]
rows=[];diff=[]
for rr in ['0.9','0.99','media']:
 for ss in ['gauss','vol','salti','media']:
  if rr=='media' and ss!='media':continue
  for n in ['C','B']:
   for t in ['concorde','discorde']:
    V={m:np.mean([v for (r,s,k,h,a),v in data.items() if rr in (r,'media') and ss in (s,'media') and (k,h,a)==(m,n,t)],0) for m in sorted(d.metodo.unique())}
    for m,v in V.items():
     z=base.loc[(rr,ss,m)]
     suffix=('C' if n=='C' else 'I')+('_pos' if t=='concorde' else '_neg')
     orig=z['P_'+suffix]
     rows.append([rr,ss,n,t,m,z.abs_C,z.abs_I,z['FP_'+suffix],orig,.05,*stats(v),v[0]-orig])
     refs=['split_EWMA'] if m!='split_EWMA' else ['Whittle_EWMA']
     if m.endswith('_EWMA'):refs.append(m[:-5])
     for b in refs:diff.append([rr,ss,n,t,m,b,*stats(v-V[b])])
cols='rho scenario nullo alternativa'.split()
out=pd.DataFrame(rows,columns=cols+' metodo abs_C abs_B FP92 P92 FP97 P97 se low high variazione'.split())
delta=pd.DataFrame(diff,columns=cols+' A B delta se low high'.split())
out.to_csv('risultati.csv',index=False);delta.to_csv('differenze.csv',index=False)
a=out.query("rho=='media' and scenario=='media'")
print(a.pivot(index='metodo',columns=['nullo','alternativa'],values='P97').round(4))
print(delta.query("rho=='media' and scenario=='media' and A in ['VAR_EWMA','split_EWMA'] and B in ['split_EWMA','Whittle_EWMA']").round(4).to_string(index=False))
