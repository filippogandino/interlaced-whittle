import numpy as np,pandas as pd
d=pd.read_csv('pannelli.csv');t=pd.read_csv('celle.csv')
b=pd.read_csv('confronto93.csv')
rng=np.random.default_rng(20261223094)
idx=np.argsort(rng.random((20000,199)),axis=1)
res=[]
for (r,m,alt),g in t.groupby(['rho','metodo','alternativa']):
 sign=1 if alt=='concorde' else -1
 scores={s:z.sort_values('replica') for s,z in d[(d.rho==r)&(d.metodo==m)].groupby('scenario')}
 cut={s:np.partition((sign*z.costante.to_numpy())[idx[:,:99]],94,axis=1)[:,94] for s,z in scores.items()}
 cut['max']=np.maximum.reduce(list(cut.values()))
 for s,z in scores.items():
  expected=b[(b.rho==str(float(r)).removesuffix('.0'))&(b.scenario==s)&(b.alternativa==alt)]
  for name,k in [('FPR','costante'),('potenza',alt)]:
   y=(sign*z[k].to_numpy())[idx[:,99:]]
   for c,x in cut.items():
    exact=g[(g.test==s)&(g.calibrazione==c)][name].item()
    if name=='potenza' and s==c:assert abs(exact-expected['completa' if m=='Whittle_EWMA' else 'alternata'].item())<1e-12
    a=(y>x[:,None]).mean(1)
    se=a.std()/np.sqrt(len(a))
    res.append([r,m,alt,s,name,c,exact,a.mean(),se])
v=pd.DataFrame(res,columns='rho metodo alternativa test misura calibrazione esatta simulata se'.split())
v.to_csv('verifica.csv',index=False)
err=(v.esatta-v.simulata).abs()
print(len(v),err.max(),(err/(v.se+1e-12)).max())
assert (err<6*v.se+1e-10).all()
