from synth import *
seed=20261222082
conditions=list(itertools.product([.90,.99],['gauss','vol','salti'],[.10,.15]))
V=dict(base=(.04,9999,2000),alpha02=(.02,9999,2000),alpha08=(.08,9999,2000),breve=(.04,4999,1000),lunga=(.04,19999,4000),banda10=(.04,9999,1000),banda30=(.04,9999,3000))
def setup(test):
 return (1 if test else 60)*len(conditions),(len(V),4),dict(seed=seed,conditions=conditions,variants=V)
def job(i):
 rep,k=divmod(i,len(conditions))
 R,L=generate(seed,rep,*conditions[k],19999)
 default=ewma(R)
 return np.array([score((default if a==.04 else ewma(R,a))[:,-n:],L,top) for a,n,top in V.values()])
def report(valid,root,final):
 d,files=frames(valid,conditions,V,root)
 rows=[]
 for key,g in d.groupby(['rho','scenario','phi']):
  for m in ['abs_costante','abs_indipendente','contrasto','concorde','discorde']:
   X=g.pivot(index='replica',columns='variante',values=m)
   ix=np.random.default_rng(8201).integers(len(X),size=(2000,len(X)))
   for v in V:
    delta=(X[v]-X.base).to_numpy()
    lo,hi=np.quantile(delta[ix].mean(1),[.025,.975]) if len(X)>1 else (np.nan,np.nan)
    rows.append([*key,m,v,len(X),X[v].mean(),delta.mean(),lo,hi])
 f=root/'sensibilita.csv'
 pd.DataFrame(rows,columns='rho scenario phi metrica variante n media delta_base lo hi'.split()).to_csv(f,index=False)
 return files+[f]
if __name__=='__main__':start('EXP082',setup,job,report)
