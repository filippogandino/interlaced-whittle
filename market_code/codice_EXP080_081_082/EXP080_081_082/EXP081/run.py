from synth import *
seed=20261222081
conditions=list(itertools.product([.90,.99],['gauss','vol','salti'],[.10,.15]))
variants=['grezzo','ewma']
def setup(test):
 global nc
 nc=2 if test else 199
 return (4 if test else 599)*len(conditions),(2,4),dict(seed=seed,n_cal=nc,conditions=conditions,variants=variants)
def job(i):
 rep,k=divmod(i,len(conditions))
 R,L=generate(seed,rep,*conditions[k],9999)
 return np.array([score(X[:,1024:],L,2000) for X in [R,ewma(R)]])
def wilson(num,n):
 p=num/n;z=1.95996398454;b=1+z*z/n
 c=(p+z*z/(2*n))/b;h=z*np.sqrt(p*(1-p)/n+z*z/(4*n*n))/b
 return c-h,c+h
def report(valid,root,final):
 d,files=frames(valid,conditions,variants,root)
 rows=[];cols=['rho','scenario','phi','variante']
 for key,g in d.groupby(cols):
  train=g[g.replica<nc];test=g[g.replica>=nc]
  if len(train)!=nc or not len(test):continue
  baseline=d[(d.replica<nc)&(d.rho==key[0])&(d.scenario=='gauss')&(d.phi==key[2])&(d.variante==key[3])]
  for cal,training in [('matching',train),('gauss',baseline)]:
   if len(training)!=nc:continue
   for null in truth[:2]:
    for target in truth:
     if target in truth[:2] and target!=null:continue
     for side in ['superiore','inferiore','bilaterale']:
      if (side=='superiore' and target=='discorde') or (side=='inferiore' and target=='concorde'):continue
      def stat(a):
       return abs(a) if side=='bilaterale' else (a if side=='superiore' else -a)
      a=stat(training[null].to_numpy());b=stat(test[target].to_numpy())
      u=(1+(a[:,None]>=b).sum(0))/(nc+1);k=int((u<=.05).sum());n=len(u)
      rows.append([*key,cal,null,target,side,nc,n,k,k/n,*wilson(k,n)])
 f=root/'test.csv'
 pd.DataFrame(rows,columns=cols+' calibrazione nullo bersaglio coda n_cal n_test rigetti quota wilson_inf wilson_sup'.split()).to_csv(f,index=False)
 return files+[f]
if __name__=='__main__':start('EXP081',setup,job,report)
