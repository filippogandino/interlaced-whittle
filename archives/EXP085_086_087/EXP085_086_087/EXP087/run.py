from base import *
seed=20261222087
modes=['gauss','vol','garch','egarch','student5','rapida','lenta','intraday','salti','indip','asincrona','rho_mobile']
def setup(test):
 global nc
 nc=2 if test else 199
 return (4 if test else 399)*len(modes),(2,4),dict(seed=seed,n_cal=nc,modes=modes,rho=.99)
def job(i):
 rep,k=divmod(i,len(modes));R,L=panels(seed,rep,.99,modes[k])
 return np.array([scores(whittle(x[:,1024:]),L) for x in [R,ewma(R)]])
def report(valid,root,final):
 cols=['scenario','metodo']
 d=pd.DataFrame([[i//len(modes),modes[i%len(modes)],name,*r] for i,A in valid.items() for name,r in zip(['grezzo','ewma'],A)],columns=['replica',*cols,*truth])
 files=summary(d,cols,root);rows=[]
 for (mode,method),g in d.groupby(cols):
  for ref in dict.fromkeys([mode,'vol']):
   a=d[(d.replica<nc)&(d.metodo==method)&(d.scenario==ref)]
   if len(a)==nc:rows.extend([[mode,method,ref,*r] for r in rates(a,g[g.replica>=nc])])
 f=root/'test.csv';pd.DataFrame(rows,columns=cols+['calibrazione']+rc).to_csv(f,index=False)
 return files+[f]
if __name__=='__main__':start('EXP087',setup,job,report)
