from base import *
seed=20261222085
modes=['gauss','vol','salti']
lengths=[10000,20000];steps=[100,200,1000,5000,0]
def setup(test):
 global nc,quick
 quick=test;nc=2 if test else 199
 return (4 if test else 399)*3,(2,2,5,4),dict(seed=seed,n_cal=nc,modes=modes,lengths=lengths,steps=steps,rho=.99)
def path(rep,mode):
 rng=np.random.default_rng([seed,rep]);N=120000;n=N+1024
 labels=rng.permutation(np.tile([[1,1],[1,-1],[-1,1],[-1,-1]],(3,1)))
 L=np.pad(np.repeat(labels,10000,axis=0),((1024,0),(0,0)),mode='edge')
 u,z=rng.standard_normal((2,2*n));y=.99*u+np.sqrt(1-.99**2)*z
 def bank(x):
  F=np.fft.fft(x)
  return [np.fft.ifft(kernel(h,n)*F).real[:n] for h in (.48,.52)]
 xm,xp=bank(u);ym,yp=bank(y);hx,hy=L.T
 V=np.stack([u[:n],y[:n],np.where(hx>0,xp,xm),np.where(hy>0,yp,ym),np.where(hx>0,yp,ym),np.where(hx>0,ym,yp)])
 v=lfilter([.1],[1,-.98],rng.standard_normal(n))
 if mode!='gauss':V*=np.exp(v-.01/(1-.98**2))
 if mode=='salti':V+=(rng.random(n)<.0005)*rng.normal(0,8,n)
 phase=rng.integers(1,15001);p=rng.choice([-.1,.1])
 last=np.zeros((6,1));a=0
 for b in [*range(phase,n,15000),n]:
  R,_=lfilter([1],[1,-p],V[:,a:b],zi=p*last)
  V[:,a:b]=R;last=R[:,-1:];a=b;p=-p
 return ewma(V)[:,1024:]
def job(i):
 rep,k=divmod(i,3);X=path(rep,modes[k]);N=X.shape[1]
 out=np.zeros((2,2,5,4))
 for signed in range(2 if rep<nc else 1):
  A=X if not signed else X*np.random.default_rng([seed,rep,9]).choice([-1.,1.],N)
  for j,n in enumerate(lengths):
   S=np.arange(0,N-n+1,100)
   # In a smoke test use a small set of starts only.
   if quick:S=np.unique(np.r_[S[:8],S[::50]])
   H=np.array([whittle(np.lib.stride_tricks.sliding_window_view(r,n-1)[S],n//5) for r in A[:4 if signed else 6]])
   for l,step in enumerate(steps):
    B=H[:,S%(step or n)==0]
    def corr(a,b):
     return .5*(np.corrcoef(B[a,:,0],B[b,:,1])[0,1]+np.corrcoef(B[a,:,1],B[b,:,0])[0,1])
    out[signed,j,l,:2]=[corr(0,1),corr(2,3)]
    if not signed:out[signed,j,l,2:]=[corr(2,4),corr(2,5)]
 return out
def report(valid,root,final):
 cols=['scenario','prezzi','passo']
 rows=[]
 for i,A in valid.items():
  rep,k=divmod(i,3)
  for j,n in enumerate(lengths):
   for l,step in enumerate(steps):
    rows.append([rep,modes[k],n,step or n,*A[0,j,l],*(A[1,j,l,:2] if rep<nc else [np.nan,np.nan])])
 d=pd.DataFrame(rows,columns=['replica',*cols,*truth,'sign_C','sign_I'])
 files=summary(d,cols,root);rows=[]
 for key,g in d.groupby(cols):
  train=g[g.replica<nc].copy();test=g[g.replica>=nc]
  if len(train)!=nc:continue
  for source in ['matching','segni_pool']:
   if source=='segni_pool':train[['costante','indipendente']]=train[['sign_C','sign_I']].to_numpy()
   rows.extend([[*key,source,*r] for r in rates(train,test)])
 f=root/'test.csv';pd.DataFrame(rows,columns=cols+['calibrazione']+rc).to_csv(f,index=False)
 return files+[f]
if __name__=='__main__':start('EXP085',setup,job,report)
