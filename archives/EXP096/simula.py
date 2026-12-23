from base import *
from scipy.fft import rfft,irfft
seed=20261222086
rhos=[0.,.25,.5,.75,.9,.99]
scenari=['gauss','vol','salti']
deltas=[.02,0.,.005,.01,.015,.03,.05,.1]
metodi=['Whittle_EWMA','split_EWMA','VAR_EWMA']
n=11023
@lru_cache(1)
def latent(i):
 rng=np.random.default_rng([seed,i])
 L=rng.permutation(np.tile([[1,1],[1,-1],[-1,1],[-1,-1]],(12,1)))
 signs=rng.permutation(np.tile([-1,1],24))
 D=[]
 for j,(hx,_) in enumerate(L):
  u,z=rng.standard_normal((2,2*n))
  cut=n-1-int(rng.integers(500,4500)) if j%2 else n
  v=rng.standard_normal(n)
  ex=np.random.default_rng([seed,i,99,j])
  J=(ex.random(n)<.0005)*ex.normal(0,8,n)
  vol=np.exp(lfilter([.5*np.sqrt(1-.98**2)],[1,-.98],v)-.25)
  F=rfft([u,z])
  D.append(((F,u[:n],z[:n],hx),vol,J,cut,signs[j]*.1))
 return D,L
def process(V,row,m):
 _,vol,J,k,p=row
 if m!='gauss':V=V*vol
 if m=='salti':V=V+J
 Q=lfilter([1],[1,-p],V)
 if k<n:Q[:,k:]=lfilter([1],[1,p],V[:,k:],zi=-p*Q[:,k-1:k])[0]
 return Q
def fit_both(R):
 U=ewma(R.reshape(-1,n))[:,1024:]
 I=abs(np.fft.rfft(U,axis=1)[:,5:2001])**2
 f=2*np.sin(np.pi*np.arange(5,2001)/9999)
 x=np.column_stack([-2*np.log(f),f*f]);s=x.std(0)
 w=np.linalg.pinv(np.column_stack([np.ones(len(x)),x]))[1:]
 a=fit(I,slice(None),(x-x.mean(0))/s,s,w)[1]
 b=np.column_stack([fit(I,*args)[1] for args in design(9999,2000)])
 X=np.pad(U.cumsum(1),((0,0),(1,0)))
 lags=[2,4,8,16,32,64]
 v=np.stack([np.mean((X[:,k:]-X[:,:-k])**2,axis=1) for k in lags],1)
 t=np.log(lags);t-=t.mean()
 h=.5*(np.log(v)@t)/(t@t)
 return np.column_stack([a,b,h]).reshape(48,-1,4)
root=P/'checkpoint'
def filename(i):return root/f'{i:03d}.csv'
@lru_cache(None)
def ref():
 return pd.read_csv(P/'riferimento.csv').set_index(['replica','rho','scenario','metodo'])[truth].sort_index()
def worker(i):
 path=filename(i)
 if path.exists():return i
 D,L=latent(i);rows=[];old={}
 for delta in deltas:
  if delta:
   bank=[]
   for (F,u,z,hx),*_ in D:
    W=irfft(np.vstack([F*kernel(.5+delta*hx,n)[:n+1],F*kernel(.5-delta*hx,n)[:n+1]]))
    bank.append(W[:,:n].copy())
  for m in scenari:
   A=np.array([process((np.array([row[0][1]]) if not delta else bank[j][0:1]),row,m) for j,row in enumerate(D)])
   X=fit_both(A)
   for r in rhos:
    s=np.sqrt(1-r*r)
    B=[]
    for j,row in enumerate(D):
     if delta:
      a,b,c,d=bank[j]
      V=np.array([r*a+s*b,r*c+s*d])
     else:
      _,u,z,_=row[0]
      V=np.array([r*u+s*z])
     B.append(process(V,row,m))
    Y=fit_both(np.array(B))
    if not delta:
     old[r,m]=(X,Y)
     continue
    H=np.concatenate([X,Y],axis=1)
    for name,h in zip(metodi,[H[:,:,0],H[:,:,1:3],H[:,:,3]]):
     if h.ndim==2:h=np.repeat(h[:,:,None],2,axis=2)
     h5=np.concatenate([h[:,:2],h],axis=1)
     v=scores(h5.reshape(-1,2),L)
     rows.append([i,r,m,delta,name,*v])
 df=pd.DataFrame(rows,columns=['replica','rho','scenario','delta','metodo',*truth])
 for (r,m),(X,Y) in old.items():
  H=np.concatenate([X,Y],axis=1)
  for name,h in zip(metodi,[H[:,:,0],H[:,:,1:3],H[:,:,3]]):
   if h.ndim==2:h=np.repeat(h[:,:,None],2,axis=2)
   v=scores(h[:,[0,1,0,1,1]].reshape(-1,2),L)[0]
   df.loc[(df.rho==r)&(df.scenario==m)&(df.metodo==name),'costante']=v
 t=df[df.delta==.02].set_index(['replica','rho','scenario','metodo'])[truth]
 b=ref().loc[[i]]
 err=abs(t.loc[b.index].values-b.values).max()
 if not err<1e-8 or not (abs(df[truth].values)<=1).all():raise ValueError((i,err))
 tmp=path.with_suffix('.tmp');df.to_csv(tmp,index=False);tmp.replace(path)
 return i
if __name__=='__main__':
 p=argparse.ArgumentParser()
 p.add_argument('--workers',type=int,default=6)
 p.add_argument('--n',type=int,default=199)
 a=p.parse_args();assert 1<=a.n<=199
 root.mkdir(exist_ok=True)
 lock=open(root/'lock','w');fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
 t=time.time()
 with mp.Pool(a.workers) as pool:
  for j,i in enumerate(pool.imap_unordered(worker,range(a.n)),1):
   print(j,i,round(time.time()-t,1),flush=True)
