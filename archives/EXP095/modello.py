from base import *
from scipy.fft import rfft,irfft
seed=20261222086
rhos=[0.,.25,.5,.75,.9,.99]
scenari=['gauss','vol','salti']
casi=['0','1','2','5','10','20','50','100','mobile','filtro']
metodi=['Whittle_EWMA','split_EWMA']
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
  W=irfft(np.vstack([F*kernel(.5+.02*hx,n)[:n+1],F*kernel(.5-.02*hx,n)[:n+1]]))
  V=np.vstack([u,z,W])
  D.append((np.hstack([V[:,-100:],V[:,:n]]),vol,J,cut,signs[j]*.1))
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
 return np.column_stack([a,b]).reshape(48,-1,3)
def phase(Y,caso):
 if caso=='mobile':
  t=np.arange(n)
  return Y[:,100+t-10*((t>=1024+3333)&(t<1024+6666))]
 if caso=='filtro':
  return lfilter([.45,1.],[1.,.45],Y)[:,100:]
 start=100-int(caso)
 return Y[:,start:start+n]
def calc(i,r,m,lista):
 D,L=latent(i)
 H=np.empty((48,5,3))
 H[:,[0,2]]=fit_both(np.array([process(row[0][[0,2],100:],row,m) for row in D]))
 bank=[r*V[::2]+np.sqrt(1-r*r)*V[1::2] for V,*_ in D]
 rows=[]
 for caso in lista:
  H[:,[1,3,4]]=fit_both(np.array([process(phase(y,caso),row,m) for y,row in zip(bank,D)]))
  for name,h in zip(metodi,[H[:,:,0].ravel(),H[:,:,1:].reshape(-1,2)]):
   v=scores(h,L)
   if not np.isfinite(v).all() or np.max(np.abs(v))>1:raise ValueError(v)
   rows.append([i,r,m,caso,name,*v])
 return pd.DataFrame(rows,columns=['replica','rho','scenario','caso','metodo',*truth])
