import os
for name in ['OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','BLIS_NUM_THREADS','NUMEXPR_NUM_THREADS','OMP_NUM_THREADS']:
 os.environ[name]='1'
import sys,json,time,zipfile,hashlib,fcntl,argparse,itertools,multiprocessing as mp
from pathlib import Path
from functools import lru_cache
import numpy as np,pandas as pd,scipy
from scipy.signal import lfilter
P=Path(__file__).resolve().parent
def sha(f):return hashlib.sha256(f.read_bytes()).hexdigest()
def ewma(x,a=.04):
 v=lfilter([a],[1.,a-1],x*x,axis=-1)
 return x/np.sqrt(np.maximum(np.roll(v,1,axis=-1),1e-30))
def fit(I,m,x,s,w):
    logI=np.log(np.maximum(I[:,m],1e-300)); b=(logI@w.T)*s
    def objective(b):
        a=logI-b@x.T; amax=a.max(1,keepdims=True); v=np.exp(a-amax); vtot=v.sum(1,keepdims=True); return (amax+np.log(vtot)).ravel(),v/vtot
    xx0=np.column_stack([x[:,0]**2,x[:,0]*x[:,1],x[:,1]**2])
    for _ in range(25):
        f,v=objective(b); mu=v@x
        if np.max(np.abs(mu))<1e-9: break
        xx=v@xx0; a=xx[:,0]-mu[:,0]**2; c=xx[:,2]-mu[:,1]**2; d=xx[:,1]-mu[:,0]*mu[:,1]; det=a*c-d*d
        if np.any(det<=0): raise ValueError('Hessian')
        step=np.column_stack([(c*mu[:,0]-d*mu[:,1])/det,(a*mu[:,1]-d*mu[:,0])/det]); t=np.ones(len(b))
        for _ in range(25):
            bn=b+t[:,None]*step; fn,_=objective(bn); bad=fn>f+1e-12
            if not bad.any(): break
            t[bad]*=.5
        else: raise ValueError('line search')
        b=bn
    _,v=objective(b); err=np.max(np.abs(v@x)); assert err<1e-7,err
    return .5+logI@w[0],.5+b[:,0]/s[0],err
@lru_cache(None)
def design(n,top):
 k=np.arange(5,top+1);f=2*np.sin(np.pi*k/n)
 X=np.column_stack([-2*np.log(f),f*f])
 out=[]
 for p in (0,1):
  m=k%2==p;x=X[m];s=x.std(0)
  out.append((m,(x-x.mean(0))/s,s,np.linalg.pinv(np.column_stack([np.ones(len(x)),x]))[1:]))
 return out
def whittle(X,top=2000):
 out=[]
 for i in range(0,len(X),32):
  I=abs(np.fft.rfft(X[i:i+32],axis=1)[:,5:top+1])**2
  out.append(np.column_stack([fit(I,*args)[1] for args in design(X.shape[1],top)]))
 return np.vstack(out)
@lru_cache(None)
def kernel(h,n):
 k=np.arange(n,dtype=float);g=.5*(abs(k-1)**(2*h)-2*k**(2*h)+(k+1)**(2*h))
 v=np.fft.fft(np.r_[g,0.,g[:0:-1]]).real
 if v.min()<-1e-8:raise ValueError('Embedding')
 return np.sqrt(np.maximum(v,0))
def panels(seed,rep,rho,mode):
 rng=np.random.default_rng([seed,rep])
 labels=rng.permutation(np.tile([[1,1],[1,-1],[-1,1],[-1,-1]],(12,1)))
 signs=rng.permutation(np.tile([-1,1],24))
 n=11023;R=np.empty((48,5,n))
 for j,(hx,hy) in enumerate(labels):
  u,z=rng.standard_normal((2,2*n))
  y=rho*u+np.sqrt(1-rho*rho)*z
  p=.10*signs[j]
  cut=n-1-int(rng.integers(500,4500)) if j%2 else n
  v=rng.standard_normal(n)
  extra=np.random.default_rng([seed,rep,99,j])
  if mode=='rho_mobile':
   rr=np.where(np.arange(2*n)%n<n//2,.5,rho)
   y=rr*u+np.sqrt(1-rr**2)*z
  U,Y=np.fft.fft(u),np.fft.fft(y)
  V=np.array([np.fft.ifft(kernel(h,n)*f).real[:n] for f,h in [(U,.5),(Y,.5),(U,.5+.02*hx),(Y,.5+.02*hx),(Y,.5-.02*hx)]])
  if mode in ('vol','salti','rapida','lenta','asincrona','rho_mobile','intraday','indip'):
   a={'rapida':.8,'lenta':.998}.get(mode,.98)
   V*=np.exp(lfilter([.5*np.sqrt(1-a*a)],[1,-a],v)-.25)
  if mode=='intraday':V*=1+.55*np.cos(2*np.pi*np.arange(n)/390)
  if mode=='salti':V+=(extra.random(n)<.0005)*extra.normal(0,8,n)
  if mode=='indip':
   J=(extra.random((2,n))<.0005)*extra.normal(0,8,(2,n))
   V+=J[[0,1,0,1,1]]
  if mode=='student5':V*=np.sqrt(3/extra.chisquare(5,n))
  if mode in ('garch','egarch'):
   if mode=='egarch':
    q=.12*(abs(v)-np.sqrt(2/np.pi))-.11*v
    variance=np.exp(lfilter([0,1],[1,-.97],q))
   else:
    variance=np.ones(n)
    for k in range(1,n):variance[k]=.03+(.08*v[k-1]**2+.89)*variance[k-1]
   V*=np.sqrt(variance)
  for k in range(5):
   b=cut
   if mode=='asincrona' and k in [1,3,4]:b=n-6500
   r=lfilter([1],[1,-p],V[k])
   if b<n:r[b:]=lfilter([1],[1,p],V[k,b:],zi=[-p*r[b-1]])[0]
   R[j,k]=r
 return R.reshape(-1,n),labels
def scores(H,L):
 if H.ndim==1:H=np.column_stack([H,H])
 H=H.reshape(48,5,2)
 def cross(a,b):
  if np.any(np.ptp(a,axis=0)==0) or np.any(np.ptp(b,axis=0)==0):return -9.
  return .5*(np.corrcoef(a[:,0],b[:,1])[0,1]+np.corrcoef(a[:,1],b[:,0])[0,1])
 return [cross(H[:,0],H[:,1]),cross(H[:,2],H[np.arange(48),np.where(L[:,0]==L[:,1],3,4)]),cross(H[:,2],H[:,3]),cross(H[:,2],H[:,4])]
truth=['costante','indipendente','concorde','discorde']
def rates(train,test):
 rows=[]
 for null in truth[:2]:
  for target in [null,'concorde','discorde']:
   for sign in ([1,-1] if target==null else [1 if target=='concorde' else -1]):
    a=train[null].dropna().to_numpy()*sign;b=test[target].dropna().to_numpy()*sign
    if not len(b) or not len(a):continue
    k=int(((1+(a[:,None]>=b).sum(0))/(len(a)+1)<=.05).sum());n=len(b)
    z=1.96;p=k/n;w=1+z*z/n;c=(p+z*z/(2*n))/w;h=z*np.sqrt(p*(1-p)/n+z*z/(4*n*n))/w
    rows.append([null,target,sign,len(a),n,k,p,c-h,c+h])
 return rows
rc='nullo bersaglio verso n_cal n_test rigetti quota lo hi'.split()
