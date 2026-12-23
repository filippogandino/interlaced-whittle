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
def scores(H,L):
 if H.ndim==1:H=np.column_stack([H,H])
 H=H.reshape(48,5,2)
 def cross(a,b):
  if np.any(np.ptp(a,axis=0)==0) or np.any(np.ptp(b,axis=0)==0):return -9.
  return .5*(np.corrcoef(a[:,0],b[:,1])[0,1]+np.corrcoef(a[:,1],b[:,0])[0,1])
 return [cross(H[:,0],H[:,1]),cross(H[:,2],H[np.arange(48),np.where(L[:,0]==L[:,1],3,4)]),cross(H[:,2],H[:,3]),cross(H[:,2],H[:,4])]
truth=['costante','indipendente','concorde','discorde']
def full(R):
 I=abs(np.fft.rfft(R,axis=1)[:,5:2001])**2
 f=2*np.sin(np.pi*np.arange(5,2001)/9999)
 x=np.column_stack([-2*np.log(f),f*f]);s=x.std(0)
 w=np.linalg.pinv(np.column_stack([np.ones(len(x)),x]))[1:]
 return fit(I,slice(None),(x-x.mean(0))/s,s,w)[1]
