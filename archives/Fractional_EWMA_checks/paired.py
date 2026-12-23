import os
for name in ['OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS']:
    os.environ[name]='1'
from estimator import ewma,whittle
import numpy as np
from scipy.fft import rfft,irfft,next_fast_len
import csv
def amplitude(d,L):
    h=np.arange(1,L+1)
    c=np.r_[1,np.cumprod((h-1+d)/(h-d))]
    lam=rfft(np.r_[c,c[-2:0:-1]]).real
    assert min(lam)>0
    return np.sqrt(lam)
def run(n,B,seed):
    rng=np.random.default_rng(seed)
    top=(n+4)//5
    L=next_fast_len(n+1200)
    d=2/np.sqrt(n)
    ds=[-d,0.,d]
    amps=[amplitude(v,L) for v in ds]
    out=[]
    for j in range(0,B,32):
        F=rfft(rng.standard_normal((min(B-j,32),2*L)))
        U=np.stack([irfft(F*a)[:,:1200+n] for a in amps],axis=1)
        V=ewma(U)
        data=np.stack([U[:,:,1200:],V[:,:,1200:]],axis=2)
        out.append(whittle(data.reshape(-1,n),top).reshape(-1,3,2,2))
    H=np.concatenate(out)
    np.save('paired_%d.npy'%n,H)
    H=H.mean(-1)
    slopes=(H[:,2]-H[:,0])/(2*d)
    print(n,B,'H means',H.mean(0),'slopes raw,EWMA,paired difference',flush=True)
    for x in (slopes[:,0],slopes[:,1],slopes[:,1]-slopes[:,0]):
        print(x.mean(),x.std(ddof=1)/np.sqrt(B),flush=True)
if __name__=='__main__':
    run(2499,2048,591)
    run(9999,2048,592)
