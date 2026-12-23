"""Reproduce the exact contractions in Fig. 2 and the centering example."""
from pathlib import Path
import numpy as np

def values(n=9999,m=400,step=200,top=2000):
    k=np.arange(5,top+1)
    f=2*np.sin(np.pi*k/n)
    design=np.column_stack([np.ones(len(k)),-2*np.log(f),f*f])
    a,b=np.zeros((2,n))
    for p,w in enumerate((a,b)):
        loc=k%2==p
        w[k[loc]]=np.linalg.pinv(design[loc])[1]
        w/=np.linalg.norm(w)
        assert abs(np.fft.fft(w).real[1]/n)<1e-12
    h=np.arange(m)
    u=step*h/n
    overlap=np.maximum(1-u,0)
    odd=.5*np.minimum(u,overlap)
    same=overlap-odd
    # Positive frequencies and their reflections account for both DFT products.
    fb=np.fft.fft(b+b[(-np.arange(n))%n])
    exact=np.zeros(m)
    for i in np.flatnonzero(u<1):
        mask=(np.arange(n)>=i*step).astype(float)
        kernel=abs(np.fft.fft(mask)/n)**2
        exact[i]=a@np.fft.ifft(np.fft.fft(kernel)*fb).real
    return np.c_[h,u,exact,odd,same]

if __name__=='__main__':
    np.savetxt(Path(__file__).with_suffix('.csv'),values(),delimiter=',',
               header='lag,displacement,exact_cross,limit_cross,limit_same',comments='')
