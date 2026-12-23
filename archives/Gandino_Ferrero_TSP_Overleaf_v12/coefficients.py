"""Whittle weights on (0,0.2), with analytic integration of the log term."""
import numpy as np
from scipy.integrate import quad
from scipy.signal import lfilter
from response import projected,x

def weights():
    def avg(f): return quad(f,0,.2,epsabs=2e-12,epsrel=2e-12)[0]/.2
    m=np.array([avg(lambda u:x(u)[i]) for i in range(2)])
    g=np.array([[avg(lambda u:(x(u)[i]-m[i])*(x(u)[j]-m[j])) for j in range(2)] for i in range(2)])
    s=np.sqrt(10*np.linalg.inv(g)[0,0])
    return s,projected(.2,1024)/(2*s)

def ewma(x):
    v=lfilter([.04],[1.,-.96],x*x,axis=-1)
    return x/np.sqrt(np.maximum(np.roll(v,1,axis=-1),1e-30))

def calc(B=96,n=2**17,rho=.9):
    rng=np.random.default_rng(4135)
    w=4*weights()[1]**2
    print("truncated weight",w.sum())
    out=[]
    lag=np.arange(1,len(w)+1)
    for _ in range(B):
        x,y=rng.normal(size=(2,n+1200))
        x,y=ewma(np.array([x,rho*x+np.sqrt(1-rho*rho)*y]))[:,1200:]
        scale=np.mean(x*x+y*y)/2
        a=x*y/scale
        a0=x*x/scale
        def correction(z):
            z=z-z.mean()
            q=np.fft.irfft(abs(np.fft.rfft(z,n=2*n))**2)[lag]/(n-lag)
            return (q*w).cumsum()[[63,255,1023]]
        out.append([a.mean(),*correction(a),*correction(a0)])
    out=np.array(out)
    print('mu, Dxy (64,256,1024), Dxx (same lags)')
    print('mean',out.mean(0),'SE',out.std(0,ddof=1)/np.sqrt(B))
if __name__=='__main__':
    calc()
