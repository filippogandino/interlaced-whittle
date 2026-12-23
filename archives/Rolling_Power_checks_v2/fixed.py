"""Numerical evaluation of the fixed gain correction by independent streams."""
import os
for name in ['OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS']:
    os.environ[name]='1'
import numpy as np
from scipy.fft import dct
from estimator import ewma

def coeff(grid,b=.2):
    u=b*(np.arange(grid)+.5)/grid
    f=2*np.sin(np.pi*u)
    z=np.column_stack([-2*np.log(f),f*f])
    z-=z.mean(0)
    y=z@np.linalg.inv(z.T@z/grid)[:,0]
    y/=np.sqrt(np.mean(y*y))
    # cos(pi*(j+.5)*2h/(5*grid)) for b=1/5
    return np.sqrt(b/2)*dct(y,type=2,n=5*grid)[2:2049:2]/(2*grid)
def calc(B=96,n=2**17,rho=.9):
    rng=np.random.default_rng(4135)
    w=4*coeff(2**17)**2
    print('coefficient weight, max change on grid doubling',w.sum(),np.max(abs(w-4*coeff(2**16)**2)))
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
    np.savetxt('fixed.csv',out,delimiter=',',header='mu,cross64,cross256,cross1024,auto64,auto256,auto1024',comments='')
if __name__=='__main__':
    calc(rho=.99)
