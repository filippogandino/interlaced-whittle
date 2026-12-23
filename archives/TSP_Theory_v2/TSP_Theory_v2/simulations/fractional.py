"""Finite stationary Gaussian check by positive circulant embedding."""
from check import *

def test(n=4095,B=12000,d=.3):
    rng=np.random.default_rng(81462)
    top=(n+4)//5
    scale=np.linalg.norm(weights(n,top),axis=1)
    # gamma(h)/gamma(0) for spectrum proportional to |2 sin(pi u)|^(-2d).
    j=np.arange(1,2*n+1)
    ac=np.r_[1,np.cumprod((j-1+d)/(j-d))]
    lam=np.fft.rfft(np.r_[ac,ac[-2:0:-1]])
    assert np.max(abs(lam.imag))<1e-10 and np.min(lam.real)>0
    print('N, d, min eigenvalue',n,d,lam.real.min(),flush=True)
    mid=n//2
    acc=[]
    for start in range(0,B,32):
        z=rng.normal(size=(2,min(32,B-start),4*n))
        x,y=np.fft.irfft(np.fft.rfft(z)*np.sqrt(lam.real))
        y=rho*x+np.sqrt(1-rho*rho)*y
        data=np.vstack([x[:,:n],y[:,:n],y[:,mid:mid+n]])
        scores=(whittle(data,top)-.5-d)/scale
        acc.append(np.column_stack(np.split(scores,3)))
    scores=np.vstack(acc)
    print('mean H',.5+d+np.mean(scores*np.tile(scale,3)))
    a,b,c,e,g,h=(scores-scores.mean(0)).T
    for name,q,target in [('aligned',(a*e+b*c)/2,0),('shifted',(a*h+b*g)/2,rho*rho*.25)]:
        print(name,'target',target,'covariance',q.sum()/(B-1),'SE',q.std(ddof=1)/np.sqrt(B))
if __name__=='__main__':
    test()
