"""Simulate the complete Gaussian limit in four orthogonal channel/parity modes."""
from check import *
def simulate(gain,mu,dxy,dxx,m=400,step=200/9999):
    u=step*np.arange(m)
    L=np.maximum(1-u,0)
    # Symmetric pair with the same marginal fixed-gain correction.
    # K_same + K_opposite = L and K_same - K_opposite = (1-2u)_+.
    lag=np.abs(np.arange(m)[:,None]-np.arange(m))
    modes=[]
    for c in (1,-1):
        for p in (1,-1):
            kernel=L if p==1 else np.maximum(1-2*u,0)
            q=(1+c*mu**2)*kernel+(1+p)*(dxx+c*dxy)*L
            modes.append(np.linalg.cholesky(q[lag]))
    def r(a,b):
        x=a-a.mean(0)
        y=b-b.mean(0)
        return (x*y).sum(0)/np.sqrt((x*x).sum(0)*(y*y).sum(0))
    rng=np.random.default_rng(8855)
    results=[]
    for i in range(400):
        a,b,c,d=[mat@rng.normal(size=(m,500)) for mat in modes]
        xe,xo,ye,yo=a+b+c+d,a-b+c-d,a+b-c-d,a-b-c+d
        results.extend(.5*(r(xe,yo)+r(xo,ye)))
    q=np.quantile(results,[.025,.05,.95,.975])
    print(gain,len(results),np.mean(results),np.std(results,ddof=1)/np.sqrt(len(results)),q)
if __name__=='__main__':
    data=np.loadtxt('fixed.csv',skiprows=1,delimiter=',').mean(0)
    simulate('white',rho,0.,0.)
    simulate('fixed',data[0],data[3],data[6])
