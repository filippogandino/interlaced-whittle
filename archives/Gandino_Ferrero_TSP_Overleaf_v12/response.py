"""Compute local response without time-series simulation."""
import numpy as np
from scipy.special import roots_legendre
from scipy.integrate import quad
def coefficients(alpha,Q,H):
    r=1-alpha
    x,w=roots_legendre(Q)
    t=(1+x)/(1-x)
    w=w*2/(1-x)**2
    j=np.arange(1+int(np.ceil(np.log(1.e-20)/np.log(r))))
    weights=alpha*r**j
    u=t**2
    def loglap(u):
        # q-products via the functional equation on a log grid are unnecessary.
        return -.5*np.log1p(2*u[...,None]*weights).sum(-1)
    v=np.exp(loglap(u))
    c=np.sum(w*2*t*v)
    inf=(np.sum(w*v)*2/np.sqrt(np.pi))**2/c
    # L(s+r^h t) at all h by recurrence L(z)=(1+2 alpha z)^(-1/2)L(rz)
    # Interpolate log(L) with a spline on a log(1+z) grid.
    from scipy.interpolate import CubicSpline
    grid=np.linspace(0,np.log1p(2*u.max()),8193)
    spline=CubicSpline(grid,loglap(np.expm1(grid)))
    wf=w*2/np.sqrt(np.pi)
    v=np.ones_like(u)
    arr=[]
    for h in range(1,H+1):
        a=1+2*u*alpha*r**(h-1)
        v/=np.sqrt(a)
        mat=np.exp(spline(np.log1p(u[:,None]+r**h*u[None,:])))
        arr.append(wf@mat@(wf*v/a)/c)
    return c,inf,np.array(arr)
def x(u):
    f=2*np.sin(np.pi*u)
    return np.array([-2*np.log(f),f**2])
def projected(nu,H):
    def av(g):return quad(g,0,nu,epsabs=2e-12,limit=300)[0]/nu
    mu=np.array([av(lambda u:x(u)[i]) for i in range(2)])
    G=np.array([[av(lambda u:(x(u)-mu)[i]*(x(u)-mu)[j]) for j in range(2)] for i in range(2)])
    a=np.linalg.inv(G)[0]
    # weighted quadrature with log singularity removed analytically
    from scipy.special import sici
    h=np.arange(1,H+1)
    om=2*np.pi*h
    sine=sici(om*nu)[0]
    def smooth(u):
        return a@np.array([-2*np.log(2*np.pi*np.sinc(u)),4*np.sin(np.pi*u)**2])-a@mu
    return 2/nu*(np.array([quad(smooth,0,nu,weight='cos',wvar=z,epsabs=1e-12)[0] for z in om])+2*a[0]*(sine-np.log(nu)*np.sin(om*nu))/om)
def finite(n,lam,inf):
    h=np.arange(1,n)
    raw=[]
    for p in (0,1):
        k=np.arange(5,(n+4)//5+1)
        k=k[k%2==p]
        X=x(k/n);Z=X-X.mean(1)[:,None]
        a=np.linalg.lstsq(Z,[1,0],rcond=None)[0]
        v=np.zeros(n);v[k]=a
        weights=2*np.fft.fft(v).real[1:]*(1-h/n)/h
        raw.append([weights.sum(),weights@np.r_[lam,np.full(n-1-len(lam),inf)]])
    return np.mean(raw,0)
if __name__=='__main__':
    H=600
    for Q in (48,96):
        c,inf,lam=coefficients(.04,Q,H)
        print('order, c, lambda_inf, lambda_1, lambda_2, lambda_600',Q,c,inf,lam[0],lam[1],lam[-1])
        for nu in (.1,.2,.4):
            P=projected(nu,H)
            corr=np.cumsum(P*(lam-inf)/np.arange(1,H+1))
            print(nu,'p1',P[0],'kappa, truncation at 200,400,600',inf+corr[[199,399,599]])
            if nu==.2 and Q==96:
                np.savetxt('coefficients.csv',np.c_[np.arange(1,H+1),lam,P],header='lag,lambda,p',delimiter=',',comments='')
        for n in (2499,9999):print('finite',n,finite(n,lam,inf))
