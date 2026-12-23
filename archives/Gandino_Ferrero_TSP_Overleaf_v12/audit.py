"""Independent finite-sample identities. No imports from the Monte Carlo code."""
import os
for k in ['OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS']:os.environ[k]='1'
import numpy as np
from itertools import product
from scipy.integrate import quad
from scipy.special import gamma
from scipy.linalg import toeplitz
def basis(n,p):
    # Wider band for small N (31 to 128) keeps both parity designs full rank.
    # The long-grid quadrature check below uses the experimental band nu=.2.
    k=np.arange(5,int(.43*n)+1)
    k=k[k%2==p]
    f=2*np.sin(np.pi*k/n)
    X=np.column_stack([-2*np.log(f),f**2])
    Z=X-X.mean(0)
    a=np.linalg.lstsq(Z.T,[1,0],rcond=None)[0]
    w=a/np.linalg.norm(a)
    F=np.exp(-2j*np.pi*k[:,None]*np.arange(n)/n)/np.sqrt(n)
    K=(F.conj().T@(w[:,None]*F)).real
    assert np.max(abs(K.diagonal()))<1e-12
    assert np.max(abs(np.diag(K,1)))<1e-12
    assert abs(np.linalg.norm(K)**2-.5)<1e-11
    return k,w,K
rng=np.random.default_rng(763)
errors=[];exact=[]
for n in (31,32,63,64,127,128):
    for p,q in product(range(2),repeat=2):
        k,a,A=basis(n,p)
        l,b,B=basis(n,q)
        for h in (0,1,n//3,n//2,n-1,n):
            c=rng.uniform(-1,1,n-h)
            C=np.zeros((n,n))
            C[h:,:n-h]=np.diag(c)
            f=np.fft.fft(np.r_[np.zeros(h),c])/n
            direct=2*np.trace(A@C@B@C.T)
            d=k[:,None]-l
            s=k[:,None]+l
            spec=a@(abs(f[d%n])**2+abs(f[s%n])**2)@b
            errors.append(abs(spec-direct))
        if p!=q and n%2==0:
            C=np.diag(np.tile(rng.uniform(-1,1,n//2),2))
            exact.append(abs(2*np.trace(A@C@B@C.T)))
print('trace vs Fourier',len(errors),max(errors),'half-period even N',len(exact),max(exact))
assert max(errors+exact)<1e-11
# Enumerate common signs on a short overlapping pair, allowing generic centered weights.
n,h=10,3
sign=np.array(list(product([-1,1],repeat=n+h)))
x,y=rng.normal(size=(2,n))
def form(k,x,S):
    F=np.exp(-2j*np.pi*np.array(k)[:,None]*np.arange(n)/n)/np.sqrt(n)
    w=np.array([1.,-1.])/np.sqrt(2)
    return abs((S*x)@F.T)**2@w,(F.conj().T@(w[:,None]*F)).real
u,A=form([2,4],x,sign[:,:n])
v,B=form([1,3],y,sign[:,h:])
z=x[h:]*y[:n-h]
s=sum(4*A[0,j]*B[0,j]*(z[:-j]@z[j:]) for j in range(1,len(z)))
error=abs(s-np.mean((u-u.mean())*(v-v.mean())))
print('common signs',len(sign),'error',error)
assert error<1e-12
# Fractional spectral bias: independent quadrature of Fejer convolution vs Toeplitz.
errs=[]
for d in (-.43,.30,.45):
    n=63
    j=np.arange(1,n)
    ac=gamma(1-2*d)/gamma(1-d)**2*np.r_[1,np.cumprod((j-1+d)/(j-d))]
    for k in (5,11,23):
        v=k/n
        g=np.exp(2j*np.pi*v*np.arange(n))/np.sqrt(n)
        ratio=(2*np.sin(np.pi*v))**(-2*d)
        direct=(g.conj()@toeplitz(ac)@g).real/ratio
        def pair(u):
            F=lambda z:n*(np.sinc(n*z)/np.sinc(z))**2
            return (F(u-v)+F(u+v))*(np.sin(np.pi*u)/np.sin(np.pi*v))**(-2*d)
        value=quad(pair,0,.5,epsabs=1e-10,epsrel=1e-10,limit=500)[0]
        errs.append(abs(value-direct))
print('fractional quadrature',len(errs),max(errs))
assert max(errs)<1e-8
# Matrix expression for E centered covariance with zero diagonal.
m=400
u=abs(np.subtract.outer(np.arange(m),np.arange(m)))*200/9999
P=np.eye(m)-1/m
R=.5*np.minimum(u,np.maximum(1-u,0))
v=np.trace(P@R)/(m-1)
print('unit centering',v)
assert abs(v+.029367551416795815)<1e-12
# Check the coefficient factor via direct integration of regressors on (0,.2).
def x(u):
    f=2*np.sin(np.pi*u)
    return np.array([-2*np.log(f),f*f])
def avg(g):return 5*quad(g,0,.2,epsabs=1e-11,limit=300)[0]
mu=np.array([avg(lambda u:x(u)[i]) for i in range(2)])
G=np.array([[avg(lambda u:(x(u)-mu)[i]*(x(u)-mu)[j]) for j in range(2)] for i in range(2)])
a=np.linalg.inv(G)[0]
phi=lambda u:a@(x(u)-mu)/np.sqrt(a[0])
b=np.array([np.sqrt(.1)*avg(lambda u:phi(u)*np.cos(2*np.pi*u*h)) for h in (1,2,7,23)])
for n in (10001,10000):
    for p in (0,1):
        k=np.arange(5,n//5+1)
        k=k[k%2==p]
        X=x(k/n)
        Z=X-X.mean(1)[:,None]
        w=np.linalg.lstsq(Z,[1,0],rcond=None)[0]
        bh=np.cos(2*np.pi*np.outer([1,2,7,23],k)/n)@(w/np.linalg.norm(w))/np.sqrt(n)
        print('max finite discrepancy B_h',n,p,max(abs(b-bh)))
print('B_h from continuous integrals',b)

from coefficients import weights
from response import coefficients, finite
from figures.overlap import values
from pathlib import Path
s,B=weights()
assert abs(s-2.4270141)<5e-8 and abs(B[0])<1e-12
mass=4*B@B
assert abs(mass-.498449930225)<1e-10
print('B1, partial sum, residual', B[0],mass,.5-mass)
_,tail,lam=coefficients(.04,96,600)
kappa=tail+np.sum(2*s*B[:600]*(lam-tail)/np.arange(1,601))
linear=finite(9999,lam,tail)
print('kappa limit, finite (raw and EWMA)', kappa,linear)
assert abs(kappa-.96886215)<1e-8
assert abs(linear[1]-.96681811)<1e-8
tab=values()
np.testing.assert_allclose(tab,np.loadtxt(Path(__file__).parent/'figures/overlap.csv',delimiter=',',skiprows=1),rtol=0,atol=1e-12)
h,u,exact,odd,same=tab.T
m=len(h)
centered=exact[0]-2*np.sum((m-h[1:])*exact[1:])/(m*(m-1))
np.testing.assert_allclose([exact[1],odd[1],centered],[.00898119454349,.01000100010001,-.02869803404712],rtol=0,atol=1e-12)
print('overlap, limit and finite centering',exact[1],odd[1],centered)
