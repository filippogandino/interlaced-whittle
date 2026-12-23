"""Finite-grid Gaussian limit. Each batch matches the 199+200 design."""
import os
for k in ['OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS']:os.environ[k]='1'
import numpy as np
from scipy.stats import norm,t
import pandas as pd
from pathlib import Path
params=np.loadtxt(Path(__file__).with_name('fixed.csv'),delimiter=',',skiprows=1).mean(0)
mu,D,C=params[[0,3,6]]
v=1+C
r=D/v
s=2.4270140825021334
kappa=.96886215
def modes():
    for a in [1,-1]:
        for b in [1,-1]:
            yield a,b,1+a*mu**2+(1+b)*(C+a*D),1 if b==1 else 2
def avar(delta):
    total=0.
    for a,b,w,q in modes():
        lags=np.arange(1,int(np.ceil(1/(q*delta))))
        total+=(a*b-r)**2*w*w*(1+2*np.sum((1-q*delta*lags)**2))
    return total/(8*v*v)
def noise(rng,B,M,J):
    # Moving sums of J or J/2 unit steps give exact triangular covariance.
    z=[]
    for a,b,w,q in modes():
        length=J//q
        x=rng.standard_normal((B,M+length-1))
        np.cumsum(x,axis=1,out=x)
        x[:,length:]=x[:,length:]-x[:,:-length]
        z.append(x[:,length-1:]*np.sqrt(w/length)/2)
    a,b,c,d=z
    return np.stack((a+b+c+d,a-b+c-d,a+b-c-d,a-b-c+d),axis=1)
def centered(x):return x-x.mean(-1,keepdims=True)
def profile(rng,B,T,W,block,step):
    k=T//block
    assert T==k*block and k%2==0
    z=rng.permuted(np.broadcast_to(np.tile([-1.,1.],k//2),(B,k)),axis=1)
    x=np.arange(0,T-W+1,step)
    def integrate(u):
        j=u//block
        prefix=np.pad(z.cumsum(1),((0,0),(1,0)))
        return block*prefix[:,j]+(u%block)*z[:,np.minimum(j,k-1)]
    return centered((integrate(x+W)-integrate(x))/W)
def dot(a,b):return np.einsum('ij,ij->i',a,b)/a.shape[1]
def components(X,g):
    a,b,c,d=centered(X).transpose(1,0,2)
    return np.array([[dot(i,i),dot(j,j),dot(i,j),dot(i,g),dot(j,g),dot(g,g)] for i,j in [(a,d),(b,c)]])
def evaluate(U,amp,sign):
    xx,yy,xy,xg,yg,gg=U.transpose(1,0,2)
    h=amp*amp*gg
    return ((xy+amp*(sign*xg+yg)+sign*h)/np.sqrt((xx+2*amp*xg+h)*(yy+2*sign*amp*yg+h))).mean(0)
def analytic(T,W,step,block):
    M=(T-W)//step+1
    x=np.arange(M)*step
    b=np.arange(0,T,block)
    G=np.maximum(0,np.minimum(x[:,None]+W,b+block)-np.maximum(x[:,None],b))/W
    k=len(b)
    e=((G-G.mean(0))**2).sum()/M*k/(k-1)
    V=avar(step/W)
    return e,V,avar(1)*M/V
def run(T,W,step,block,iters,seed):
    rng=np.random.default_rng(seed)
    M=(T-W)//step+1
    J=W//step
    assert W%step==0
    res=[]
    for i in range(iters):
        Z=noise(rng,399,M,J) if J%2==0 else noise(rng,399,2*M,2*J)[:,:,::2]
        g=profile(rng,399,T,W,block,step)
        res.append(components(Z,g))
    U=np.concatenate(res,axis=-1)
    A=kappa*np.sqrt(W-1)/s
    e,V,me=analytic(T,W,step,block)
    rows=[]
    for sign in [1,-1]:
        null=sign*evaluate(U,0.,sign).reshape(iters,399)
        threshold=np.sort(null[:,:199],axis=1)[:,189]
        q=np.quantile(null[:,:199],.95)
        # One boundary per draw is not assumed. Evaluate every amplitude.
        for h in np.arange(0,51)*.001:
            stat=sign*evaluate(U,A*h,sign).reshape(iters,399)[:,199:]
            per=(stat>threshold[:,None]).mean(1)
            lower,upper=per.mean()+np.array([-1,1])*t.ppf(.975,iters-1)*per.std(ddof=1)/np.sqrt(iters)
            shift=np.sqrt(M)*(A*h)**2*e*(1-sign*r)/(v*np.sqrt(V))
            rows.append([T,W,step,block,M,sign,h,per.mean(),lower,upper,(stat>q).mean(),norm.cdf(shift-norm.ppf(.95)),null[:,199:].mean()*sign,null[:,199:].std(),q,me,e,V,iters])
    return pd.DataFrame(rows,columns='T W step block M sign delta power lo hi pooled local null_mean null_sd cutoff_signed effective energy V batches'.split())
def one(args):
    j,case=args
    tab=run(*case,seed=220012+j)
    tab.to_csv('run_%02d.csv'%j,index=False)
    print(j,case,tab.query('sign==1 and delta==0.02').power.values,flush=True)
if __name__=='__main__':
    import multiprocessing as mp
    cases=[(t,10000,200,10000,100) for t in (120000,240000,360000,480000,600000,720000,960000)]
    cases+=[(120000,10000,h,10000,100) for h in (100,1000,5000,10000)]
    cases+=[(120000,10000,200,b,100) for b in (2500,5000,20000,30000)]
    cases+=[(120000,20000,200,10000,100)]
    with mp.Pool(4) as pool:pool.map(one,enumerate(cases),chunksize=1)
    pd.concat([pd.read_csv('run_%02d.csv'%j) for j in range(len(cases))]).to_csv('power.csv',index=False)
