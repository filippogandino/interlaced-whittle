"""Reproduce the two Monte Carlo checks and finite score contractions."""
import os
for name in ['OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','BLIS_NUM_THREADS','OMP_NUM_THREADS']:
    os.environ[name]='1'
import numpy as np
from estimator import design,whittle,ewma
import csv
rho=.9

def weights(n,top):
    out=[]
    for mask,x,s,w in design(n,top):
        a=np.zeros(n)
        a[np.arange(5,top+1)[mask]]=w[0]
        out.append(a)
    return np.array(out)

def contraction(c,a,b):
    # Positive frequencies only, both signs of the second factor.
    n=len(c)
    kernel=abs(np.fft.fft(c)/n)**2
    return a@np.fft.ifft(np.fft.fft(kernel)*np.fft.fft(b+b[(-np.arange(n))%n])).real

def profile_checks(n=4095,B=6000):
    rng=np.random.default_rng(20261222)
    top=(n+4)//5
    scale=np.linalg.norm(weights(n,top),axis=1)
    w=weights(n,top)/scale[:,None]
    t=np.arange(-1200,n)/n
    var1=1+.8*np.cos(2*np.pi*t)
    var2=1+.8*np.cos(4*np.pi*t)
    records={s:[] for s in ('flat','one','two','ewma_one')}
    for start in range(0,B,32):
        x,y=rng.normal(size=(2,min(32,B-start),len(t)))
        z=np.concatenate((x,rho*x+np.sqrt(1-rho*rho)*y))
        for key,v in zip(records,(1,var1,var2,var1)):
            data=z*np.sqrt(v)
            if key=='ewma_one':
                data=ewma(data)
            scores=(whittle(data[:,1200:],top)-.5)/scale
            r,s=np.split(scores,2)
            records[key].append(np.column_stack([r,s]))
    with open('profiles.csv','w') as f:
        out=csv.writer(f)
        out.writerow(['profile','fit_cov_cross','MCse','fit_cov_same','MCse','linear_cross','linear_same','mean_H','B','N','top'])
        for key,v in zip(records,(np.ones(n),var1[-n:],var2[-n:],None)):
            scores=np.vstack(records[key])
            meanH=.5+np.mean(scores*np.tile(scale,2))
            a,b,c,d=(scores-scores.mean(0)).T
            row=[key]
            for product in [(a*d+b*c)/2,(a*c+b*d)/2]:
                row.extend([product.sum()/(B-1),product.std(ddof=1)/np.sqrt(B)])
            row+=([contraction(rho*v,w[0],w[1]),np.mean([contraction(rho*v,x,x) for x in w])] if v is not None else ['',''])
            row.extend([meanH,B,n,top])
            print(row,flush=True)
            out.writerow(row)

def rolling(n=9999,m=400,step=200,top=2000):
    w=weights(n,top)
    w/=np.linalg.norm(w,axis=1)[:,None]
    h=np.arange(m)
    u=step*h/n
    overlap=np.maximum(1-u,0)
    odd=.5*np.minimum(u,overlap)
    same=overlap-odd
    exact=np.array([contraction((np.arange(n)>=i*step).astype(float),*w) if i*step<n else 0 for i in h])
    np.savetxt('overlap.csv',np.c_[h,u,exact,odd,same],delimiter=',',header='lag,displacement,exact_cross,limit_cross,limit_same',comments='')
    def centered(x):
        return x[0]-2*np.sum((m-h[1:])*x[1:])/(m*(m-1))
    print('unit correlation, lag one and centered',exact[1],odd[1],centered(exact),centered(odd))
    # Limit distribution of one crossed Pearson correlation.
    rng=np.random.default_rng(12345)
    lag=abs(h[:,None]-h)
    A,B=[np.linalg.cholesky((same+sign*rho**2*odd)[lag]) for sign in [1,-1]]
    vals=[]
    for _ in range(80):
        a=A@rng.normal(size=(m,500))
        b=B@rng.normal(size=(m,500))
        x,y=a+b,a-b
        x-=x.mean(0)
        y-=y.mean(0)
        vals.extend(np.sum(x*y,axis=0)/np.sqrt(np.sum(x*x,axis=0)*np.sum(y*y,axis=0)))
    print('rho',rho,'target covariance',rho**2*centered(odd),'Pearson',np.mean(vals),'se',np.std(vals)/len(vals)**.5,'quantiles',np.quantile(vals,[.025,.975]),flush=True)
if __name__=='__main__':
    rolling()
    profile_checks()
