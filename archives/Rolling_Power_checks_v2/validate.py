"""Average over all assignments of distinct simulated paths to calibration and test."""
import numpy as np,pandas as pd
from scipy.stats import hypergeom
def integrated(x,y):
    # For target i there are n-1 distinct possible reference paths.
    n=len(x)
    ge=(x[None,:]>=y[:,None]).astype(int)
    np.fill_diagonal(ge,0)
    k=ge.sum(1)
    estimate=hypergeom.cdf(9,n-1,k,199).mean()
    lookup=hypergeom.cdf(9,n-2,np.arange(n-1),199)
    delete=lookup[np.minimum(k[:,None]-ge,n-2)]
    np.fill_diagonal(delete,0)
    loo=delete.sum(0)/(n-1)
    return estimate,loo
def jk(v):return np.sqrt((len(v)-1)*np.mean((v-v.mean())**2))
def wilson(p):
    z=1.959964
    a=p+z*z/400
    b=z*np.sqrt(p*(1-p)/200+z*z/(400**2))
    return (a-b)/(1+z*z/200),(a+b)/(1+z*z/200)
def check(path):
    d=pd.read_csv(path)
    assert len(d)==1197 and not d.duplicated(['rep','scenario']).any() and not d.isna().any().any()
    out=[];loo=[]
    for mode,g in d.groupby('scenario'):
        x,y=g.sort_values('rep')[['null','alt']].to_numpy().T
        assert np.isfinite(x+y).all() and len(x)==399
        q=np.sort(x[:199])[189]
        f=(x[199:]>q).mean()
        a=(y[199:]>q).mean()
        w=wilson(a)
        p,l=integrated(x,y)
        loo.append(l)
        out.append([path,mode,q,f,a,*w,p,jk(l),x.mean(),y.mean()])
    avg=np.array([v[2:] for v in out]).mean(0)
    print(path,'averages: FPR, power, integrated, JK se',avg[1],avg[2],avg[5],jk(np.mean(loo,axis=0)))
    return out,np.mean(loo,axis=0)
if __name__=='__main__':
    prev,_=check('previous.csv')
    short,a=check('short.csv')
    direct,b=check('direct.csv')
    out=prev+short+direct
    print('difference of integrated means and paired jackknife SE',np.mean([r[7] for r in direct])-np.mean([r[7] for r in short]),jk(b-a))
    t=pd.DataFrame(out,columns='file scenario threshold fpr power lo hi integrated jk_se r0 r1'.split())
    print(t.round(5).to_string(index=False))
    t.to_csv('validation.csv',index=False)
