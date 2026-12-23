"""Audit matched runs and estimate power, contrasts and Monte Carlo uncertainty."""
import os
for name in ['OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS']:
    os.environ[name]='1'
from validate import integrated,jk,wilson
from scipy.special import expit,logit
from scipy.stats import hypergeom,norm
import numpy as np,pandas as pd
from pathlib import Path
import sys
files={120000:'short.csv',360000:'direct.csv',600000:'direct_600000.csv',960000:'direct_960000.csv'}
scenarios=['gauss','vol','salti']
n=399
rng=np.random.default_rng(20261222)
B=9999
freq=rng.multinomial(n,np.full(n,1/n),size=B).astype(np.int32)
lookup=hypergeom.cdf(9,n-1,np.arange(n),199)
def boot(x,y):
    # Draw pairs of paths together, excluding each tested copy from its own references.
    order=np.argsort(x)
    h=np.searchsorted(x[order],y,side='left')
    ge=np.zeros((len(freq),n+1),np.int32)
    np.cumsum(freq[:,order[::-1]],axis=1,out=ge[:,:-1][:,::-1])
    k=np.maximum(0,ge[:,h]-(x>=y))
    # A missing target has weight zero. Clamp its count so lookup is defined.
    return (freq*lookup[np.minimum(k,n-1)]).sum(1)/n
def summary(t,s,m,fpr,power,est,loo,bs):
    se=jk(loo)
    assert 0<est<1
    def bound(z):return expit(logit(est)+z*se/(est*(1-est)))
    return dict(T=t,M=(t-10000)//2000+1,scenario=s,gaussian=m,split_fpr=fpr,split_power=power,
                integrated=est,jk_se=se,lo=bound(norm.ppf(.025)),hi=bound(norm.ppf(.975)),
                lower_fwer95=bound(norm.ppf(.05/8)) if t>=600000 else np.nan,
                boot_lo=np.quantile(bs,.025),boot_hi=np.quantile(bs,.975),boot_se=bs.std(ddof=1),
                gaussian_gap=m-est)
def main(last):
    sim=pd.concat([pd.read_csv(x) for x in ('results.csv','gaussian_long.csv')])
    lim=sim.query('step==2000 and W==10000 and block==10000 and delta==.02 and sign==1').set_index('T')
    assert set(lim.index)==set(files) and len(lim)==4
    stats=[];allests={};diagnostics=[]
    for t,path in files.items():
        if t>last:break
        d=pd.read_csv(path)
        assert len(d)==n*3 and not d.duplicated(['rep','scenario']).any()
        assert np.isfinite(d[['null','alt']]).all().all() and (abs(d[['null','alt']])<=1).all().all()
        m=lim.loc[t,'power']
        for s in scenarios:
            g=d[d.scenario==s].sort_values('rep')
            assert np.array_equal(g.rep.to_numpy(),np.arange(n))
            x,y=g[['null','alt']].to_numpy().T
            assert len(np.unique(x))==n
            est,loo=integrated(x,y)
            assert abs(integrated(x,x)[0]-.05)<1e-12
            bs=boot(x,y)
            # Check one bootstrap sample and selected jackknife deletes independently.
            ix=np.repeat(np.arange(n),freq[0])
            assert abs(integrated(x[ix],y[ix])[0]-bs[0])<1e-12
            for i in [0,198,199,398]:
                assert abs(integrated(np.delete(x,i),np.delete(y,i))[0]-loo[i])<1e-12
            threshold=np.sort(x[:199])[189]
            fpr=(x[199:]>threshold).mean()
            power=(y[199:]>threshold).mean()
            assert abs((np.sum(x[:199,None]>=y[None,199:],axis=0)<=9).mean()-power)<1e-12
            allests[t,s]=est,loo,bs
            stats.append(summary(t,s,m,fpr,power,est,loo,bs))
            diagnostics.append(dict(T=t,scenario=s,threshold=threshold,n_fp=round(fpr*200),n_tp=round(power*200),
                                  null_mean=x.mean(),alt_mean=y.mean(),null_sd=x.std(ddof=1),alt_sd=y.std(ddof=1),
                                  shift=y.mean()-x.mean(),standardized_shift=(y.mean()-x.mean())/x.std(ddof=1)))
        v=[np.mean(u,axis=0) for u in zip(*(allests[t,s] for s in scenarios))]
        allests[t,'mean']=v
        stats.append(summary(t,'mean',m,np.mean([q['split_fpr'] for q in stats[-3:]]),
                        np.mean([q['split_power'] for q in stats[-3:]]),*v))
    tab=pd.DataFrame(stats)
    deltas=[]
    for t in files:
        for t2 in files:
            if t2<=t or t2>last:continue
            for s in scenarios+['mean']:
                a,l,b=allests[t,s]
                c,h,d=allests[t2,s]
                deltas.append(dict(start=t,end=t2,scenario=s,increase=c-a,jk_se=jk(h-l),
                              boot_lo=np.quantile(d-b,.025),boot_hi=np.quantile(d-b,.975)))
    delta=pd.DataFrame(deltas)
    print(tab.round(5).to_string(index=False))
    print(delta.query('scenario=="mean"').round(5).to_string(index=False))
    if last==960000:
        for z,path in [(tab,'comparison.csv'),(delta,'differences.csv'),(pd.DataFrame(diagnostics),'diagnostics.csv')]:
            z.to_csv(path,index=False)
if __name__=='__main__':
    main(int(sys.argv[1]) if len(sys.argv)>1 else 960000)
