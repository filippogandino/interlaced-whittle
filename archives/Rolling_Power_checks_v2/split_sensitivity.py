"""Reallocate the observed replicate indices. Quantiles here measure split sensitivity only."""
import numpy as np,pandas as pd
import sys
files={120000:'short.csv',360000:'direct.csv',600000:'direct_600000.csv',960000:'direct_960000.csv'}
def run(t,path):
    df=pd.read_csv(path)
    assert len(df)==1197
    rng=np.random.default_rng(99835)
    names=['gauss','vol','salti']
    x,y=[df.pivot(index='rep',columns='scenario',values=key)[names].to_numpy().T for key in ['null','alt']]
    a=[];b=[]
    for j in range(80):
        idx=rng.permuted(np.broadcast_to(np.arange(399),(250,399)),axis=1)
        cal,test=idx[:,:199],idx[:,199:]
        q=np.partition(x[:,cal],189,axis=2)[:,:,189,None]
        a.append((x[:,test]>q).mean(axis=-1));b.append((y[:,test]>q).mean(axis=-1))
    u=np.hstack(a);v=np.hstack(b)
    def avg(z):return np.vstack([z,z.mean(axis=0)])
    for name,p,r in zip(names+['mean'],avg(u),avg(v)):
        yield dict(T=t,scenario=name,fpr=p.mean(),fpr_p05=np.quantile(p,.05),fpr_p95=np.quantile(p,.95),
                   power=r.mean(),power_p05=np.quantile(r,.05),power_p95=np.quantile(r,.95),
                   reassignments_at_least_80_pct=np.mean(r>=.8-1e-12))
if __name__=='__main__':
    last=int(sys.argv[1]) if len(sys.argv)>1 else 960000
    z=pd.DataFrame([row for t,p in files.items() if t<=last for row in run(t,p)])
    print(z.round(5).to_string(index=False))
    if last==960000:
        a=pd.read_csv('comparison.csv')
        q=a.merge(z,on=['T','scenario'])
        assert len(q)==16 and abs(q.power-q.integrated).max()<.002 and abs(q.fpr-.05).max()<.002
        z.to_csv("split_sensitivity.csv",index=False)
