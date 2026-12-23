"""Reproduce the 3000 historical allocations, then check exact integration on 20,000 allocations."""
import numpy as np,pandas as pd
scenarios=['gauss','vol','salti']
names=['null','independent','stagger','alt']
def check(t,trials=20000):
    d=pd.read_csv(f'out/nulls_{t}.csv')
    rng=np.random.default_rng(20261222)
    split=np.array([rng.permutation(399) for _ in range(trials)])
    rates=pd.read_csv("out/rates.csv",keep_default_na=False)
    orig=pd.read_csv("inputs/legacy_composite.csv",keep_default_na=False)
    grouped=[]
    for s in scenarios:
        z=d.loc[d.scenario==s].sort_values('rep')[names].to_numpy()
        batch=[]
        for k in range(0,trials,500):
            idx=split[k:k+500]
            th=np.partition(z[idx[:,:199],:3],189,axis=1)[:,189,:]
            test=z[idx[:,199:]]
            cut=np.column_stack([th[:,0],th.max(axis=1)])
            r=(test[:,:,None,:]>cut[:,None,:,None]).mean(axis=1)
            assert np.all(r[:,1]<=r[:,0])
            assert np.all(r[:,1,:3]<=(test[:,:,:3]>th[:,None,:]).mean(axis=1))
            batch.append(r)
        a=np.concatenate(batch)
        if t==360000:
            ref=orig.loc[orig.scenario==s].set_index("test").loc[names]
            np.testing.assert_allclose(a[:3000].mean(0),ref[['constant','composite']].to_numpy().T,rtol=0,atol=1.e-12)
        grouped.append(a)
    for s,a in zip(scenarios+['mean'],grouped+[np.mean(grouped,axis=0)]):
        for j,c in enumerate(['null','max']):
            for k,y in enumerate(names):
                v=a[:,j,k]
                q=rates[(rates['T']==t)&(rates.scenario==s)&(rates.rule==c)&(rates.target==y)].integrated.item()
                err=v.mean()-q;se=v.std(ddof=1)/np.sqrt(trials)
                assert abs(err)<6*se+1e-12
                yield dict(T=t,scenario=s,rule=c,target=y,exact=q,random_splits=v.mean(),difference=err,split_mc_se=se,
                           split_p05=np.quantile(v,.05),split_p95=np.quantile(v,.95))
if __name__=='__main__':
    d=pd.DataFrame([r for t in (360000,600000,960000) for r in check(t)])
    print('Legacy allocations reproduced. Maximum absolute difference vs exact integration',abs(d.difference).max())
    d.to_csv('out/split_check.csv',index=False)
