"""Optional independent checks. Pass the directory of the original results ZIPs."""
from pathlib import Path
import io,sys,json,zipfile
import numpy as np
import pandas as pd
def archive(i):
    z=zipfile.ZipFile(Path(sys.argv[1])/f'risultati_EXP0{i}.zip')
    st=json.loads(z.read('stato.json'))
    assert st['finale'] and st['attesi']==st['completi']
    print(i,st['completi'])
    return z
def holm(p):
    ix=np.argsort(p)
    return np.minimum(1,np.maximum.accumulate(p[ix]*np.arange(len(p),0,-1)))[np.argsort(ix)]
def load(i):
    return np.load(io.BytesIO(archive(i).read('repliche.npz')),allow_pickle=False)
d,e=load(80),load(84)
assert np.array_equal(e['r'][:,:,3],d['r'][:,:,1])
print('Exact agreement:',e['r'][:,:,3].size)
for a in [d,e]:
    ix=np.array([k.count('USDT') for k in a['coppie']])
    g=np.stack([a['r'][...,ix==k].mean(-1) for k in range(3)],-1)
    np.testing.assert_allclose(g,a['gruppi'],atol=1e-12)
    means=g.mean(1)
    print('Group means',means[0])
    if a is d:
        m=means[:,1]
        print('Table IV',holm((m>=m[0]).mean(0)))
    else:
        m=means[:,:3].reshape(4000,-1)
        print('Table V means',holm((m>=m[0]).mean(0)))
        v=g[:,:,:3]
        y=e['anni']-e['anni'].mean()
        sl=np.einsum('t,itmg->img',y,v)/(y@y)
        u=np.stack([abs(sl),np.ptp(v,axis=1),v.std(axis=1)],1).reshape(4000,27)
        print('Slopes',sl[0,:,2])
        adj=holm((u>=u[0]).mean(0))
        np.testing.assert_allclose(adj[[2,5,8]],[.013,1,1])
        print('Table V Holm',adj[[2,5,8]])
        x=v.reshape(4000,-1)
        p=holm((x>=x[0]).mean(0))
        assert np.sum(p<=.05)==1 and np.isclose(p[8],.027)
for i,labels,n in [(85,['prezzi','passo','scenario'],199),(86,['metodo','rho','scenario'],99),(87,['metodo','scenario'],199)]:
    r=pd.read_csv(archive(i).open('repliche.csv'))
    rows=[]
    for name,g in r.groupby(labels):
        g=g.sort_values('replica')
        assert np.array_equal(g.replica,np.arange(2*n+1))
        q=np.sort(g.costante[:n])[int(.95*(n+1))-1]
        t=g.iloc[n:]
        rows.append([*name,g.costante.abs().mean(),g.indipendente.abs().mean(),(t.costante>q).mean(),(t.concorde>q).mean()])
    a=pd.DataFrame(rows,columns=labels+['absC','absB','FPR','power'])
    b=a.groupby(labels[:-1] if i==85 else labels[:1])[['absC','absB','FPR','power']].mean()
    print(b.round(6))
    if i==86:
        np.testing.assert_allclose(b.loc['DMA2','FPR'],.04)
        np.testing.assert_allclose(b.loc[['Whittle_EWMA','split_EWMA'],'absC'],[.887,.123],atol=.0005)
    if i==87:
        c=r[(r.scenario=='vol')&(r.metodo=='ewma')&(r.replica<n)].costante
        t=r[(r.scenario=='student5')&(r.metodo=='ewma')&(r.replica>=n)].costante
        hits=[(t<sorted(c)[9]).sum(),(t>sorted(c)[189]).sum()]
        print('Student 5 transfer',hits)
        assert hits==[49,1]

# Optional rank/integrated calibration check on the separate null experiment.
if len(sys.argv)>2:
    from scipy.special import expit,logit
    from scipy.stats import hypergeom,norm
    with zipfile.ZipFile(sys.argv[2]) as z:
        r=pd.read_csv(z.open('out/nulls_600000.csv'))
        rates=pd.read_csv(z.open('out/rates.csv'),keep_default_na=False)
    g=r[r.scenario=='gauss'].sort_values('rep')
    assert np.array_equal(g.rep.to_numpy(),np.arange(399))
    comparisons=g['null'].to_numpy()[None,:]>=g.independent.to_numpy()[:,None]
    np.fill_diagonal(comparisons,False)
    k=comparisons.sum(1)
    p=hypergeom.cdf(9,398,k,199).mean()
    a=hypergeom.cdf(9,397,k[:,None]-comparisons,199)
    np.fill_diagonal(a,0)
    se=(a.sum(0)/398).std()*np.sqrt(398)
    ci=expit(logit(p)+norm.ppf([.025,.975])*se/(p*(1-p)))
    print('Integrated rejection probability, jackknife SE, limits',p,se,ci)
    np.testing.assert_allclose([p,se,*ci],[.06928286875,.01282701976,.04798752201,.09904524001],atol=1e-10)
    r=rates[(rates.target=='alt')&rates.rule.isin(['max','null'])&(rates['T']>360000)].copy()
    p=r.integrated
    r['lower']=expit(logit(p)-norm.ppf(1-.05/8)*r.jk_se/p/(1-p))
    print(r[['T','scenario','rule','integrated','lower']].round(6).to_string(index=False))
