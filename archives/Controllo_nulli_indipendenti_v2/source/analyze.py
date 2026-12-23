"""One-sided upper test. Replicate indices, not windows, are the sampling units."""
from joint import joint
from validate import integrated,jk
from scipy.special import expit,logit
from scipy.stats import norm
import numpy as np,pandas as pd,sys
modes=['null','independent','stagger']
tests=modes+['alt']
rules=modes+['max']
scenarios=['gauss','vol','salti']
lengths=[360000,600000,960000]
def run(last):
    store={}; rows=[]; repeated=[]
    for T in lengths:
        if T>last:break
        ix=['rep','scenario']
        old=pd.read_csv(f'inputs/direct_{T}.csv').sort_values(ix).reset_index(drop=True)
        d=pd.read_csv(f'out/nulls_{T}.csv').sort_values(ix).reset_index(drop=True)
        assert len(d)==1197 and d[ix].equals(old[ix]) and not d.duplicated(ix).any()
        assert np.isfinite(d[tests]).all().all() and (abs(d[tests])<=1).all().all()
        err=np.abs(d[['null','alt']]-old[['null','alt']]).to_numpy().max()
        print('Replay',T,err,flush=True)
        assert err<1e-8
        repeated.append([T,len(d),err])
        for s in scenarios:
            g=d[d.scenario==s]
            assert np.array_equal(g.rep.to_numpy(),np.arange(399))
            z=g[modes].to_numpy()
            cuts=np.sort(z[:199],axis=0)[189]
            for t in tests:
                y=g[t].to_numpy()
                assert np.unique(y).size==399
                for c,q in zip(rules,[*cuts,max(cuts)]):
                    p,loo=joint(z,y) if c=='max' else integrated(g[c].to_numpy(),y)
                    fixed=(y[199:]>q).mean()
                    if c==t:assert abs(p-.05)<1e-12
                    if c=='max':
                        for j in modes:
                            u,v,fp,_=store[T,s,j,t]
                            assert p<=u+1e-12 and fixed<=fp+1e-12 and np.all(loo<=v+1e-12)
                    store[T,s,c,t]=(p,loo,fixed,q)
        for t in tests:
            for c in rules:
                vals=[store[T,s,c,t] for s in scenarios]
                p,loo,fp,q=[np.mean(v,axis=0) for v in zip(*vals)]
                store[T,'mean',c,t]=(p,loo,fp,np.nan)
        for s in scenarios+['mean']:
            for c in rules:
                for t in tests:
                    p,loo,fixed,q=store[T,s,c,t];se=jk(loo)
                    p0,v,_,_=store[T,s,'null',t]
                    def ci(u):return expit(logit(p)+norm.ppf(u)*se/(p*(1-p)))
                    L=ci(.05/8) if T>360000 and c=='max' and t=='alt' else np.nan
                    U=ci(1-.05/16) if T>360000 and c=='null' and t in ('independent','stagger') else np.nan
                    rows.append(dict(T=T,scenario=s,rule=c,target=t,cutoff=q,fixed=fixed,integrated=p,
                        jk_se=se,lo=ci(.025),hi=ci(.975),lower8=L,upper16=U,diff_vs_constant=p-p0,se_diff=jk(loo-v)))
    r=pd.DataFrame(rows)
    check=pd.read_csv('inputs/legacy_rank.csv',keep_default_na=False)
    a=r[(r['T']==360000)&(r.scenario!='mean')&(r.rule!='max')]
    b=a.merge(check,left_on=['scenario','rule','target'],right_on=['scenario','calibration','test'])
    assert len(b)==36 and np.max(np.abs(b.rank_average-b.integrated))<1e-12
    show=r[r.rule.isin(['null','max'])].pivot(index=['T','scenario','rule'],columns='target',values='integrated')
    print(show.round(5).to_string())
    print('Maximum rule power\n',r[r.lower8.notna()][['T','scenario','integrated','jk_se','lo','hi','lower8','diff_vs_constant','se_diff']].round(5).to_string(index=False))
    print('Baseline transfer\n',r[r.upper16.notna()][['T','scenario','target','fixed','integrated','jk_se','lo','hi','upper16']].round(5).to_string(index=False))
    if last==960000:
        r.to_csv('out/rates.csv',index=False)
        show.to_csv('out/overview.csv')
        pd.DataFrame(repeated,columns=['T','rows','max_abs_error']).to_csv('out/replay_all.csv',index=False)
        ci=[]
        for s in scenarios+['mean']:
            for c in ['null','max']:
                for t in tests:
                    a,b,*_=store[600000,s,c,t];e,f,*_=store[960000,s,c,t]
                    ci.append([s,c,t,e-a,jk(f-b)])
        pd.DataFrame(ci,columns=['scenario','rule','target','change_960k_minus_600k','jk_se']).to_csv('out/changes.csv',index=False)
    return r
if __name__=='__main__':run(int(sys.argv[1]) if len(sys.argv)>1 else 960000)
