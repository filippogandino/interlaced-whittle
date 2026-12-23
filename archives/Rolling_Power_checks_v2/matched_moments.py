"""Replay signed Gaussian trajectories and verify the four comparison points."""
from power import *
def matched(T,seed):
    rng=np.random.default_rng(seed)
    W=10000; step=2000; M=(T-W)//step+1
    null=[];alt=[];power=[]
    for _ in range(100):
        Z=noise(rng,399,2*M,10)[:,:,::2]
        g=profile(rng,399,T,W,W,step)
        U=components(Z,g)
        x=evaluate(U,0.,1)
        y=evaluate(U,kappa*np.sqrt(W-1)*.02/s,1)
        power.append(np.mean(y[199:]>np.sort(x[:199])[189]))
        null.extend(x);alt.extend(y)
    return dict(T=T,model_power=np.mean(power),null_mean=np.mean(null),alt_mean=np.mean(alt),
                null_sd=np.std(null,ddof=1),alt_sd=np.std(alt,ddof=1),
                shift=np.mean(alt)-np.mean(null),standardized_shift=(np.mean(alt)-np.mean(null))/np.std(null,ddof=1))
if __name__=="__main__":
    d=pd.concat([pd.read_csv(x) for x in ('results.csv','gaussian_long.csv')])
    ref=d.query('step==2000 and W==10000 and block==10000 and delta==.02 and sign==1').sort_values('T')
    tab=pd.DataFrame([matched(int(t),220012+j) for j,t in enumerate(ref['T'],20)])
    np.testing.assert_allclose(ref.power,tab.model_power,atol=1e-12,rtol=0)
    print(tab.to_string(index=False))
    tab.to_csv('gaussian_moments.csv',index=False)
