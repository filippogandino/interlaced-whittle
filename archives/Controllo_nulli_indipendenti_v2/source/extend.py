"""Reproduce the direct.py paths, computing their common fGn pair only once."""
import os
for name in ['OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS']:
    os.environ[name]='1'
from fastbank import rfft,irfft
from null_control import np, kernel, lfilter, ewma, whittle, mp, sys, time
from pathlib import Path
import copy,csv
def group(task):
    T,rep=task
    assert T in (120000,360000,600000,960000)
    n=T+1024
    rng=np.random.default_rng([20261222088,rep])
    labels=rng.permutation(np.tile([[1,1],[1,-1],[-1,1],[-1,-1]],(T//40000,1)))
    positive=np.pad(np.repeat(labels[:,0],10000),((1024,0)),mode='edge')>0
    x,z=rng.standard_normal((2,2*n))
    y=.99*x+np.sqrt(1-.99**2)*z
    del z
    lrng=np.random.default_rng([202612222051,rep])
    p=lrng.permutation(np.repeat([True,False],T//20000))
    yp=np.repeat(p,10000)
    def warm(q):return np.pad(q,(1024,0),mode='edge')
    def bank(x,*masks):
        F=rfft(x)
        hi=irfft(kernel(.52,n)*F)[:n]
        lo=irfft(kernel(.48,n)*F)[:n]
        return [np.where(m,hi,lo) for m in masks]
    base=np.stack([x[:n],y[:n],*bank(x,positive),*bank(y,positive,warm(yp),warm(np.roll(yp,5000)))])
    del x,y
    v=lfilter([.1],[1,-.98],rng.standard_normal(n))
    mul=np.exp(v-.01/(1-.98**2))
    def evalcase(scenario,rng):
        V=base.copy() if scenario=='gauss' else base*mul
        if scenario=='salti':V+=(rng.random(n)<.0005)*rng.normal(0,8,n)
        phase=rng.integers(1,15001);p=rng.choice([-.1,.1])
        last=np.zeros((6,1));a=0
        for b in [*range(phase,n,15000),n]:
            R,_=lfilter([1],[1,-p],V[:,a:b],zi=p*last)
            V[:,a:b]=R;last=R[:,-1:];a=b;p=-p
        H=np.array([whittle(np.lib.stride_tricks.sliding_window_view(ewma(row)[1024:],9999)[::2000],2000) for row in V])
        assert H.shape==(6,1+(T-10000)//2000,2) and np.isfinite(H).all()
        def corr(i,j):
            return .5*(np.corrcoef(H[i,:,0],H[j,:,1])[0,1]+np.corrcoef(H[i,:,1],H[j,:,0])[0,1])
        return rep,scenario,corr(0,1),corr(2,3),corr(2,4),corr(2,5)
    return [evalcase(k,copy.deepcopy(rng)) for k in ('gauss','vol','salti')]
if __name__=='__main__':
    count=399
    start=time.monotonic()
    with mp.Pool(int(sys.argv[1]) if len(sys.argv)>1 else 8) as pool:
        for t in (600000,960000):
            path=Path(f'out/nulls_{t}.csv')
            done=0
            if path.exists():
                with path.open() as f:
                    data=list(csv.DictReader(f))
                    assert len(data)%3==0
                    done=len(data)//3
                    assert [int(r['rep']) for r in data]==[i//3 for i in range(len(data))]
            with path.open('a') as f:
                out=csv.writer(f)
                if not done:out.writerow(['rep','scenario','null','alt','independent','stagger'])
                for i,rows in enumerate(pool.imap(group,[(t,i) for i in range(done,count)]),done+1):
                    out.writerows(rows);f.flush()
                    if i%10==0 or i in (1,399):print(t,i,round(time.monotonic()-start,1),flush=True)
