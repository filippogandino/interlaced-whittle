"""Independent memory paths on aligned and staggered blocks, with paired controls."""
from estimator import ewma,whittle,lfilter,np
from scipy.fft import rfft,irfft
from functools import lru_cache
import multiprocessing as mp
import time,sys,os
@lru_cache(None)
def kernel(h,n):
    k=np.arange(n,dtype=float)
    g=.5*(abs(k-1)**(2*h)-2*k**(2*h)+(k+1)**(2*h))
    lam=rfft(np.r_[g,0.,g[:0:-1]]).real
    assert min(lam)>-1e-8
    return np.sqrt(np.maximum(lam,0))
def job(params):
    rep,scenario=params
    T=int(os.environ.get("RECORD_LENGTH","360000"))
    rng=np.random.default_rng([int(os.environ.get("SIM_SEED","20261222088")),rep])
    n=T+1024
    labels=rng.permutation(np.tile([[1,1],[1,-1],[-1,1],[-1,-1]],(T//40000,1)))
    positive=np.pad(np.repeat(labels[:,0],10000),((1024,0)),mode='edge')>0
    x,z=rng.standard_normal((2,2*n))
    y=.99*x+np.sqrt(1-.99**2)*z
    def bank(x, masks):
        F=rfft(x)
        high=irfft(kernel(.52,n)*F)[:n]; low=irfft(kernel(.48,n)*F)[:n]
        return [np.where(mask,high,low) for mask in masks]
    lrng=np.random.default_rng([202612222051,rep])
    p=lrng.permutation(np.repeat([True,False],T//20000))
    yp=np.repeat(p,10000)
    def warm(q): return np.pad(q,(1024,0),mode='edge')
    bx=bank(x,[positive])[0]
    by,byi,bys=bank(y,[positive,warm(yp),warm(np.roll(yp,5000))])
    V=np.stack([x[:n],y[:n],bx,by,byi,bys])
    v=lfilter([.1],[1,-.98],rng.standard_normal(n))
    if scenario!='gauss':V*=np.exp(v-.01/(1-.98**2))
    if scenario=='salti':V+=(rng.random(n)<.0005)*rng.normal(0,8,n)
    phase=rng.integers(1,15001);p=rng.choice([-.1,.1])
    last=np.zeros((len(V),1));a=0
    for b in [*range(phase,n,15000),n]:
        R,_=lfilter([1],[1,-p],V[:,a:b],zi=p*last)
        V[:,a:b]=R;last=R[:,-1:];a=b;p=-p
    V=ewma(V)[:,1024:]
    H=np.array([whittle(np.lib.stride_tricks.sliding_window_view(row,9999)[::int(os.environ.get("STRIDE","2000"))],2000) for row in V])
    def corr(i,j):
        return .5*(np.corrcoef(H[i,:,0],H[j,:,1])[0,1]+np.corrcoef(H[i,:,1],H[j,:,0])[0,1])
    return rep,scenario,corr(0,1),corr(2,3),corr(2,4),corr(2,5)
if __name__=='__main__':
    count=int(sys.argv[1]) if len(sys.argv)>1 else 399
    start=time.time()
    with mp.Pool(int(os.environ.get("WORKERS","7"))) as pool,open(os.environ.get("OUTPUT_CSV","direct.csv"),'w') as f:
        print('rep,scenario,null,alt,independent,stagger',file=f)
        for i,row in enumerate(pool.imap(job,[(i,k) for i in range(count) for k in ('gauss','vol','salti')])):
            print(*row,sep=',',file=f,flush=True)
            if i%60==11: print(i+1,time.time()-start,flush=True)
