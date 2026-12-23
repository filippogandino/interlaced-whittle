"""Finite-scale diagnostic for Theorem 6. Run from the project directory."""
import numpy as np
from scipy.signal import lfilter
from scipy.fft import rfft, irfft

def run(d=-.3, alpha=.1, warm=512, batches=256, batch=128, seed=20261223):
    n=np.array([256,512,1024,2048,4096])
    length=n[-1]+warm
    # Unit marginal variance is immaterial for the self-normalized series.
    h=np.arange(1,length+1)
    c=np.r_[1.,np.cumprod((h-1+d)/(h-d))]
    lam=rfft(np.r_[c,c[-2:0:-1]]).real
    assert min(lam)>0
    rng=np.random.default_rng(seed)
    sums=[]
    for _ in range(batches):
        white=rng.standard_normal((batch,2*length))
        x=irfft(rfft(white)*np.sqrt(lam))[:,:length]
        v=lfilter([alpha],[1,alpha-1],x*x,axis=1)
        y=x[:,warm:]/np.sqrt(v[:,warm-1:-1])
        sums.append(np.stack([z.cumsum(1)[:,n-1] for z in [x[:,warm:],y]],axis=1))
    s=np.concatenate(sums)
    print('paths, minimum embedding eigenvalue, omitted weight',len(s),lam.min(),(1-alpha)**warm)
    for name,z in zip(['X','Y'],s.transpose(1,0,2)):
        v=z.var(0,ddof=1)
        print(name,'scales',n,'variances',v)
        for i,j in [(0,1),(1,2),(2,3),(3,4),(0,4)]:
            # Paired delta-method standard error for half the log variance slope.
            a=2*np.log(n[j]/n[i])
            h=np.log(v[j]/v[i])/a
            u=(z-z.mean(0))**2/v
            se=(u[:,j]-u[:,i]).std(ddof=1)/np.sqrt(len(z))/a
            print(n[i],n[j],'H %.6f SE %.6f'%(h,se))
if __name__=='__main__':
    run()
