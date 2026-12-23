"""Finite Gaussian score covariance from the full Toeplitz cross-window block."""
from check import *
from scipy.special import gamma
from scipy.linalg import matmul_toeplitz

def run(n=4095,d=.3):
    top=(n+4)//5
    k=np.arange(5,top+1)
    w=weights(n,top)
    w=w[:,k]/np.linalg.norm(w,axis=1)[:,None]
    t=np.arange(n)
    spectrum=(2*np.sin(np.pi*k/n))**(-2*d)
    j=np.arange(1,2*n+1)
    ac=gamma(1-2*d)/gamma(1-d)**2*np.r_[1,np.cumprod((j-1+d)/(j-d))]
    w=w/spectrum
    for shift in (0,n//2):
        total=np.zeros((2,2))
        for start in range(0,len(k),64):
            block=k[start:start+64]
            # Cov(X_s,Y_t) = rho*ac[abs(s-t-shift)].
            right=np.exp(-2j*np.pi/n*t[:,None]*block)
            c,r=rho*ac[abs(t-shift)],rho*ac[t+shift]
            a=np.fft.fft(matmul_toeplitz((c,r),right),axis=0)/n
            moments=abs(a[k])**2+abs(a[-k])**2
            total+=w@moments@w[:,start:start+64].T
        print(shift,'raw pair matrix',total,'crossed',.5*(total[0,1]+total[1,0]))
if __name__=='__main__':
    run()
