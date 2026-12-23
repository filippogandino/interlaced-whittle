from esperimenti import *
from scipy.fft import rfft,irfft
@lru_cache(1)
def latent(i):
 rng=np.random.default_rng([seed,i])
 L=rng.permutation(np.tile([[1,1],[1,-1],[-1,1],[-1,-1]],(12,1)))
 signs=rng.permutation(np.tile([-1,1],24))
 n=11023
 data=[]
 for j,(hx,_) in enumerate(L):
  u,z=rng.standard_normal((2,2*n))
  cut=n-1-int(rng.integers(500,4500)) if j%2 else n
  v=rng.standard_normal(n)
  ex=np.random.default_rng([seed,i,99,j])
  J=(ex.random(n)<.0005)*ex.normal(0,8,n)
  vol=np.exp(lfilter([.5*np.sqrt(1-.98**2)],[1,-.98],v)-.25)
  F=rfft([u,z])
  W=irfft(np.vstack([F*kernel(.5+.02*hx,n)[:n+1],F*kernel(.5-.02*hx,n)[:n+1]]))[:,:n].copy()
  data.append((u[:n],z[:n],W,vol,J,cut,signs[j]*.1))
 return data,L
def fast(seed0,i,r,m):
 assert seed0==seed
 data,L=latent(i);R=np.empty((48,5,11023))
 s=np.sqrt(1-r*r)
 for j,(u,z,(a,b,c,d),vol,J,k,p) in enumerate(data):
  V=np.array([u,r*u+s*z,a,r*a+s*b,r*c+s*d])
  if m!='gauss':V*=vol
  if m=='salti':V+=J
  Q=lfilter([1],[1,-p],V)
  if k<11023:Q[:,k:]=lfilter([1],[1,p],V[:,k:],zi=-p*Q[:,k-1:k])[0]
  R[j]=Q
 return R.reshape(-1,11023),L
if __name__=='__main__':
 for m in scen:
  t=time.time();A,L=fast(seed,3,.75,m);print(time.time()-t)
  B,M=panels(seed,3,.75,m);print(abs(A-B).max());assert np.allclose(A,B) and np.array_equal(L,M)
