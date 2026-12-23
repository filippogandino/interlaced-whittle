from base import *
@lru_cache(None)
def kernel(h,n):
 k=np.arange(n,dtype=float);g=.5*(abs(k-1)**(2*h)-2*k**(2*h)+(k+1)**(2*h))
 v=np.fft.fft(np.r_[g,0.,g[:0:-1]]).real
 if v.min()<-1e-8:raise ValueError('Embedding')
 return np.sqrt(np.maximum(v,0))
def generate(seed,rep,rho,mode,amp,length):
 rng=np.random.default_rng([seed,rep])
 labels=rng.permutation(np.tile([[1,1],[1,-1],[-1,1],[-1,-1]],(12,1)))
 signs=rng.permutation(np.tile([-1,1],24))
 n=length+1024;R=np.empty((48,5,n))
 for j,(hx,hy) in enumerate(labels):
  u,z=rng.standard_normal((2,2*n))
  y=rho*u+np.sqrt(1-rho*rho)*z
  vol=lfilter([1],[1,-.98],rng.standard_normal(n)*.1)
  scale=1 if mode=='gauss' else np.exp(vol-.01/(1-.98**2))
  jumps=(rng.random(n)<.0005)*rng.normal(0,8,n)
  if mode!='salti':jumps[:]=0
  cut=n-1-int(rng.integers(500,4500)) if j%2 else n
  p=amp*signs[j]
  U,Y=np.fft.fft(u),np.fft.fft(y)
  for k,(driver,h) in enumerate([(U,.5),(Y,.5),(U,.5+.02*hx),(Y,.5+.02*hx),(Y,.5-.02*hx)]):
   v=np.fft.ifft(kernel(h,n)*driver).real[:n]*scale+jumps
   r=lfilter([1],[1,-p],v)
   if cut<n:r[cut:]=lfilter([1],[1,p],v[cut:],zi=[-p*r[cut-1]])[0]
   R[j,k]=r
 return R.reshape(240,n),labels
truth=['costante','indipendente','concorde','discorde']
def score(x,L,top):
 H=whittle(x,top).reshape(48,5,2)
 def cross(a,b):
  return .5*(np.corrcoef(a[:,0],b[:,1])[0,1]+np.corrcoef(a[:,1],b[:,0])[0,1])
 return [cross(H[:,0],H[:,1]),cross(H[:,2],H[np.arange(48),np.where(L[:,0]==L[:,1],3,4)]),cross(H[:,2],H[:,3]),cross(H[:,2],H[:,4])]
def frames(valid,conditions,variants,root):
 rows=[]
 for i,A in sorted(valid.items()):
  rep,k=divmod(i,len(conditions))
  for name,z in zip(variants,A):rows.append([rep,*conditions[k],name,*z])
 d=pd.DataFrame(rows,columns=['replica','rho','scenario','phi','variante',*truth])
 d['contrasto']=(d.concorde-d.discorde)/2
 d['abs_costante']=abs(d.costante);d['abs_indipendente']=abs(d.indipendente)
 f=root/'repliche.csv';d.to_csv(f,index=False)
 return d,[f]
