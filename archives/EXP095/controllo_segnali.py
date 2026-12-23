from modello import *
# Direct construction with complex FFT applied to the correlated innovations.
i=3;r=.9
rng=np.random.default_rng([seed,i])
L=rng.permutation(np.tile([[1,1],[1,-1],[-1,1],[-1,-1]],(12,1)))
signs=rng.permutation(np.tile([-1,1],24))
D,_=latent(i)
err=0.
for j,(hx,_) in enumerate(L):
 u,z=rng.standard_normal((2,2*n))
 if j%2:rng.integers(500,4500)
 rng.standard_normal(n)
 y=r*u+np.sqrt(1-r*r)*z
 F=np.fft.fft(y)
 Y=np.array([y]+[np.fft.ifft(F*kernel(h,n)).real for h in [.5+.02*hx,.5-.02*hx]])
 V=D[j][0]
 bank=r*V[::2]+np.sqrt(1-r*r)*V[1::2]
 for c in casi:
  if c=='filtro':
   q=np.zeros((3,n+100));t=np.arange(-100,n)
   for k in range(n+100):
    q[:,k]=.45*Y[:,t[k]]+(Y[:,t[k-1]]-.45*q[:,k-1] if k else 0)
   ref=q[:,100:]
  elif c=='mobile':
   ref=Y[:,:n].copy();ref[:,4357:7690]=Y[:,4347:7680]
  else:ref=Y[:,np.arange(n)-int(c)]
  err=max(err,abs(ref-phase(bank,c)).max())
assert err<1e-10
print('Maximum error',err)
