"""Cross-channel check with common positive d and exact Gaussian subsegments."""
from paired import *
from estimator import design
def run(n=4095,B=4096):
    top=(n+4)//5
    scale=np.array([np.linalg.norm(w[0]) for _,_,_,w in design(n,top)])
    h=n//2
    L=next_fast_len(n+h+1200)
    rng=np.random.default_rng(413)
    rho=.9
    d=2/np.sqrt(n)
    amp=amplitude(d,L)
    out=[]
    for j in range(0,B,32):
        F=rfft(rng.standard_normal((min(B-j,32),2,2*L)))
        F[:,1]=rho*F[:,0]+np.sqrt(1-rho*rho)*F[:,1]
        z=ewma(irfft(F[:,None,:,:]*np.stack([np.ones_like(amp),amp])[None,:,None,:])[...,:1200+n+h])[...,1200:]
        data=np.stack([z[:,:,0,:n],z[:,:,1,:n],z[:,:,1,h:]],axis=2)
        out.append(whittle(data.reshape(-1,n),top).reshape(-1,2,3,2))
    H=np.concatenate(out)
    np.save('cross_%d.npy'%n,H)
    T=(H-H.mean(0))/scale
    for i in [1,2]:
        prod=(T[:,:,0,:]*T[:,:,i,::-1]).mean(-1)
        vals=np.c_[prod,prod[:,1]-prod[:,0]]
        print('shift',0 if i==1 else h,'white,local d,paired difference',vals.mean(0)*B/(B-1),'SE',vals.std(0,ddof=1)/np.sqrt(B))
if __name__=='__main__':
    for n,B in [(1023,2048),(4095,4096),(9999,2048)]:
        print(n,B)
        run(n,B)
