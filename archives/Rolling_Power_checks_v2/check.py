"""Audit triangular simulation and variance expression by dense Gaussian matrices."""
from power import *
from analytic import moments
rng=np.random.default_rng(8554)
for J in (1,5,50):
    M=9
    P=np.eye(M)-np.ones((M,M))/M
    u=abs(np.subtract.outer(np.arange(M),np.arange(M)))/J
    L=np.maximum(0,1-u)
    o=np.minimum(u,L)/2
    mats=[]
    for i in range(4):
        row=[]
        for j in range(4):
            same=i//2==j//2
            row.append((1 if same else mu*mu)*(o if i%2!=j%2 else L-o)+L*(C if same else D))
        mats.append(row)
    K=np.block(mats)
    F=np.array([[1,b,a,a*b] for a in [1,-1] for b in [1,-1]])*.5
    R=np.kron(F,np.eye(M))
    diag=R@K@R.T
    from scipy.linalg import block_diag
    expected=block_diag(*[w*np.maximum(0,1-q*u) for a,b,w,q in modes()])
    err=abs(diag-expected).max()
    assert err<1e-12
    cp,tr,sq,k=moments(M,J,1)
    g=centered(rng.normal(size=M))
    A=.8
    for sign in (1,-1):
        m=A*np.kron([1,1,sign,sign],g)
        den=tr.sum()/4+A*A*(g@g)
        t=(tr@cp/4+sign*A*A*(g@g))/den
        Q=np.kron((np.eye(4)[::-1]-t*np.eye(4))/4,P)
        V=2*np.trace(Q@K@Q@K)+4*m@Q@K@Q@m
        e1=(cp-t)**2@sq/8
        k=expected[:M,:M] if sign==1 else expected[2*M:3*M,2*M:3*M]
        e2=A*A*(1-t*sign)**2*(g@k@g)
        assert abs(V-e1-e2)<1e-10
        print('J, direction, mode error, variance error',J,sign,err,abs(V-e1-e2))
    arr=[]
    for _ in range(50):
        Z=noise(rng,500,M,J) if J%2==0 else noise(rng,500,2*M,2*J)[:,:,::2]
        arr.append(Z.reshape(500,-1))
    print('max absolute MC deviation',abs(np.cov(np.vstack(arr),rowvar=False)-K).max())
d=pd.read_csv('results.csv')
assert len(d)==22*51*2
assert not d.duplicated(['T','W','step','block','sign','delta']).any()
assert d.power.between(0,1).all()
assert np.allclose(d[d.step==10000].effective,12)
print('Rows validated',len(d))
