"""Average over all common calibration splits under three matched null models."""
from pathlib import Path
import ctypes as ct
import numpy as np
from validate import integrated
lib=ct.CDLL(str(Path(__file__).with_name('count_ranks.so').resolve()))
lib.ranks.argtypes=[ct.c_int,ct.c_int,ct.c_void_p,ct.c_void_p]
lib.ranks.restype=None
def count(c,draws=199):
    c=np.ascontiguousarray(c,dtype=np.int32)
    assert c.ndim==2 and c.shape[1]==8 and (c>=0).all() and (c.sum(1)>draws).all()
    result=np.empty((len(c),9),dtype=np.float64)
    lib.ranks(len(c),draws,c.ctypes.data,result.ctypes.data)
    assert np.isfinite(result).all() and result.min()>=0 and result.max()<1+1e-10
    np.testing.assert_allclose((c*result[:,1:]).sum(axis=1)/c.sum(axis=1),result[:,0],rtol=1e-10,atol=1e-12)
    return result
def joint(nulls,test):
    n=len(test)
    assert nulls.shape==(n,3)
    mask=(nulls[None,:,:]>=test[:,None,None]) @ np.array([1,2,4],dtype=np.int8)
    np.fill_diagonal(mask,8)
    counts=np.stack([(mask==j).sum(1) for j in range(8)],axis=1)
    assert np.all(counts.sum(1)==n-1)
    p=count(counts)
    q=np.column_stack([p[:,1:],np.zeros(n)])
    loo=q[np.arange(n)[:,None],mask].sum(0)/(n-1)
    return p[:,0].mean(),loo
if __name__=='__main__':
    from itertools import combinations
    from scipy.stats import hypergeom
    rng=np.random.default_rng(55013)
    # Tiny samples: enumerate all subsets and all single deletions.
    combos=np.array(list(combinations(range(17),11)))
    incl=np.zeros((len(combos),17),dtype=int)
    incl[np.arange(len(combos))[:,None],combos]=1
    errs=[]
    for it in range(30):
        a=(rng.random((17,3))<rng.uniform(.5,1.0,size=(1,3))).astype(int)
        cats=a@np.array([1,2,4])
        c=np.bincount(cats,minlength=8)
        out=count(c[None,:],11)[0]
        good=(incl@a<=9).all(1)
        errs.append(abs(out[0]-good.mean()))
        for i,k in enumerate(cats):errs.append(abs(out[1+k]-good[incl[:,i]==0].mean()))
    print("Maximum enumeration error",max(errs));assert max(errs)<1e-12
    x=rng.normal(size=399);y=rng.normal(size=399)
    a,b=integrated(x,y);e,f=joint(np.repeat(x[:,None],3,axis=1),y)
    print("Coincident-null reduction",abs(e-a),max(abs(b-f)))
    np.testing.assert_allclose(b,f,rtol=0,atol=1e-12);assert abs(e-a)<1e-12
    X=rng.normal(size=(399,3))
    a,b=joint(X,y)
    for i in [0,198,199,398]:
        e,_=joint(np.delete(X,i,axis=0),np.delete(y,i))
        print("Delete",i,"error",abs(e-b[i]));assert abs(e-b[i])<1e-12
