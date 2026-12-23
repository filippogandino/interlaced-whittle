import numpy as np,pandas as pd,ctypes as ct,subprocess
from math import comb
from functools import lru_cache
subprocess.run('g++ -O3 -shared -fPIC joint.cpp -o joint.so'.split(),check=True)
fn=ct.CDLL('./joint.so').evaluate
fn.argtypes=[ct.c_void_p,ct.c_int,ct.c_int,ct.c_void_p];fn.restype=None
@lru_cache(None)
def prob(n):
 return np.array([sum(comb(k,j)*comb(n-k,99-j) for j in range(5))/comb(n,99) for k in range(n+1)])
def joint(h,n):
 h=np.ascontiguousarray(h,dtype=np.int32)
 out=np.empty(len(h))
 fn(h.ctypes.data,len(h),n,out.ctypes.data)
 return out
S=['gauss','vol','salti'];M=['Whittle_EWMA','split_EWMA']
R=[0,.25,.5,.75,.9,.99]
def calc(X,Y):
 masks=(X[:,None,:]>=Y[None,:,None])
 code=masks.astype(int).transpose(1,2,0)@np.array([1,2,4])
 np.fill_diagonal(code,0)
 h=np.stack([(code==j).sum(1) for j in range(8)],1)
 h[:,0]-=1
 result=[]
 for b in masks:
  np.fill_diagonal(b,False)
  k=b.sum(1)
  a=prob(198)[k]
  v=prob(197)[np.minimum(k[:,None]-b,197)]
  np.fill_diagonal(v,0)
  result.append(np.r_[a.mean(),v.sum(0)/198])
 a=joint(h,198)
 hh=h[:,None,:]-np.eye(8,dtype=int)
 hh[hh.min(2)<0]=h[0]-np.eye(8,dtype=int)[h[0].argmax()]
 v=joint(hh.reshape(-1,8),197).reshape(-1,8)[np.arange(199)[:,None],code]
 np.fill_diagonal(v,0)
 result.append(np.r_[a.mean(),v.sum(0)/198])
 result=np.array(result)
 assert np.all(result[3]<=result[:3]+1e-12)
 return result
if __name__=='__main__':
 d=pd.read_csv('pannelli.csv')
 rows=[];arr=[]
 for r in R:
  for m in M:
   g=[d[(d.rho==r)&(d.metodo==m)&(d.scenario==s)].sort_values('replica') for s in S]
   assert all(np.array_equal(z.replica,np.arange(199)) and z.costante.nunique()==199 for z in g)
   X=np.array([z.costante for z in g])
   for i,z in enumerate(g):
    for sign,alt in [(1,'concorde'),(-1,'discorde')]:
     f=calc(sign*X,sign*z.costante.to_numpy())
     p=calc(sign*X,sign*z[alt].to_numpy())
     assert np.allclose(f[i],.05)
     for j,c in enumerate(S+['max']):
      rows.append([r,m,S[i],alt,c]);arr.append([f[j],p[j]])
   print(r,m,flush=True)
 a=np.array(arr)
 np.save('stime.npy',a)
 t=pd.DataFrame(rows,columns='rho metodo test alternativa calibrazione'.split())
 for k,n in enumerate(['FPR','potenza']):
  t[n]=a[:,k,0];t['se_'+n]=a[:,k,1:].std(1)*np.sqrt(198)
 t.to_csv('celle.csv',index=False)
