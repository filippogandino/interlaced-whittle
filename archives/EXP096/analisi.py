from simula import *
from scipy.stats import hypergeom
from io import StringIO
idx=np.arange(199)
P0=hypergeom.cdf(4,198,idx,99)
Q=hypergeom.cdf(4,197,idx[:-1],99)
def power(x,y):
 b=x[None,:]>=y[:,None]
 np.fill_diagonal(b,False)
 k=b.sum(1)
 v=Q[np.minimum(k[:,None]-b,197)]
 np.fill_diagonal(v,0)
 return np.r_[P0[k].mean(),v.sum(0)/198]
def avg(x):
 return np.r_[x.mean(),(x.sum()-x)/198]
def stats(v):
 se=v[1:].std()*np.sqrt(198)
 return [v[0],se,v[0]-1.96*se,v[0]+1.96*se]
def calculate(d):
 assert len(d)==199*18*7*3 and np.all(abs(d[truth].values)<=1)
 keys=['replica','rho','scenario','metodo']
 assert not d.duplicated(keys+['delta']).any()
 b=ref()
 err=abs(d[d.delta==.02].set_index(keys).loc[b.index,truth].values-b.values).max()
 assert err<1e-8
 print('Max error',err)
 V={};A={}
 for (r,s,m),g in d.groupby(['rho','scenario','metodo']):
  x=g[g.delta==.02].sort_values('replica').costante.values
  assert len(set(x))==199
  for sign,alt in [(1,'concorde'),(-1,'discorde')]:
   v=power(sign*x,sign*x)
   assert np.allclose(v,.05)
   V[str(r),s,m,alt,0.]=v
  for de,q in g.groupby('delta'):
   q=q.sort_values('replica')
   assert np.array_equal(q.replica,idx) and np.array_equal(q.costante,x)
   A[str(r),s,m,de]=abs(q.indipendente).mean()
   for sign,alt in [(1,'concorde'),(-1,'discorde')]:
    V[str(r),s,m,alt,de]=power(sign*x,sign*q[alt].values)
 cols=['rho','scenario','metodo','alternativa']
 rows=[];cross=[];cmp=[]
 for rr in [str(r) for r in rhos]+['alta','media']:
  for ss in scenari+['media']:
   cells=[(str(r),s) for r in rhos for s in scenari if (rr in [str(r),'media'] or (rr=='alta' and r>=.9)) and ss in [s,'media']]
   for alt in ['concorde','discorde']:
    for m in metodi:
     curve=[]
     for de in sorted(deltas):
      v=np.mean([V[r,s,m,alt,de] for r,s in cells],axis=0)
      curve.append(v[0])
      rows.append([rr,ss,m,alt,de,*stats(v)])
      if m!=metodi[1]:
       w=np.mean([V[r,s,metodi[1],alt,de] for r,s in cells],axis=0)
       cmp.append([rr,ss,m,alt,de,*stats(v-w)])
     j=next((k for k,y in enumerate(curve) if y>=.80),None)
     x=sorted(deltas)
     if j is None:bounds=[x[-1],None,None]
     else:
      lo,hi=x[j-1:j+1]
      bounds=[lo,hi,lo+(hi-lo)*(.8-curve[j-1])/(curve[j]-curve[j-1])]
     cross.append([rr,ss,m,alt,*bounds,int(np.any(np.diff(curve)<-1e-10))])
 pd.DataFrame(rows,columns=cols+['delta','potenza','se','low','high']).to_csv('curve.csv',index=False)
 pd.DataFrame(cross,columns=cols+['inferiore','prima_80','interpolata','non_monotona']).to_csv('soglie.csv',index=False)
 pd.DataFrame(cmp,columns=cols+['delta','differenza_vs_split','se','low','high']).to_csv('confronti.csv',index=False)
if __name__=='__main__':
 if '--csv' in sys.argv:d=pd.read_csv('repliche.csv')
 else:
  d=pd.concat([pd.read_csv(filename(i)) for i in idx],ignore_index=True)
  d.to_csv('repliche.csv',index=False)
 calculate(d)
