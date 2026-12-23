from avvia import *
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
names=['r_C','abs_C','abs_B','P_pos','P_neg','FP0_pos','FP0_neg','P0_pos','P0_neg']
def run(cells):
 out=P/('risultati' if len(cells)==18 else 'parziale')
 out.mkdir(exist_ok=True)
 lines=[];err=0.
 for r,m in cells:
  for i in idx:
   a=file(i,r,m).read_text().splitlines()
   if not lines:lines.append(a[0])
   lines.extend(a[1:])
 d=pd.read_csv(StringIO('\n'.join(lines)),dtype={'caso':str})
 assert len(d)==len(cells)*199*20 and not d.duplicated(['rho','scenario','replica','caso','metodo']).any()
 assert np.all(abs(d[truth].values)<=1)
 d.to_csv(out/'repliche.csv',index=False)
 V={}
 for (r,m,method),g in d.groupby(['rho','scenario','metodo']):
  x0=g[g.caso=='0'].sort_values('replica')
  ref=storico().loc[[(i,r,m,method) for i in idx]].values
  err=max(err,np.max(abs(x0[truth].values-ref)))
  z=x0.costante.values
  for c in casi:
   u=g[g.caso==c].sort_values('replica')
   assert np.array_equal(u.replica,idx)
   x,b,y,w=u[truth].values.T
   assert len(set(x))==199 and np.allclose(power(x,x),.05)
   V[r,m,c,method]=np.array([avg(x),avg(abs(x)),avg(abs(b)),power(x,y),power(-x,-w),power(z,x),power(-z,-x),power(z,y),power(-z,-w)])
 assert err<1e-8
 rows=[];contr=[]
 for r,m in cells+[(r,'media') for r in sorted(set(i for i,j in cells))]+[('media','media')]:
  A={(c,h):np.mean([v for (rr,mm,cc,hh),v in V.items() if r in [rr,'media'] and m in [mm,'media'] and c==cc and h==hh],axis=0) for c in casi for h in metodi}
  for (c,h),v in A.items():
   rows.append([r,m,c,h,*v[:,0]])
   for typ,base in [('vs_zero',A['0',h]),('vs_full',A[c,metodi[0]])]:
    if (typ=='vs_zero' and c=='0') or (typ=='vs_full' and h==metodi[0]):continue
    for name,q in zip(names,v-base):
     se=q[1:].std()*np.sqrt(198)
     contr.append([r,m,c,h,typ,name,q[0],se,q[0]-1.96*se,q[0]+1.96*se])
 cols=['rho','scenario','caso','metodo']
 pd.DataFrame(rows,columns=cols+names).to_csv(out/'sintesi.csv',index=False)
 pd.DataFrame(contr,columns=cols+['confronto','misura','delta','se','low','high']).to_csv(out/'differenze.csv',index=False)
 (out/'info.json').write_text(json.dumps(dict(celle=cells,max_err=float(err),numpy=np.__version__,scipy=scipy.__version__,pandas=pd.__version__),indent=2))
 with zipfile.ZipFile(P/('EXP095_'+out.name+'.zip'),'w',zipfile.ZIP_DEFLATED) as z:
  for f in out.iterdir():z.write(f,f.name)
 print(out,err)
if __name__=='__main__':run(list(itertools.product(rhos,scenari)))
