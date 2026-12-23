from esperimenti import *
from io import StringIO
out=Path('risultati');out.mkdir(exist_ok=True)
def load(exp):
 paths=sorted(Path('cache').glob(f'{exp}_*.csv'))
 assert len(paths)==199*(18 if exp==91 else 6),len(paths)
 lines=[f.read_text().splitlines() for f in paths]
 d=pd.read_csv(StringIO('\n'.join([lines[0][0]]+[s for l in lines for s in l[1:]])))
 assert not d.duplicated(['replica','rho','scenario','metodo']).any()
 assert d[truth].abs().max().max()<=1 and not d.isna().any().any()
 d.sort_values(['rho','scenario','metodo','replica'],inplace=True)
 d.to_csv(out/f'EXP0{exp}_repliche.csv',index=False)
 return d
def stat(x,cal,test):
 c,i,p,m=x.T
 def reject(null,target,s):
  u=s*null[cal];q=np.partition(u,-5,axis=1)[:,-5]
  return (s*target[test]>q[:,None]).mean(1)
 return np.column_stack([np.abs(c[cal]).mean(1)*99/199+np.abs(c[test]).mean(1)*100/199,np.abs(i[cal]).mean(1)*99/199+np.abs(i[test]).mean(1)*100/199,*[reject(n,y,s) for n in (c,i) for y,s in [(n,1),(n,-1),(p,1),(m,-1)]]])
names=['abs_C','abs_I','FP_C_pos','FP_C_neg','P_C_pos','P_C_neg','FP_I_pos','FP_I_neg','P_I_pos','P_I_neg']
def analyze(exp,d,B=2000):
 rng=np.random.default_rng(20261223091)
 cal=np.vstack([np.arange(99),rng.integers(0,99,(B,99))])
 test=np.vstack([np.arange(99,199),rng.integers(99,199,(B,100))])
 data={}
 for k,g in d.groupby(['rho','scenario','metodo']):
  assert np.array_equal(g.replica,np.arange(199))
  data[k]=stat(g[truth].values,cal,test)
 rows=[];diff=[]
 for r in (grid if exp==91 else grid[-2:])+['media']:
  for sc in (scen+['media']):
   if r=='media' and sc!='media':continue
   vals={k:np.mean([v for (rr,ss,kk),v in data.items() if kk==k and r in (rr,'media') and sc in (ss,'media')],0) for k in sorted(d.metodo.unique())}
   for k,v in vals.items():
    rows.append([r,sc,k,*v[0]])
    base=[]
    if k.endswith('_EWMA'):base.append(k[:-5])
    if k.startswith('split'):base.append(k.replace('split','Whittle'))
    if exp==92 and k.endswith('_EWMA') and k not in old:base.append('split_EWMA')
    for b in base:
     delta=v-vals[b]
     for n,z,lo,hi in zip(names,delta[0],*np.quantile(delta[1:],[.025,.975],axis=0)):
      diff.append([r,sc,k,b,n,z,lo,hi])
 tab=pd.DataFrame(rows,columns=['rho','scenario','metodo',*names])
 tab.to_csv(out/f'EXP0{exp}_sintesi.csv',index=False)
 pd.DataFrame(diff,columns=['rho','scenario','A','B','metrica','A_meno_B','low','high']).to_csv(out/f'EXP0{exp}_differenze.csv',index=False)
 print(tab[(tab.scenario=='media') & ((tab.rho=='media') if exp==92 else tab.metodo.str.endswith('_EWMA'))].round(4).to_string(index=False),flush=True)
if __name__=='__main__':
 for e in [91,92]:analyze(e,load(e))
