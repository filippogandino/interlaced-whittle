from run import *
grid=[0.,.25,.5,.75,.9,.99]
scen=['gauss','vol','salti']
old=methods[:4]
new=['LW250','wavelet_log','wavelet_Whittle','DFA','VAR','DMA2']
@lru_cache(None)
def history():
 return pd.read_csv('storico.csv').set_index(['replica','rho','scenario','metodo'])[truth]
def job2(t):
 i,r,m,exp=t
 path=Path(f'cache/{exp}_{i}_{r}_{m}.csv')
 if path.exists():return
 def hist(name):return history().loc[(i,r,m,name)].values
 if exp==91 and r>=.9: vals=dict((k,hist(k)) for k in old)
 else:
  A,L=panels(seed,i,r,m);R=A[:,1024:];U=ewma(A)[:,1024:]
  if exp==91:vals=dict(zip(old,[scores(x,L) for x in [full(R),whittle(R),full(U),whittle(U)]]))
  else:
   I=abs(np.fft.rfft(U,axis=1)[:,1:251])**2
   X=np.pad(U.cumsum(1),((0,0),(1,0)))
   d,v=np.array([E.dfa_var(x)[1:] for x in X]).T
   vals={k:hist(k) for k in old+new}
   for k,x in zip(new,[profile(-np.log(np.arange(1,251)),I,np.ones(250)),*wave(U),d,v,dma(U)]):vals[k+'_EWMA']=scores(x,L)
   assert np.allclose(scores(whittle(U),L),hist('split_EWMA'),atol=1e-8,rtol=0)
 df=pd.DataFrame([[i,r,m,k,*v] for k,v in vals.items()],columns=['replica','rho','scenario','metodo',*truth])
 assert np.isfinite(df[truth]).all().all() and df[truth].abs().max().max()<=1
 tmp=path.with_suffix('.tmp');df.to_csv(tmp,index=False);tmp.replace(path)
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--workers',type=int,default=6);p.add_argument('--n',type=int,default=199);p.add_argument('--exp',type=int,choices=[91,92],nargs='+',default=[91,92]);a=p.parse_args()
 assert 1<=a.n<=199
 Path('cache').mkdir(exist_ok=True)
 jobs=[(i,r,m,e) for i in range(a.n) for e in a.exp for r in (grid if e==91 else grid[-2:]) for m in scen]
 jobs=[j for j in jobs if j[0]>=int(os.environ.get("START","0"))]
 with mp.Pool(a.workers) as pool:
  for j,_ in enumerate(pool.imap_unordered(job2,jobs),1):
   if j%24==0:print(j,len(jobs),flush=True)
