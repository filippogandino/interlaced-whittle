from modello import *
root=P/'checkpoint'
def file(i,r,m):return root/f'{i:03d}_{round(100*r):02d}_{m}.csv'
@lru_cache(None)
def storico():
 return pd.read_csv(P/'riferimento.csv').set_index(['replica','rho','scenario','metodo'])[truth]
def check(a,i,r,m):
 assert len(a)==20 and list(a.caso)==np.repeat(casi,2).tolist() and list(a.metodo)==metodi*10
 assert (a.replica==i).all() and (a.rho==r).all() and (a.scenario==m).all()
 assert np.all(np.abs(a[truth].values)<=1)
 err=max(abs(a.iloc[j][truth].to_numpy(float)-storico().loc[(i,r,m,name)].values).max() for j,name in enumerate(metodi))
 if err>1e-8:raise ValueError((i,r,m,err))
 return err
def worker(args):
 i,cells=args
 for r,m in cells:
  f=file(i,r,m)
  if f.exists():
   check(pd.read_csv(f,dtype={'caso':str}),i,r,m)
   continue
  a=calc(i,r,m,casi)
  check(a,i,r,m)
  tmp=f.with_suffix('.tmp');a.to_csv(tmp,index=False);tmp.replace(f)
 return i
def main():
 p=argparse.ArgumentParser()
 p.add_argument('--workers',type=int,default=5)
 p.add_argument('--rho',nargs='+',type=float,choices=rhos,default=rhos)
 p.add_argument('--scenario',nargs='+',choices=scenari,default=scenari)
 p.add_argument('--n',type=int,default=199,choices=range(1,200),metavar='N')
 a=p.parse_args()
 root.mkdir(exist_ok=True)
 lock=open(root/'lock','w');fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
 cells=list(itertools.product(a.rho,a.scenario))
 t=time.monotonic()
 with mp.Pool(a.workers) as pool:
  for k,i in enumerate(pool.imap_unordered(worker,[(i,cells) for i in range(a.n)]),1):
   print(f'{k}/{a.n} replica {i} tempo {time.monotonic()-t:.1f} s',flush=True)
 if a.n==199:
  from analisi import run
  run(cells)
if __name__=='__main__':main()
