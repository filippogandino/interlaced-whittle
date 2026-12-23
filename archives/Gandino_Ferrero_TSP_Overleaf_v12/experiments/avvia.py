import esperimenti as e
from veloce import *
def one(i):
 e.panels=fast
 for exp in [91,92]:
  for r in (grid if exp==91 else grid[-2:]):
   for m in scen:job2((i,r,m,exp))
 return i
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--workers',type=int,default=5);p.add_argument('--start',type=int,default=0);p.add_argument('--end',type=int,default=199);a=p.parse_args()
 Path('cache').mkdir(exist_ok=True)
 with mp.Pool(a.workers) as pool:
  for i in pool.imap_unordered(one,range(a.start,a.end)):print(i,flush=True)
