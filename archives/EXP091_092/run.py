from base import *
import re
import errori_scaling_appaiati as E
import mobile1meno1_step_multithread4 as mobile
from scipy.optimize import minimize
E.MOBILE=mobile
def refs(path):
 name='ris2_10K_fun_mathlab_100_2'
 roots=[path,path/name] if path else [q/name for root in [P,Path.cwd()] for q in (root,root.parent,root.parent/'esame',root.parent.parent,root.parent.parent/'esame',root/'esame')]
 folder=next((q for q in roots if q.is_dir() and next(q.glob('*_10000_*'),None)),None)
 if not folder: sys.exit('Riferimenti assenti. Specificare EXP_ESAME=/percorso/esame oppure la cartella '+name)
 print('Carico riferimenti da',folder,flush=True)
 a={h:{i:{} for i in range(1,101)} for h in range(30,71)}
 for p in folder.iterdir():
  m=re.search(r'(\d{3})_(\d+)_10000_(\d+)\.',p.name)
  if not m: continue
  h,i,k=map(int,m.groups())
  if h in a and i in a[h] and k in E.SCALES:
   if k in a[h][i]:raise ValueError('Duplicato '+p.name)
   a[h][i][k]={int(u):float(v) for u,v in (s.split() for s in p.read_text().splitlines() if s.strip()) if 0<=int(u)<21}
 counts=[sum(bool(v) for v in x.values()) for x in a.values()]
 if min(counts)==0:raise ValueError('Mancano classi H '+str(counts))
 if min(counts)<100:print('Attenzione, istanze per H:',counts)
 raw,E.REF,E.PRESENT=E.prepare_refs(a)
 return dict(sha256=hashlib.sha256(raw.tobytes()).hexdigest(),instances=counts,files=sum(len(v) for x in a.values() for v in x.values()))
seed=20261222086
conditions=list(itertools.product([.9,.99],['gauss','vol','salti']))
methods=['Whittle','split','Whittle_EWMA','split_EWMA','LW250','wavelet_log','wavelet_Whittle','DFA','VAR','Hmin','Hmin_VAR','DMA2','GARCH_DMA2']
def setup(test):
 global nc
 path=os.environ.get('EXP_ESAME')
 ref=None if test else refs(Path(path).expanduser() if path else None)
 nc=2 if test else 99
 return (4 if test else 199)*len(conditions),(len(methods),4),dict(seed=seed,n_cal=nc,conditions=conditions,methods=methods,refs=ref)
def slope(x,Y):
 a=np.log(x);a-=a.mean();return np.log(Y)@a/(a@a)
def profile(x,p,w):
 # Minimise weighted log-Whittle objective for variance proportional to exp(2*d*x)
 z=x-np.average(x,weights=w)
 lo=np.full(len(p),-.49);hi=-lo
 for j in range(34):
  d=(lo+hi)/2
  positive=((p*np.exp(-2*d[:,None]*z))@(w*z))>0
  lo=np.where(positive,d,lo);hi=np.where(positive,hi,d)
 return .5+(lo+hi)/2
def wave(R):
 h=np.array([1+np.sqrt(3),3+np.sqrt(3),3-np.sqrt(3),1-np.sqrt(3)])/(4*np.sqrt(2))
 g=h[::-1]*np.array([1,-1,1,-1]);A=R;v=[];counts=[]
 for j in range(1,9):
  X=np.lib.stride_tricks.sliding_window_view(A,4,axis=1)[:,::2,:]
  W=X@g;A=X@h
  if j>=3:v.append(np.mean(W*W,axis=1));counts.append(W.shape[1])
 v=np.array(v).T;x=2.**np.arange(3,9)
 return [.5+.5*slope(x,v),profile(np.log(x),v,np.array(counts))]
def dma(R):
 y=(R-R.mean(1,keepdims=True)).cumsum(1)
 c=np.pad(y.cumsum(1),((0,0),(1,0)))
 scales=np.unique(np.geomspace(10,500,18).round().astype(int));v=[]
 for s in scales:
  r=y[:,s-1:]-(c[:,s:]-c[:,:-s])/s
  v.append(np.mean(r[:,:r.shape[1]//s*s]**2,axis=1))
 return .5*slope(scales,np.array(v).T)
def garch(r):
 x=r/r.std();q=x*x
 def variance(th):
  a,b=th
  return lfilter([0,a],[1,-b],q-1)+1
 def loss(th):
  if min(th)<0:return 1e4-min(th)
  if sum(th)>.99999:return 1e4+sum(th)
  v=variance(th);return np.mean(np.log(v)+q/v)
 opt=minimize(loss,[.08,.88],method='SLSQP',bounds=[(0,.999),(0,.999)],constraints={'type':'ineq','fun':lambda th:.999-th.sum()},options={'ftol':1e-8,'maxiter':100})
 if not opt.success:
  opt=minimize(loss,[.05,.5],method='SLSQP',bounds=[(0,.999),(0,.999)],constraints={'type':'ineq','fun':lambda th:.999-th.sum()},options={'ftol':1e-7,'maxiter':200})
 if not opt.success:
  opt=minimize(loss,[.04,.8],method='COBYLA',constraints={'type':'ineq','fun':lambda th:np.r_[th,.999-th.sum()]},options={'tol':1e-6,'maxiter':600,'rhobeg':.02})
  if not opt.success or min(opt.x)<-1e-8 or opt.x.sum()>.99999:raise RuntimeError(opt.message)
 return x/np.sqrt(variance(opt.x))
def full(R):
 I=abs(np.fft.rfft(R,axis=1)[:,5:2001])**2
 f=2*np.sin(np.pi*np.arange(5,2001)/9999)
 x=np.column_stack([-2*np.log(f),f*f]);s=x.std(0)
 w=np.linalg.pinv(np.column_stack([np.ones(len(x)),x]))[1:]
 return fit(I,slice(None),(x-x.mean(0))/s,s,w)[1]
def job(i):
 rep,k=divmod(i,len(conditions))
 A,L=panels(seed,rep,*conditions[k]);R=A[:,1024:];U=ewma(A)[:,1024:]
 v=[full(R),whittle(R),full(U),whittle(U)]
 I=abs(np.fft.rfft(R,axis=1)[:,1:251])**2
 v+=[profile(-np.log(np.arange(1,251)),I,np.ones(250)),*wave(R)]
 X=np.pad(R.cumsum(1),((0,0),(1,0)))
 dfa,var=np.array([E.dfa_var(x)[1:] for x in X]).T
 h=np.array([E.hmin(x) for x in X]) if E.REF is not None else np.zeros(len(X))
 v+=[dfa,var,h,np.column_stack([h,var]),dma(R),dma(np.array([garch(r) for r in R]))]
 return np.array([scores(q,L) for q in v])
def report(valid,root,final):
 cols=['rho','scenario','metodo']
 d=pd.DataFrame([[i//6,*conditions[i%6],name,*r] for i,A in valid.items() for name,r in zip(methods,A)],columns=['replica',*cols,*truth])
 files=summary(d,cols,root);rows=[]
 for k,g in d.groupby(cols):
  a=g[g.replica<nc]
  if len(a)==nc:rows.extend([[*k,*r] for r in rates(a,g[g.replica>=nc])])
 f=root/'test.csv';pd.DataFrame(rows,columns=cols+rc).to_csv(f,index=False)
 return files+[f]
if __name__=='__main__':start('EXP086',setup,job,report)
