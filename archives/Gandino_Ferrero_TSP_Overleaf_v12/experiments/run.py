from base import *
import dfa as E
seed=20261222086
conditions=list(itertools.product([.9,.99],['gauss','vol','salti']))
methods=['Whittle','split','Whittle_EWMA','split_EWMA','LW250','wavelet_log','wavelet_Whittle','DFA','VAR','Hmin','Hmin_VAR','DMA2','GARCH_DMA2']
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
def full(R):
 I=abs(np.fft.rfft(R,axis=1)[:,5:2001])**2
 f=2*np.sin(np.pi*np.arange(5,2001)/9999)
 x=np.column_stack([-2*np.log(f),f*f]);s=x.std(0)
 w=np.linalg.pinv(np.column_stack([np.ones(len(x)),x]))[1:]
 return fit(I,slice(None),(x-x.mean(0))/s,s,w)[1]
