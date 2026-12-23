from base import *
years=[];seed=20261222080
variants=['10000_2000','10000_4000','20000_8000','controllo_EXP080']
def setup(test):
 global names,pairs
 dig={}
 for f,h in [('storico.csv','ce1db408b2ebb217b7ccb19d82d7fd0c56932457384d927d778536e24ee0e4e6'),('anno26.csv','987364c36cd5e622c390d86e618602aa25b228876f9207bdbed730994cbd4955')]:
  if sha(P/f)!=h:raise ValueError(f)
  dig[f]=h
  df=pd.read_csv(P/f);names=sorted(df.columns[3:]);t=pd.to_datetime(df.inizio_barra_utc,utc=True)
  for y in sorted(t.dt.year.unique()):
   m=t.dt.year==y
   x=np.diff(np.log(df.loc[m,names].values),axis=0).T.copy()
   x[:,np.diff(t[m])!=np.timedelta64(1,'m')]=0.
   years.append((x,ewma(x),np.arange(1200,x.shape[1]-9998,200)))
 pairs=list(itertools.combinations(range(9),2))
 return (12 if test else 24000),(4,36),dict(seed=seed,assets=names,prices=dig,windows=[len(s) for x,v,s in years],alpha=.04,common_windows=[len(s)-50 for x,v,s in years],variants=variants)
def job(i):
 rep,y=divmod(i,6);raw,norm,S=years[y]
 sign=np.random.default_rng([seed,2021+y,rep]).choice([-1.,1.],raw.shape[1]) if rep else 1.
 ans=[]
 def index(H):
  C=np.corrcoef(H[:,:,0],H[:,:,1])[:9,9:]
  return (C+C.T)[np.triu_indices(9,1)]/2
 assert np.array_equal(S[50:]+9999,S[:-50]+19999)
 for n,k,starts in [(9999,2000,S),(9999,4000,S[50:]),(19999,8000,S[:-50])]:
  H=np.array([whittle(np.lib.stride_tricks.sliding_window_view(r*sign,n)[starts],k) for r in norm])
  if k==2000:
   full=index(H)
   H=H[:,50:]
  ans.append(index(H))
 ans.append(full)
 return np.array(ans)
def report(valid,root,final):
 ids=sorted(i//6 for i in valid if i%6==0 and all(i+j in valid for j in range(6)))
 if not ids or ids[0]!=0 or len(ids)<2:return []
 A=np.array([[valid[6*i+j] for j in range(6)] for i in ids])
 labels=[names[a]+'--'+names[b] for a,b in pairs]
 mask=np.array([z.count('USDT') for z in labels]);assert list(np.bincount(mask))==[10,20,6]
 G=np.stack([A[:,:,:,mask==i].mean(3) for i in range(3)],axis=-1)
 groups=['altri','miste','cripto'];methods=variants
 f=root/'repliche.npz';np.savez_compressed(f,id=ids,r=A,gruppi=G,coppie=labels,nomi_gruppi=groups,metodi=methods,anni=np.arange(2021,2027))
 files=[f]
 def table(X,periods,tags,fn):
  rows=[]
  for j,period in enumerate(periods):
   for k,m in enumerate(methods):
    for l,name in enumerate(tags):
     r=X[:,j,k,l];z=r[1:]
     rows.append([period,m,name,len(z),r[0],*np.quantile(z,[.025,.5,.975]),(1+sum(z>=r[0]))/len(r)])
  h=pd.DataFrame(rows,columns='periodo metodo gruppo_o_coppia n osservata q025 mediana q975 p_sup'.split())
  h['holm']=np.nan
  if final:
   for _,g in h.groupby(['metodo','periodo'] if fn=='coppie' else ['metodo']):
    h.loc[g.index,'holm']=holm(g.p_sup)
   h['holm_congiunto']=np.nan
   matched=h[h.metodo!='controllo_EXP080']
   for block in ([matched] if fn!='coppie' else [u for _,u in matched.groupby('periodo')]):
    h.loc[block.index,'holm_congiunto']=holm(block.p_sup)
  f=root/(fn+'.csv');h.to_csv(f,index=False);files.append(f)
 table(G.mean(1,keepdims=True),['2021-26'],groups,'principale')
 table(G,list(range(2021,2027)),groups,'annuali')
 table(A,list(range(2021,2027)),labels,'coppie')
 diff=np.stack([G[:,:,1]-G[:,:,0],G[:,:,2]-G[:,:,1],G[:,:,2]-G[:,:,0]],axis=2)
 methods=['banda_10k','lunghezza_40pct','combinato']
 table(diff.mean(1,keepdims=True),['2021-26'],groups,'differenze')
 return files
if __name__=='__main__':start('EXP084',setup,job,report)
