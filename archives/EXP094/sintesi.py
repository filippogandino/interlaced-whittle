import pandas as pd,numpy as np
d=pd.read_csv('celle.csv');a=np.load('stime.npy')
d['tipo']=np.where(d.test==d.calibrazione,'locale',np.where(d.calibrazione=='max','max','trasferita'))
rows=[]
for r in ['tutti',0,.25,.5,.75,.9,.99]:
 for (m,t,u),g in (d if r=='tutti' else d[d.rho==r]).groupby(['metodo','alternativa','tipo']):
  base=d[(d.metodo==m)&(d.alternativa==t)&(d.tipo=='locale')]
  if r!='tutti':base=base[base.rho==r]
  x=a[g.index].mean(0);diff=x[1]-a[base.index,1].mean(0)
  se=diff[1:].std()*np.sqrt(198)
  rows.append([r,m,t,u,x[0,0],g.FPR.max(),(g.FPR-.05).abs().mean(),x[1,0],diff[0],diff[0]-1.96*se,diff[0]+1.96*se])
s=pd.DataFrame(rows,columns='rho metodo alternativa tipo FPR massimo scarto potenza delta low high'.split())
s.to_csv('sintesi.csv',index=False)
print(s.head(12).round(4).to_string(index=False))
z=d[d.tipo=='trasferita']
print(z.loc[z.groupby(['metodo','alternativa']).FPR.idxmax()].round(4).to_string(index=False))
print(z.groupby(['metodo','calibrazione','alternativa']).FPR.mean().round(4))
for alt in ['concorde','discorde']:
 x=[]
 for m in ['Whittle_EWMA','split_EWMA']:
  w=z[(z.metodo==m)&(z.alternativa==alt)]
  x.append(abs(a[w.index,0]-.05).mean(0))
 v=x[1]-x[0];se=v[1:].std()*np.sqrt(198)
 print(alt,100*np.array([v[0],v[0]-1.96*se,v[0]+1.96*se]))
print(z.groupby(['rho','metodo','alternativa']).FPR.max().unstack([1,2]).round(4))
