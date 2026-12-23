from sintesi import *
for exp in [91,92]:
 d=pd.read_csv(out/f'EXP0{exp}_repliche.csv')
 tab=pd.read_csv(out/f'EXP0{exp}_sintesi.csv')
 n=0
 for (r,s,m),g in d.groupby(['rho','scenario','metodo']):
  row=tab[(tab.rho.astype(str)==str(r))&(tab.scenario==s)&(tab.metodo==m)].iloc[0]
  for null,target,sign,nc,nt,k,p,lo,hi in rates(g[g.replica<99],g[g.replica>=99]):
   key=('FP' if null==target else 'P')+('_C' if null=='costante' else '_I')+('_pos' if sign==1 else '_neg')
   assert nc==99 and nt==100 and abs(row[key]-p)<1e-12
   n+=1
 print(exp,len(d),n)
 if exp==91:a=d[d.rho>=.9]
 else:pd.testing.assert_frame_equal(a.reset_index(drop=True),d[d.metodo.isin(old)].reset_index(drop=True))
