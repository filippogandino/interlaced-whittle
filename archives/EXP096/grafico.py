import pandas as pd,numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator
a=pd.read_csv('curve.csv')
plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#b0becc','text.color':'#142b42','xtick.color':'#29445a','ytick.color':'#29445a'})
fig,axs=plt.subplots(2,2,figsize=(11.6,7.6),sharex=True,sharey=True)
fig.subplots_adjust(left=.075,right=.975,bottom=.15,top=.81,hspace=.30,wspace=.10)
fig.text(.075,.935,'EXP-096   /   Potenza al variare delle differenze di memoria',fontsize=18,weight='bold')
fig.text(.075,.889,'H = 0,5 ± Δ    •    EWMA con guadagno 0,04    •    Falsi positivi al 5% per coda    •    Media sui tre scenari',fontsize=11)
for row,rr in enumerate(['media','alta']):
 for col,t in enumerate(['concorde','discorde']):
  ax=axs[row,col]
  ax.set_xscale('log',base=2)
  ax.set_title(('Tutti i ρ' if row==0 else 'ρ = 0,90 e 0,99')+'   /   '+('Concordi' if not col else 'Discordi'),loc='left',fontsize=12,weight='bold')
  ax.set_ylim(0,104)
  ax.grid(axis='y',color='#dfe6ee',lw=.8)
  ax.axhline(80,color='#64788b',lw=1,ls='--')
  for m,name,color,mark in [('Whittle_EWMA','Whittle completo','#2b59b4','o'),('split_EWMA','Whittle alternato','#00816a','s'),('VAR_EWMA','Variogramma','#bd4a14','^')]:
   v=a[(a.rho==rr)&(a.scenario=='media')&(a.metodo==m)&(a.alternativa==t)&(a.delta>0)]
   ax.plot(v.delta,v.potenza*100,color=color,label=name,lw=2,marker=mark,ms=5,markeredgecolor='white',markeredgewidth=.6)
  ax.set_yticks(range(0,101,20))
  x=v.delta.to_numpy()
  ax.set_xticks(x,[f'{y:.3f}'.replace('.',',') for y in x],fontsize=9)
  ax.xaxis.set_minor_locator(FixedLocator([]))
  if not col:ax.set_ylabel('Potenza (%)')
  if row:ax.set_xlabel('Δ  (scala logaritmica)')
fig.legend(*axs[0,0].get_legend_handles_labels(),loc='lower center',ncol=3,frameon=False,bbox_to_anchor=(.5,.015))
fig.savefig('EXP096_curve.png',dpi=180)
