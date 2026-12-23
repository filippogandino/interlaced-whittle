"""Logit jackknife intervals for direct mean power and simultaneous lower limits."""
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter
plt.rcParams.update({'font.size':9,'axes.spines.top':False,'axes.spines.right':False,
                     'axes.spines.left':False,'axes.spines.bottom':False,'pdf.fonttype':42,
                     'text.color':'#193451','axes.labelcolor':'#193451',
                     'xtick.color':'#193451','ytick.color':'#193451'})
df=pd.read_csv('comparison.csv')
assert len(df)==16
p=df.query('scenario=="mean"').sort_values('T')
fig,(a,b)=plt.subplots(1,2,figsize=(6.55,2.95),layout='constrained',gridspec_kw={'width_ratios':[1.15,1]})
blue='#194970';teal='#087566';orange='#ae4926'
for ax in a,b:
    ax.tick_params(length=0,pad=3,labelsize=8)
    ax.set_axisbelow(True)
    ax.grid(which='major',axis='y' if ax is a else 'x',color='#d8dfe3',lw=.6)
a.set_title('A   Mean power',loc='left',size=10,weight='bold',pad=10)
a.set(xlim=(50,1030),ylim=(.24,1.035),xticks=p['T']/1000,yticks=np.arange(.3,1.05,.1),xlabel='Observations (thousands)')
a.yaxis.set_major_formatter(PercentFormatter(1,0))
a.axhline(.8,color='#675b4b',lw=1,ls=':')
a.plot(p['T']/1000,p.gaussian,marker='s',ms=4,color=orange,lw=1.3,ls='--',label='Gaussian limit')
a.errorbar(p['T']/1000,p.integrated,yerr=[p.integrated-p.lo,p.hi-p.integrated],fmt='o-',color=blue,ms=4,lw=1.4,capsize=3,label='Direct fits')
a.legend(loc='lower right',fontsize=8,frameon=False,borderpad=0)
b.set_title('B   Direct fits by scenario',loc='left',size=10,weight='bold',pad=10)
b.axvline(.8,color='#675b4b',lw=1,ls=':')
b.set(ylim=(-1.1,2.43),yticks=[0,1,2],yticklabels=['Vol. + jumps','Volatility','Base'],xlabel='Power and lower bound')
b.xaxis.set_major_formatter(PercentFormatter(1,0))
labels=['salti','vol','gauss']
floor=min(.6,np.floor(df.query("T>=600000").lower_fwer95.min()*10)/10)
b.set(xlim=(floor-.025,1.03),xticks=np.arange(floor,1.02,.1))
for k,(t,color,marker) in enumerate([(600000,blue,'o'),(960000,teal,'D')]):
    q=df.loc[df['T']==t].set_index('scenario').loc[labels]
    ys=np.arange(3)+.13*(2*k-1)
    b.hlines(ys,q.lower_fwer95,q.integrated,lw=1.8,color=color)
    b.scatter(q.lower_fwer95,ys,marker='|',s=42,color=color)
    b.scatter(q.integrated,ys,marker=marker,s=22,color=color,label=f'{t//1000}k',zorder=3)
b.legend(ncol=2,loc='lower center',frameon=False,fontsize=8,borderpad=0,columnspacing=.8,handletextpad=.1)
fig.savefig('direct_power.pdf')
