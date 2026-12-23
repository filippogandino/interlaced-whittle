import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np,pandas as pd
plt.rcParams.update({'font.size':9,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42})
d=pd.read_csv('results.csv')
sub=d.query('step==200 and W==10000 and block==10000')
fig,(a,b)=plt.subplots(1,2,figsize=(6.55,2.85),layout='constrained')
for ax in [a,b]:
    ax.set_ylim([0,1.03])
    ax.axhline(.8,color='#858585',lw=1,ls='--')
    ax.grid(axis='y',alpha=.16)
for sg,color,lab in [(1,'#104e7a','Concordant'),(-1,'#b14b27','Discordant')]:
    p=sub.query('delta==.02 and sign==@sg').sort_values('T')
    a.plot(p['T']/1000,p.power,marker='o',ms=3,c=color,lw=1.5,label=lab)
    a.fill_between(p['T']/1000,p.lo,p.hi,color=color,alpha=.19)
a.set(xlim=(100,615),xticks=[120,240,360,480,600],xlabel='Series length (thousands)',ylabel='Rejection probability')
a.set_title('A   Fixed half-range 0.02',loc='left',size=10,weight='bold')
for t,color in [(120000,'#b14b27'),(240000,'#226e64'),(360000,'#104e7a')]:
    p=sub.query('T==@t and sign==1')
    b.plot(p.delta,p.power,c=color,lw=1.7,label=f'{t//1000}k')
b.set(xlim=(0,.04),xlabel='Half-range of H',xticks=[0,.01,.02,.03,.04])
b.set_title('B   Concordant changes',loc='left',size=10,weight='bold')
for ax in (a,b):ax.legend(frameon=False,loc='lower right',fontsize=8)
fig.savefig('power_curves.pdf')
