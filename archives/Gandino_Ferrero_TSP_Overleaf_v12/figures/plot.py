"""Rebuild both vector figures from the analytic profiles and finite score data."""
import numpy as np
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
here=Path(__file__).resolve().parent
plt.rcParams.update({'font.size':8.1,'axes.spines.top':False,'axes.spines.right':False,
                     'axes.linewidth':.6,'xtick.major.size':2,'ytick.major.size':2,
                     'xtick.major.pad':2,'ytick.major.pad':2,'axes.titlepad':3,
                     'axes.titlesize':8.6,'axes.titleweight':'bold','pdf.fonttype':42,
                     'text.color':'#182d3a','axes.labelcolor':'#182d3a'})
c,d='#00685c','#b84812'
def layout():
    fig,ax=plt.subplots(1,2,figsize=(3.47,1.56))
    fig.subplots_adjust(left=.134,right=.959,top=.855,bottom=.29,wspace=.50)
    return fig,ax
fig,axes=layout()
x=np.linspace(0,1,501)
for k,ax in enumerate(axes,1):
    y=1+.8*np.cos(2*k*np.pi*x)
    z=1+.8*np.cos(2*k*np.pi*(x+.5))
    ax.set_title(['One cycle','Two cycles'][k-1])
    if k==1:ax.fill_between(x,y,z,color='#dbece9')
    ax.plot(x,y,color=c,lw=1.65)
    ax.plot(x,z,'--',color=d,lw=1.15)
    ax.set(xlim=(0,1),ylim=(0,2),xticks=[0,.5,1],yticks=[0,1,2])
    ax.set_xticklabels(['0','0.5','1'])
    ax.grid(axis='y',linewidth=.4,color='.84')
    ax.set_axisbelow(True)
axes[0].set_ylabel('Variance',labelpad=1.2)
fig.text(.53,.04,'Position in window',ha='center')
fig.savefig(here.parent/'profiles.pdf')
fig,(a,b)=layout()
h,u,exact,odd,same=np.loadtxt(here/'overlap.csv',delimiter=',',skiprows=1).T
for ax in (a,b):
    ax.plot([0,.5,1],[0,.25,0],lw=1.25,color=d)
    ax.grid(axis='y',linewidth=.4,color='.84')
    ax.set_axisbelow(True)
a.plot([0,.5,1],[1,.25,0],'--',color=c,lw=1.25)
a.set(xlim=(0,1),ylim=(0,1.02),xticks=[0,.5,1],yticks=[0,.5,1],ylabel='Covariance factor')
a.set_xticklabels(['0','0.5','1'])
a.set_yticklabels(['0','0.5','1'])
a.yaxis.labelpad=1
b.scatter(u[:11],exact[:11],s=9,color='#122d40',zorder=3)
b.set(xlim=(0,.21),ylim=(0,.106),xticks=[0,.1,.2],yticks=[0,.05,.1])
b.set_xticklabels(['0','0.1','0.2'])
a.set_title('Limit kernels')
b.set_title('First ten steps')
fig.text(.53,.04,'Displacement / window length',ha='center')
fig.savefig(here.parent/'overlap.pdf')
