import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
plt.rcParams.update({'font.size':9,'axes.spines.top':False,'axes.spines.right':False,'axes.labelcolor':'#253344','text.color':'#253344','pdf.fonttype':42})
fig,(a,b)=plt.subplots(1,2,figsize=(6.55,2.25),layout='constrained')
u=np.linspace(0,1,501)
for k,ax in enumerate((a,b),1):
    y=1+.8*np.cos(2*k*np.pi*u)
    z=1+.8*np.cos(2*k*np.pi*(u+.5))
    ax.fill_between(u,y,z,color='#deebe9')
    ax.plot(u,y,label='Profile',color='#126759',lw=2.4)
    ax.plot(u,z,'--',color='#c65c2b',label='Half-shift',lw=1.6)
    ax.set(xlabel='Position in window',xlim=(0,1),ylim=(0,2.12),xticks=[0,.25,.5,.75,1],yticks=[0,1,2])
    ax.set_title(['One cycle     /     Crossed limit  0.2592','Two cycles     /     Crossed limit  0'][k-1],loc='left',size=9,weight='bold')
a.set_ylabel('Variance')
b.legend(loc='center',ncol=1,frameon=True,framealpha=1,edgecolor='none',fontsize=8,bbox_to_anchor=(.5,.22))
fig.savefig('profiles.pdf')
fig,(a,b)=plt.subplots(1,2,figsize=(6.55,2.35),layout='constrained')
h,u,exact,odd,same=np.loadtxt('overlap.csv',delimiter=',',skiprows=1).T
for ax in (a,b):
    ax.plot([0,.5,1],[0,.25,0],lw=1.8,color='#c65c2b',label='Opposite parity')
    ax.set_xlabel('Displacement / window length')
a.plot([0,.5,1],[1,.25,0],color='#126759',lw=2,label='Same parity')
a.set(xlim=(0,1),ylim=(0,1.05),xticks=[0,.25,.5,.75,1],ylabel='Covariance factor')
a.legend(frameon=False,fontsize=8)
b.scatter(u[:13],exact[:13],s=13,color='#20354a',label='Finite score')
b.set(xlim=(0,.21),ylim=(0,.11),xticks=[0,.05,.1,.15,.2])
b.legend(frameon=False,fontsize=8,loc='upper left')
a.set_title('Limit kernels',loc='left',size=10,weight='bold')
b.set_title('First ten steps',loc='left',size=10,weight='bold')
fig.savefig('overlap.pdf')
