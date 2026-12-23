import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
plt.rcParams.update({'font.size':9,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42})
fig,axes=plt.subplots(1,3,figsize=(6.55,2.38),layout='constrained')
x=np.loadtxt('blocks.csv',delimiter=',',skiprows=1)
for ax,d in zip(axes,[-.25,0,.25]):
    a=x[x[:,0]==d]
    for j,c,label in [(2,'#17486A','Input'),(3,'#BC592F','EWMA')]:
        ax.plot(np.log2(a[:,1]),a[:,j],marker='.' if j==2 else 'x',ms=4,lw=1.2,c=c,label=label)
        ax.fill_between(np.log2(a[:,1]),a[:,j]-2*a[:,j+2],a[:,j]+2*a[:,j+2],color=c,alpha=.12)
    ax.set_yscale('log')
    ax.set_xticks([0,5,10,15],['1','32','1024','32768'])
    ax.tick_params(labelsize=8)
    ax.set_title('d = '+str(d),fontsize=10,color='#17486A')
    ax.set_xlabel('Block length')
    ax.grid(axis='y',alpha=.25)
axes[1].set_yticks([.9,1,1.1,1.2],['0.9','1','1.1','1.2'])
axes[1].minorticks_off()
axes[0].set_ylabel('Variance / block length')
axes[2].legend(loc='upper left',fontsize=8,frameon=False)
fig.savefig('blocks.pdf')
