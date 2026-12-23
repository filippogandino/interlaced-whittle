"""Partial-sum variances per sample. Raw input has variance 1. Y is not rescaled."""
from paired import amplitude,ewma,rfft,irfft
import numpy as np
def run():
    N=2**17
    L=N+1200
    M=192
    lens=2**np.arange(0,16)
    rng=np.random.default_rng(9981)
    out=[]
    for d in (-.25,0.,.25):
        a=amplitude(d,L)
        rows=[]
        for _ in range(M//4):
            x=irfft(rfft(rng.standard_normal((4,2*L)))*a)[:,:L]
            z=np.stack([x[:,1200:],ewma(x)[:,1200:]],axis=1)
            rows.extend(np.stack([np.mean(z.reshape(4,2,-1,b).sum(-1)**2,axis=-1)/b for b in lens],axis=-1))
        rows=np.array(rows)
        print(d,rows.mean(0)[:,[0,6,10,14,15]])
        for i,b in enumerate(lens):
            out.append([d,b,*rows[:,:,i].mean(0),*rows[:,:,i].std(0,ddof=1)/np.sqrt(M)])
    np.savetxt('blocks.csv',out,delimiter=',',header='d,length,raw,ewma,se_raw,se_ewma',comments='')
if __name__=='__main__':run()
