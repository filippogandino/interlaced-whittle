"""Finite-grid normal approximation via moments of centered quadratic forms."""
from power import *
from scipy.stats import beta
def moments(M,J,sign):
    idx=np.arange(M)
    arrays=[]
    for a,b,w,q in modes():
        k=w*np.maximum(0.,1-q*idx/J)
        row=k.cumsum()+k.cumsum()[::-1]-k[0]
        tr=M*k[0]-row.mean()
        sq=k[0]**2*M+2*((M-idx[1:])@k[1:]**2)-2*(row@row)/M+row.mean()**2
        arrays.append((a*b,tr,sq))
        if (a,b)==(sign,1):tri=k
    cp,tr,sq=np.array(arrays).T
    return cp,tr,sq,tri
def approx(T,W,step,block,sign,grid):
    M=(T-W)//step+1
    cp,tr,sq,k=moments(M,W/step,sign)
    u=tr.sum()/4
    z=(cp@tr)/4
    rn=z/u
    sd=np.sqrt(((cp-rn)**2@sq)/(8*u*u))
    # exact empirical threshold order under approximating normal null
    percentiles=beta.ppf((np.arange(512)+.5)/512,190,10)
    thresholds=sign*rn+sd*norm.ppf(percentiles)
    rng=np.random.default_rng(133)
    g=profile(rng,512,T,W,block,step)
    energy=(g*g).sum(1)
    from scipy.linalg import matmul_toeplitz
    kg=matmul_toeplitz((k,k),g.T).T
    quad=(g*kg).sum(1)
    ans=[]
    for h in grid:
        a=h*kappa*np.sqrt(W-1)/s
        denom=u+a*a*energy
        R=(z+sign*a*a*energy)/denom
        varQ=((cp[:,None]-R)**2*sq[:,None]).sum(0)/8
        varL=a*a*(1-sign*R)**2*quad
        noise_sd=np.sqrt(varQ+varL)/denom
        pi=norm.cdf((sign*R[:,None]-thresholds)/noise_sd[:,None])
        ans.append([T,W,step,block,sign,h,rn,sd,R.mean(),pi.mean()])
    return ans
if __name__=='__main__':
    data=pd.concat([pd.read_csv('run_%02d.csv'%j) for j in range(22)])
    data.to_csv('results.csv',index=False)
    allrows=[]
    for key,g in data.groupby(['T','W','step','block','sign']):
        allrows+=approx(*key,[.01,.015,.02,.025,.03])
    ans=pd.DataFrame(allrows,columns='T W step block sign delta null_center null_sd_delta alt_center normal_power'.split())
    ans.to_csv('approx.csv',index=False)
    tab=data.merge(ans).query("delta==0.02 and sign==1").copy()
    print(tab[['T','W','step','block','null_mean','null_center','null_sd','null_sd_delta','power','normal_power','local']].round(4).to_string(index=False))
