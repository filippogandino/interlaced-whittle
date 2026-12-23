"""Fresh draws with paired, exactly centered control variates."""
from check import *
def precision(B=24000,n=4095):
    rng=np.random.default_rng(128109)
    top=(n+4)//5
    scale=np.linalg.norm(weights(n,top),axis=1)
    w=weights(n,top)/scale[:,None]
    t=np.arange(-1200,n)/n
    var1=1+.8*np.cos(2*np.pi*t)
    var2=1+.8*np.cos(4*np.pi*t)
    records={s:[] for s in ('flat','one','two','ewma_one')}
    profiles=[np.ones(len(t)),var1,var2,var1]
    for start in range(0,B,32):
        x,y=rng.normal(size=(2,min(32,B-start),len(t)))
        z=np.concatenate((x,rho*x+np.sqrt(1-rho*rho)*y))
        for key,v in zip(records,profiles):
            data=z*np.sqrt(v)
            control=data
            if key=='ewma_one':
                data=ewma(data)
                control=z
            lin=abs(np.fft.rfft(control[:,1200:]))**2/n@w[:,:n//2+1].T
            scores=(whittle(data[:,1200:],top)-.5)/scale
            records[key].append(np.column_stack([*np.split(scores,2),*np.split(lin,2)]))
    with open('precision.csv','w') as f:
        out=csv.writer(f)
        out.writerow(['profile','fit_cov_cross','MCse','adjusted_cross','MCse','fit_cov_same','MCse','adjusted_same','MCse','B','N','top'])
        for key,v in zip(records,profiles):
            scores=np.vstack(records[key])
            a,b,c,d,e,g,h,j=(scores-scores.mean(0)).T
            row=[key]
            cv=rho*(v[-n:] if key!='ewma_one' else np.ones(n))
            for product,control,target in [((a*d+b*c)/2,(e*j+g*h)/2,contraction(cv,w[0],w[1])),
                                           ((a*c+b*d)/2,(e*h+g*j)/2,np.mean([contraction(cv,x,x) for x in w]))]:
                delta=product-control
                row.extend([product.sum()/(B-1),product.std(ddof=1)/np.sqrt(B),target+delta.sum()/(B-1),delta.std(ddof=1)/np.sqrt(B)])
            row.extend([B,n,top])
            print(row,flush=True)
            out.writerow(row)
if __name__=='__main__':
    precision()
