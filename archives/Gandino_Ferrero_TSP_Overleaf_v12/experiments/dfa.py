import numpy as np
DFA_SCALES = list(range(3, 11)) + list(range(20, 101, 10)) + list(range(200, 1001, 100))
DFA_INTER = [s for s in DFA_SCALES if 10 <= s <= 500]
LAGS = [2, 4, 8, 16, 32, 64]
def slope(x,y):
    x=np.log(np.asarray(x,dtype=float)); x-=x.mean()
    return float(x@y/(x@x))


def dfa_var(x):
    y=x[1:]; n=len(y); logf={}
    for s in DFA_SCALES:
        q=n//s; t=np.arange(s,dtype=float)-(s-1)/2; t/=np.linalg.norm(t)
        energy=0.
        for v in (y[:q*s],y[n-q*s:]):
            v=v.reshape(q,s); v=v-v.mean(axis=1,keepdims=True)
            energy += np.sum(v*v)-np.sum((v@t)**2)
        if energy <= 0: raise ValueError('Energia DFA non positiva')
        logf[s]=.5*np.log(energy/(2*q*s))
    var=np.array([np.mean((x[s:]-x[:-s])**2) for s in LAGS])
    return np.array([slope(DFA_SCALES,np.array([logf[s] for s in DFA_SCALES])),
                     slope(DFA_INTER,np.array([logf[s] for s in DFA_INTER])),
                     .5*slope(LAGS,np.log(var))])


