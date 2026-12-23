"""Average over all assignments of distinct simulated paths to calibration and test."""
import numpy as np,pandas as pd
from scipy.stats import hypergeom
def integrated(x,y):
    # For target i there are n-1 distinct possible reference paths.
    n=len(x)
    ge=(x[None,:]>=y[:,None]).astype(int)
    np.fill_diagonal(ge,0)
    k=ge.sum(1)
    estimate=hypergeom.cdf(9,n-1,k,199).mean()
    lookup=hypergeom.cdf(9,n-2,np.arange(n-1),199)
    delete=lookup[np.minimum(k[:,None]-ge,n-2)]
    np.fill_diagonal(delete,0)
    loo=delete.sum(0)/(n-1)
    return estimate,loo
def jk(v):return np.sqrt((len(v)-1)*np.mean((v-v.mean())**2))
