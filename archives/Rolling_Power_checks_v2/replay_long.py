"""Compare the shared-generator code to the original direct.py for a full index."""
import os
for name in ['OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS']:
    os.environ[name]='1'
from run_long import group
from direct import job
import numpy as np
import pandas as pd
from pathlib import Path
if __name__=="__main__":
    os.environ.update(STRIDE="2000",SIM_SEED="20261222088")
    for t,path in [(120000,'short.csv'),(360000,'direct.csv'),(600000,'direct_600000.csv'),(960000,'direct_960000.csv')]:
        os.environ['RECORD_LENGTH']=str(t)
        if t<600000:
            ref=pd.read_csv(path).query("rep==0").set_index("scenario")
        else:
            ref=pd.DataFrame([job((0,k)) for k in ('gauss','vol','salti')],columns=['rep','scenario','null','alt']).set_index("scenario")
        for i,k,a,b in group((t,0)):
            err=np.max(abs([a,b]-ref.loc[k,['null','alt']].to_numpy()))
            print(t,k,err,flush=True)
            assert err<1e-8
