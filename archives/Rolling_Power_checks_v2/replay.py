"""Cross-check the reimplemented simulator on the first old trajectory in all three scenarios."""
import os
for k in ['OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS']:os.environ[k]='1'
os.environ.update(SIM_SEED="20261222085",STRIDE="200",RECORD_LENGTH="120000")
from direct import job
import numpy as np,pandas as pd
for row in pd.read_csv("previous.csv").query('rep==0').itertuples():
    old=np.array([row.null,row.alt])
    new=np.array(job((0,row.scenario))[2:])
    print(row.scenario, np.max(abs(old-new)))
    np.testing.assert_allclose(old,new,rtol=0,atol=1e-7)
