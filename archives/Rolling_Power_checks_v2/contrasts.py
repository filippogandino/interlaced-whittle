"""Descriptive comparisons using replicate indices shared by all scenarios."""
import numpy as np,pandas as pd
def compare(T,path):
    d=pd.read_csv(path)
    assert len(d)==1197
    wide=d.pivot(index='rep',columns='scenario',values=['null','alt'])
    for s,base in [('vol','gauss'),('salti','vol'),('salti','gauss')]:
        u=wide['null',s]-wide['null',base]
        v=wide['alt',s]-wide['alt',base]
        yield dict(T=T,comparison=s+' minus '+base,null_difference=u.mean(),null_se=u.sem(),
                   alt_difference=v.mean(),alt_se=v.sem(),shift_difference=(v-u).mean(),shift_se=(v-u).sem())
if __name__=='__main__':
    data=[(120000,'short.csv'),(360000,'direct.csv'),(600000,'direct_600000.csv'),(960000,'direct_960000.csv')]
    z=pd.DataFrame([row for t,path in data for row in compare(t,path)])
    print(z.round(5).to_string(index=False))
    z.to_csv("scenario_contrasts.csv",index=False)
