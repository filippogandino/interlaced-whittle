"""Two additional, stride-matched limiting-model simulations."""
from power import run,pd
if __name__=='__main__':
    a=pd.concat([run(t,10000,2000,10000,100,seed=220012+j) for j,t in enumerate((600000,960000),22)],ignore_index=True)
    a.to_csv('gaussian_long.csv',index=False)
    print(a.query("delta==0.02 and sign==1").to_string(index=False))
