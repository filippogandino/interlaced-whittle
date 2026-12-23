from extend import group,np,time
from null_control import job,os
for T in (600000,960000):
    os.environ.update(RECORD_LENGTH=str(T),STRIDE="2000",SIM_SEED="20261222088")
    start=time.monotonic()
    q=group((T,0))
    print(T,'time',time.monotonic()-start,flush=True)
    for rep,s,*a in q:
        b=job((0,s))[2:]
        print(T,s,'absolute errors',np.abs(np.array(a)-b),flush=True)
        np.testing.assert_allclose(a,b,rtol=0,atol=1e-8)
