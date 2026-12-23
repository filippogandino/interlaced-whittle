#!/usr/bin/env python3
"""Errori correlati di Hmin, DFA1 e variogramma su fBm appaiati.

Linux, Python >=3.9, numpy, pandas. Riusa i moduli originali in --esame
ed il parser dei riferimenti di sintetiche_discontinuita.py.
Ogni replica indipendente usa X e Z con uguale H; Y=rho*X+sqrt(1-rho^2)*Z.
La stessa coppia X,Z e' riutilizzata per tutti i rho (common random numbers).
"""
import os
for k in ('OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'OMP_NUM_THREADS', 'NUMEXPR_NUM_THREADS'):
    os.environ[k] = '1'
import argparse
import hashlib
import importlib
import importlib.util
import json
import fcntl
import time
import tempfile
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor, wait, FIRST_COMPLETED
from multiprocessing import get_context
import numpy as np
import pandas as pd

N = 10000
H_GRID = np.arange(30, 71)
SCALES = list(range(2, 11)) + list(range(20, 101, 10)) + list(range(200, 1001, 100))
DFA_SCALES = list(range(3, 11)) + list(range(20, 101, 10)) + list(range(200, 1001, 100))
DFA_INTER = [s for s in DFA_SCALES if 10 <= s <= 500]
LAGS = [2, 4, 8, 16, 32, 64]
METHODS = ['Hmin', 'DFA_storica', 'DFA_intermedia', 'variogramma']
RHO_FULL = [-.99, -.90, -.75, -.50, -.25, -.10, 0., .10, .25, .50, .75, .90, .99]
# Globals inherited read-only by fork workers.
MOBILE = ENT = REF = PRESENT = BASE = None


def load_module(path):
    spec = importlib.util.spec_from_file_location('sintetiche_base', path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def prepare_refs(refs):
    # Row order H-major, instance-minor, exactly as original averages.
    raw = np.zeros((len(SCALES), len(H_GRID)*100, 21), dtype=np.float64)
    for hi, h in enumerate(H_GRID):
        for i in range(1, 101):
            for si, s in enumerate(SCALES):
                for tau, v in refs[int(h)][i].get(s, {}).items():
                    if 0 <= tau < 21:
                        if not np.isfinite(v) or v < 0:
                            raise ValueError(f'Riferimento non valido: H={h}, i={i}, s={s}, tau={tau}')
                        raw[si, hi*100+i-1, tau] = v
    mask = raw > 0
    den = np.where(mask, raw, 1).astype(np.float32)
    if np.any(den <= 0) or not np.isfinite(den).all():
        raise ValueError('Riferimenti non rappresentabili in float32')
    return raw, den, mask


def hist_one(x):
    """One 10k window, same complete crossing durations as mobile.partenza.
    No cross-window support pooling; normalization includes durations >=21.
    """
    if x.shape != (N,) or not np.isfinite(x).all():
        raise ValueError('Sequenza non valida')
    p = np.zeros((len(SCALES), 21), np.float32)
    xc = x[500:N-500]
    for si, s in enumerate(SCALES):
        m = MOBILE._rolling_mean_centered(x, s)
        off = (len(m)-len(xc))//2
        d = np.sign(m[off:off+len(xc)]-xc).astype(np.int8)
        # Original scans in order, first zero takes the last element.
        for k in np.flatnonzero(d == 0):
            d[k] = d[k-1]
        cross = np.flatnonzero((d[1:] != 0) & (d[:-1] == -d[1:])) + 1
        durations = np.diff(cross)
        if durations.size:
            counts = np.bincount(durations, minlength=21)
            p[si] = (counts[:21]/durations.size).astype(np.float32)
    return p


def criterion(p):
    """Vectorized single-window entropy worker, float32 sums over scales.
    Reference instances with no usable tau are excluded, as in original.
    """
    accum = np.zeros((len(H_GRID)*100, 21), np.float32)
    count = np.zeros_like(accum, dtype=np.int16)
    for s, prob in enumerate(p):
        ix = np.flatnonzero(prob > 0)
        if not len(ix):
            continue
        v = prob[ix][None, :]
        den = REF[s][:, ix]
        ok = PRESENT[s][:, ix]
        z = v * np.log2(v / den)
        z[~ok] = 0
        accum[:, ix] += z
        count[:, ix] += ok
    mean = np.divide(accum, count, out=np.zeros_like(accum, dtype=np.float64), where=count>0, dtype=np.float64)
    nt = (count>0).sum(axis=1)
    q = np.divide((mean**2).sum(axis=1), nt, out=np.zeros(len(nt)), where=nt>0).astype(np.float32)
    q = q.reshape(len(H_GRID), 100)
    valid = (nt>0).reshape(len(H_GRID), 100)
    nr = valid.sum(axis=1)
    if np.any(nr == 0):
        raise ValueError('Un H non ha riferimenti validi per questa finestra')
    return q.sum(axis=1, dtype=np.float64)/nr


def hmin(x):
    q = criterion(hist_one(x))
    return H_GRID[q.argmin()]/100.


def reference_check(x, refs, tmp):
    """Compare histograms, all 41 criterion values, and argmin with original modules."""
    p = hist_one(x)
    with tempfile.TemporaryDirectory(dir=tmp) as d:
        path = Path(d)
        filename = 'check_logprezzo.txt'
        np.savetxt(path/filename, x, fmt='%.17g')
        MOBILE.path, MOBILE.PATH_RIS, MOBILE.BINARIO = d, d+'/', True
        MOBILE.partenza(filename)
        data = {s: ENT._carica_npz(path/f'ris_{filename}_10000_{s}.npz', ENT.SOGLIAJ) for s in SCALES}
        p_old = np.zeros_like(p)
        for si, s in enumerate(SCALES):
            for t, vec in data[s].items():
                if vec.shape != (1,):
                    raise ValueError('Attesa esattamente una finestra nel codice originale')
                p_old[si, t] = vec[0]
        if not np.array_equal(p, p_old):
            raise ValueError(f'Istogrammi non identici: max delta {np.max(abs(p-p_old))}')
        sums = np.zeros(len(H_GRID)); nr = np.zeros(len(H_GRID), dtype=int)
        for i in range(1, 101):
            length, result = ENT.produttore_e_consumatore(i, list(map(int,H_GRID)), refs, data, SCALES, 'check')
            if length != 1:
                raise ValueError(f'Numero finestre inatteso: {length}')
            for j, h in enumerate(H_GRID):
                v = result.get((int(h), i))
                if v is not None:
                    sums[j] += v[0]; nr[j] += 1
        if np.any(nr == 0):
            raise ValueError('Controllo originale privo di contributi')
        old = sums/nr
        new = criterion(p)
        if not np.allclose(old, new, rtol=2e-6, atol=1e-12) or old.argmin()!=new.argmin():
            raise ValueError(f'Controllo Hmin fallito: max delta={np.max(abs(old-new)):.3g}, H originale={H_GRID[old.argmin()]}, nuovo={H_GRID[new.argmin()]}')
        return {'max_delta_criterio': float(np.max(abs(old-new))), 'Hmin': float(H_GRID[old.argmin()]/100), 'istogrammi_identici': True}


def fbm(h, rng):
    # Davies-Harte, same construction as validazione_multih_dfa.py.
    m=N-1; k=np.arange(m,dtype=float)
    gamma=.5*(abs(k-1)**(2*h)-2*k**(2*h)+(k+1)**(2*h))
    lam=np.fft.fft(np.r_[gamma,0.,gamma[:0:-1]]).real
    if lam.min() < -1e-8:
        raise ValueError(f'Autovalore negativo {lam.min()}')
    z=np.zeros(2*m,complex)
    z[0]=rng.normal(); z[m]=rng.normal()
    z[1:m]=(rng.normal(size=m-1)+1j*rng.normal(size=m-1))/np.sqrt(2)
    z[m+1:]=np.conj(z[1:m][::-1])
    increments=(np.fft.fft(np.sqrt(np.maximum(lam,0))*z).real/np.sqrt(2*m))[:m]
    return np.r_[0.,np.cumsum(increments)]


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


def estimate(x, only_dfa=False):
    vals = dfa_var(x)
    return vals if only_dfa else np.r_[hmin(x), vals]


def task(job):
    hc, rep, rhos, seed, only_dfa = job
    rng=np.random.default_rng(np.random.SeedSequence([seed,hc,rep]))
    x,z=fbm(hc/100,rng),fbm(hc/100,rng)
    a=estimate(x,only_dfa)
    rows=[]
    dx=np.diff(x)
    for rho in rhos:
        y=rho*x+np.sqrt(1-rho*rho)*z
        b=estimate(y,only_dfa)
        rho_obs=np.corrcoef(dx,np.diff(y))[0,1]
        rows.append(np.r_[rho,rho_obs,a,b])
    return hc,rep,np.array(rows)


def atomic_npz(path, **kw):
    tmp=path.with_suffix('.tmp')
    with tmp.open('wb') as f: np.savez(f,**kw)
    tmp.replace(path)


def atomic_csv(df, path):
    tmp=path.with_suffix('.tmp'); df.to_csv(tmp,index=False); tmp.replace(path)


def atomic_json(obj, path):
    tmp=path.with_suffix('.tmp'); tmp.write_text(json.dumps(obj,indent=2),encoding='utf-8'); tmp.replace(path)


def corr_cols(x,y,axis=0):
    x=x-x.mean(axis=axis,keepdims=True); y=y-y.mean(axis=axis,keepdims=True)
    denom=np.sqrt((x*x).sum(axis=axis)*(y*y).sum(axis=axis))
    return np.divide((x*y).sum(axis=axis),denom,out=np.full_like(denom,np.nan,dtype=float),where=denom>0)


def fit_weights(rhos, obs):
    """Least squares on simplex; enumerate 15 active sets, no scipy required.
    obs: (B, n_rho), output weights (B,4); NaN rows stay NaN.
    """
    A=np.asarray(rhos)[:,None]**np.arange(2,10,2)
    B=np.atleast_2d(obs); best=np.full((len(B),4),np.nan); loss=np.full(len(B),np.inf)
    for mask in range(1,16):
        ix=[i for i in range(4) if mask>>i&1]
        C=A[:,ix]; k=len(ix)
        # equality constraint: sum w=1
        if k==1:
            W=np.ones((len(B),1))
        else:
            D=C[:,:-1]-C[:,[-1]]
            v=(B-C[:,[-1]].T)@np.linalg.pinv(D).T
            W=np.column_stack([v,1-v.sum(axis=1)])
        err=np.sum((W@C.T-B)**2,axis=1)
        good=(W.min(axis=1)>=-1e-9)&(err<loss)&np.isfinite(B).all(axis=1)
        best[good]=0; best[np.ix_(good,ix)]=W[good]; loss[good]=err[good]
    return best,np.sqrt(loss/A.shape[0])


def quantiles(v):
    v=np.asarray(v); v=v[np.isfinite(v)]
    return np.quantile(v,[.025,.975]) if len(v) else [np.nan,np.nan]


def summarize(out, meta, bootstrap):
    methods=meta['methods']; M=len(methods); rhos=meta['rho']; nr=len(rhos)
    rows=[]; summary=[]; fits=[]
    for hc in meta['H_percent']:
        arrays=[]; reps=[]
        for rep in range(1,meta['repliche']+1):
            path=out/'checkpoint'/f'H{hc:02d}_R{rep:05d}.npz'
            if not path.exists(): continue
            with np.load(path) as f: arr=f['data']
            if arr.shape!=(nr,2+2*M) or not np.isfinite(arr).all() or not np.array_equal(arr[:,0],rhos):
                raise ValueError(f'Checkpoint incompatibile: {path}')
            arrays.append(arr); reps.append(rep)
        if not arrays: continue
        a=np.array(arrays); n=len(a); H=hc/100
        X=a[:,:,2:2+M]; Y=a[:,:,2+M:]; r=corr_cols(X,Y)
        for ir,rho in enumerate(rhos):
            for j,m in enumerate(methods):
                rows.append(pd.DataFrame({'H':H,'replica':reps,'rho':rho,'rho_empirico':a[:,ir,1],
                                          'metodo':m,'x':X[:,ir,j],'y':Y[:,ir,j]}))
        # Joint resampling of replica IDs across rho and estimators.
        # Batches avoid large temporary memory.
        rng=np.random.default_rng([meta['seed'],hc,918273])
        rb=[]
        if n>=4 and bootstrap:
            for start in range(0,bootstrap,25):
                ids=rng.integers(0,n,(min(25,bootstrap-start),n))
                rb.append(corr_cols(X[ids],Y[ids],axis=1))
        Rb=np.concatenate(rb,axis=0) if rb else np.empty((0,nr,M))
        jdfa=methods.index('DFA_intermedia')
        for ir,rho in enumerate(rhos):
            for j,m in enumerate(methods):
                e=np.r_[X[:,ir,j]-H,Y[:,ir,j]-H]
                lo,hi=quantiles(Rb[:,ir,j]); dlo,dhi=quantiles(Rb[:,ir,j]-Rb[:,ir,jdfa])
                summary.append(dict(H=H,rho=rho,metodo=m,n=n,rho_empirico_medio=a[:,ir,1].mean(),
                    r=r[ir,j],r_ci_low=lo,r_ci_high=hi,delta_r_vs_DFA_intermedia=r[ir,j]-r[ir,jdfa],
                    delta_ci_low=dlo,delta_ci_high=dhi,bias_X=np.mean(X[:,ir,j]-H),bias_Y=np.mean(Y[:,ir,j]-H),
                    RMSE_X=np.sqrt(np.mean((X[:,ir,j]-H)**2)),RMSE_Y=np.sqrt(np.mean((Y[:,ir,j]-H)**2)),
                    bias=e.mean(),sd=e.std(ddof=1),RMSE=np.sqrt(np.mean(e**2)),
                    quota_Hmin_bordi=np.mean((np.r_[X[:,ir,j],Y[:,ir,j]]==.30)|(np.r_[X[:,ir,j],Y[:,ir,j]]==.70)) if m=='Hmin' else np.nan))
        # Fit only if >= 4 distinct nonzero magnitudes: otherwise underidentified.
        if len(set(round(abs(t),8) for t in rhos if t!=0))>=4 and n>=4:
            for j,m in enumerate(methods):
                w,err=fit_weights(rhos,r[:,j]); wb,_=fit_weights(rhos,Rb[:,:,j]) if len(Rb) else (np.empty((0,4)),None)
                lo,hi=quantiles(wb[:,0]); fits.append(dict(H=H,metodo=m,n=n,w2=w[0,0],w4=w[0,1],w6=w[0,2],w8=w[0,3],
                    w2_ci_low=lo,w2_ci_high=hi,fit_RMSE=err[0],nota='approssimazione troncata a ordine 8, non identificazione esatta'))
    if rows:
        atomic_csv(pd.concat(rows,ignore_index=True),out/'stime.csv')
        atomic_csv(pd.DataFrame(summary),out/'riepilogo.csv')
    if fits: atomic_csv(pd.DataFrame(fits),out/'fit_hermite.csv')


def main():
    global MOBILE,ENT,REF,PRESENT,BASE
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--esame',type=Path,default=Path('../esame'))
    p.add_argument('--sorgente',type=Path,default=Path('sintetiche_discontinuita.py'))
    p.add_argument('--riferimenti',type=Path)
    p.add_argument('--output',type=Path,default=Path('ris_errori_scaling'))
    p.add_argument('--workers',type=int,default=4)
    p.add_argument('--repliche',type=int)
    p.add_argument('--h',type=float,nargs='+')
    p.add_argument('--rho',type=float,nargs='+')
    p.add_argument('--seed',type=int,default=2026122101)
    p.add_argument('--bootstrap',type=int,default=1000)
    p.add_argument('--check',type=int,default=2,help='Numero di controlli contro i moduli originali (con i veri riferimenti)')
    p.add_argument('--prova',action='store_true')
    p.add_argument('--solo-dfa',action='store_true',help='Test tecnico senza riferimenti Hmin')
    p.add_argument('--solo-riepilogo',action='store_true',help='Rigenera CSV dai checkpoint, senza caricare i riferimenti')
    a=p.parse_args(); out=a.output.resolve(); out.mkdir(parents=True,exist_ok=True)
    lock=(out/'lock').open('a'); fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
    if a.bootstrap<0: p.error('bootstrap >= 0')
    if a.solo_riepilogo:
        meta=json.loads((out/'metadata.json').read_text()); summarize(out,meta,a.bootstrap); return
    hs=a.h or ([.50] if a.prova else [.35,.40,.45,.50,.55,.60,.65])
    if not all(np.isfinite(h) for h in hs): p.error('H non finito')
    hc=[round(h*100) for h in hs]
    rhos=sorted(a.rho or ([0.,.50,.90,.99] if a.prova else RHO_FULL))
    reps=a.repliche if a.repliche is not None else (20 if a.prova else 500)
    if (reps<2 or a.workers<1 or a.seed<0 or a.check<1 or len(set(hc))!=len(hc) or
        any(not np.isfinite(h) or abs(h-c/100)>1e-10 or not 30<=c<=70 for h,c in zip(hs,hc)) or
        len(set(rhos))!=len(rhos) or any(not np.isfinite(r) or not -1<=r<=1 for r in rhos)):
        p.error('H nella griglia .30-.70, rho distinti in [-1,1], repliche>=2, workers/check>=1')
    methods=METHODS[1:] if a.solo_dfa else METHODS
    digest=hashlib.sha256(Path(__file__).read_bytes())
    checks=[]
    if not a.solo_dfa:
        sys_path=str(a.esame.resolve()); import sys; sys.path.insert(0,sys_path)
        MOBILE=importlib.import_module('mobile1meno1_step_multithread4')
        ENT=importlib.import_module('rapporto_entropia_step_chiara_math_efficiente_multithread3')
        BASE=load_module(a.sorgente.resolve()); BASE.mobile=MOBILE; BASE.ent=ENT
        if (MOBILE.STEP,MOBILE.SHIFT,MOBILE.REVERSE,ENT.MEDIA,ENT.SOGLIAJ)!=(10000,10,False,True,21):
            raise ValueError('Parametri originali incompatibili')
        scale=list(range(MOBILE.INIZIO+1,MOBILE.FINE,MOBILE.PASSO))+list(range(MOBILE.INIZIO*10,MOBILE.FINE*10,MOBILE.PASSO*10))+list(range(MOBILE.INIZIO*100,MOBILE.FINE*100+1,MOBILE.PASSO*100))
        if scale!=SCALES or list(BASE.H)!=list(H_GRID) or list(BASE.SCALE)!=SCALES:
            raise ValueError('Griglia o scale originali incompatibili')
        print('Caricamento dei riferimenti originali...',flush=True)
        refs=BASE.riferimenti(a.riferimenti or a.esame.resolve()/ENT.path2)
        raw,REF,PRESENT=prepare_refs(refs)
        for path in (a.sorgente,Path(MOBILE.__file__),Path(ENT.__file__)):
            digest.update(path.read_bytes())
        digest.update(raw.tobytes()); del raw
        print('Riferimenti caricati. Verifica numerica con i moduli originali...',flush=True)
        for i in range(a.check):
            h=[.35,.65,.50][i%3]
            x=fbm(h,np.random.default_rng([a.seed,70707,i]))
            check=reference_check(x,refs,out); check['H_generativo']=h
            check['invarianza_segno'] = bool(hmin(x)==hmin(-x))
            if not check['invarianza_segno']: raise ValueError('Hmin non invariante al segno nel controllo')
            # Compare DFA to the supplied historical implementation.
            old=BASE.alpha_dfa(x,np.array([0],dtype=int))[0]
            check['delta_DFA_storica']=float(abs(old-dfa_var(x)[0]))
            if check['delta_DFA_storica']>1e-9: raise ValueError('DFA storica non riprodotta')
            original=BASE.SCALE_DFA; BASE.SCALE_DFA=DFA_INTER
            try: check['delta_DFA_intermedia']=float(abs(BASE.alpha_dfa(x,np.array([0],dtype=int))[0]-dfa_var(x)[1]))
            finally: BASE.SCALE_DFA=original
            if check['delta_DFA_intermedia']>1e-9: raise ValueError('DFA intermedia non riprodotta')
            checks.append(check); print('  controllo',i+1,check,flush=True)
        del refs
    meta=dict(schema=1,seed=a.seed,H_percent=hc,rho=rhos,repliche=reps,methods=methods,N=N,
              sha256=digest.hexdigest(),numpy=np.__version__,scale_Hmin=SCALES,scale_DFA=DFA_SCALES,
              scale_DFA_intermedia=DFA_INTER,lag_variogramma=LAGS,
              generator='Davies-Harte, X,Z indipendenti, Y=rho*X+sqrt(1-rho^2)*Z',
              support_Hmin='calcolato separatamente per ogni singola sequenza, come worker originale su una finestra')
    mp=out/'metadata.json'
    if mp.exists():
        prev=json.loads(mp.read_text()); old_n=prev.pop('repliche'); new=dict(meta); new.pop('repliche')
        if prev!=new or reps<old_n:
            raise ValueError('Output esistente con configurazione diversa (o riduzione repliche). Usare altra --output.')
    atomic_json(meta,mp)
    if checks: atomic_json(checks,out/'verifica_originale.json')
    cache=out/'checkpoint'; cache.mkdir(exist_ok=True)
    jobs=[(h,i,rhos,a.seed,a.solo_dfa) for h in hc for i in range(1,reps+1) if not (cache/f'H{h:02d}_R{i:05d}.npz').exists()]
    total=len(hc)*reps; done=total-len(jobs); start=time.monotonic()
    print(f'{done}/{total} repliche-base gia presenti; {len(jobs)} da calcolare; {len(rhos)} rho; workers={a.workers}',flush=True)
    # Bounded queue: a Ctrl+C does not leave thousands of queued tasks.
    pool=ProcessPoolExecutor(max_workers=a.workers,mp_context=get_context('fork'))
    pending=set(); remaining=iter(jobs); interrupted=False
    def fill():
        while len(pending)<2*a.workers:
            job=next(remaining,None)
            if job is None: break
            pending.add(pool.submit(task,job))
    try:
        fill()
        while pending:
            completed,_=wait(pending,return_when=FIRST_COMPLETED)
            for future in completed:
                h,i,arr=future.result()
                atomic_npz(cache/f'H{h:02d}_R{i:05d}.npz',data=arr)
                pending.remove(future)
                done+=1
                if done%5==0 or done==total:
                    print(f'{done}/{total} H={h/100:.2f} replica={i} tempo_sessione={time.monotonic()-start:.1f}s',flush=True)
            fill()
    except KeyboardInterrupt:
        interrupted=True
        print('Interruzione: checkpoint gia salvati, ripetere il comando per riprendere.',flush=True)
    finally:
        for f in pending: f.cancel()
        pool.shutdown(wait=True,cancel_futures=True)
        print('Produzione riepiloghi dai checkpoint...',flush=True)
        summarize(out,meta,a.bootstrap)
    print('Risultati in',out,flush=True)
    if interrupted: raise SystemExit(130)

if __name__=='__main__': main()
