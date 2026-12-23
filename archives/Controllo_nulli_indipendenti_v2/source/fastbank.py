"""Optional FFTW3 backend for the long real transforms in the fGn bank only."""
import os, numpy as np
from functools import lru_cache
from scipy.fft import rfft,irfft
import ctypes as c
if os.getenv('BANK_BACKEND','scipy')=='fftw':
    lib=c.CDLL('libfftw3.so.3')
    planF=lib.fftw_plan_dft_r2c_1d
    planI=lib.fftw_plan_dft_c2r_1d
    for func in [planF,planI]:
        func.restype=c.c_void_p
        func.argtypes=[c.c_int,c.c_void_p,c.c_void_p,c.c_uint]
    execute=lib.fftw_execute
    execute.restype=None;execute.argtypes=[c.c_void_p]
    destroy=lib.fftw_destroy_plan
    destroy.restype=None;destroy.argtypes=[c.c_void_p]
    class Real:
        def __init__(self,n):
            self.x=np.empty(n,float)
            self.f=np.empty(n//2+1,complex)
            self.fwd=planF(n,self.x.ctypes.data,self.f.ctypes.data,64)
            self.inv=planI(n,self.f.ctypes.data,self.x.ctypes.data,64)
            assert self.fwd and self.inv
        def __del__(self):
            if getattr(self,'fwd',None):destroy(self.fwd)
            if getattr(self,'inv',None):destroy(self.inv)
    plan=lru_cache(1)(Real)
    def rfft(x):
        a=plan(len(x));a.x[:]=x;execute(a.fwd);return a.f.copy()
    def irfft(f):
        n=(len(f)-1)*2
        a=plan(n);a.f[:]=f;execute(a.inv);return a.x/n
