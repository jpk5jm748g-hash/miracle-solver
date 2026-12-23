"""Exact Fourier witness for high-frequency filtering, not a CRY4 fit."""
import json
from pathlib import Path
import numpy as np
from scipy.special import jv
from scipy.integrate import quad
ROOT=Path(__file__).resolve().parent
records=[]
for w in (1.,10.,100.,1000.):
    # loss computed directly via 1-J0 using integral stable at small argument
    z=1/w;m=np.arange(1,31); # k=A=1
    # integrate by exponential-period identity, avoid large-frequency quadrature
    period=np.pi/w
    direct=quad(lambda t:np.exp(-t)*np.sin(z*np.sin(w*t))**2,0,period,epsabs=1e-15,epsrel=1e-12)[0]/(-np.expm1(-period))
    fourier=.5*(1-jv(0,2*z))-np.sum(jv(2*m,2*z)/(1+(2*m*w)**2))
    upper=2/(1+4*w*w)
    assert 0<direct<=upper and abs(direct-fourier)<1e-14
    records.append(dict(omega_rad_us=w,loss=direct,fourier=float(fourier),analytic_upper=upper))
(ROOT/'r5_filter.json').write_text(json.dumps(records,indent=2)+'\n');print(records)
